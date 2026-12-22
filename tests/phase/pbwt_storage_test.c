/* Compare the stage-1 sample-major table and the stage-2 rows with an
 * independent step-at-a-time search. In burn-in with <= 100 haplotypes, and
 * in stage 2 with <= 10, the candidate cap admits the entire group sharing
 * the current sequence. */
#include <stdio.h>
#include <stdlib.h>

#include "blbutil/bit_array.h"
#include "phase/low_freq_phase_ibs.h"
#include "phase/pbwt_ibs_data.h"
#include "phase/pbwt_phase_ibs.h"

enum { MAX_TARGETS = 25, MAX_HAPS = 64, MAX_STEPS = 1541, BURNIN = 3, ITERATIONS = 12 };

typedef struct {
    int n_targets;
    int n_haps;
    bool stage2;
} panel_shape;

static int expected(const pbwt_batch *pb, const uint8_t *seq, int i, jrandom *r) {
    int hap = pb->a[i];
    int first = i, end = i + 1;
    while (first > 0 && seq[pb->a[first - 1]] == seq[hap]) --first;
    while (end < pb->cs->snapshot->n_haps && seq[pb->a[end]] == seq[hap]) ++end;
    int n = end - first;
    if (n == 1) return -1;
    int start = jrandom_next_int_bound(r, n);
    for (int j = 0; j < n; ++j) {
        int other = pb->a[first + (start + j) % n];
        if (other / 2 != hap / 2) return other;
    }
    return -1;
}

static void check(int n_steps, int threads, panel_shape panel, bool bwd) {
    int n_haps = panel.n_haps, n_targ_haps = 2 * panel.n_targets;
    static uint8_t values[MAX_STEPS][MAX_HAPS];
    static uint64_t words[MAX_HAPS][(MAX_STEPS + 7) / 8];
    const uint64_t *haps[MAX_HAPS];
    int bits[MAX_STEPS + 1];
    for (int h = 0; h < n_haps; ++h) haps[h] = words[h];
    static int ends[MAX_STEPS], stage1_to2[MAX_STEPS];
    jrandom r;
    jrandom_init(&r, 123);
    for (int j = 0; j < n_steps; ++j) {
        bits[j] = 8 * j;
        ends[j] = j + 1;
        /* Singletons, ties, same-sample matches only, and mixed groups. */
        if (j % 7 == 0 || j % 7 == 2) {
            int group_size = j % 7 == 0 ? 1 : 2;
            for (int h = 0; h < n_haps; ++h) values[j][h] = (uint8_t)(h / group_size);
        } else {
            int n_seq = j % 7 == 1 ? 1 : 7;
            for (int h = 0; h < n_haps; ++h) values[j][h] = (uint8_t)jrandom_next_int_bound(&r, n_seq);
        }
        for (int h = 0; h < n_haps; ++h) {
            if (j % 8 == 0) words[h][j / 8] = 0;
            words[h][j / 8] |= (uint64_t)values[j][h] << (8 * (j % 8));
        }
    }
    bits[n_steps] = 8 * n_steps;
    gt_rec target = {.n_haps = n_targ_haps};
    gt_rec *records[] = {&target};
    window w = {.targ = records};
    int n_segs[MAX_TARGETS] = {0};
    sample_phase samples[MAX_TARGETS];
    for (int i = 0; i < panel.n_targets; ++i) samples[i] = (sample_phase){.hap1 = words[2 * i], .hap2 = words[2 * i + 1]};
    uint64_t *refs[MAX_HAPS];
    for (int h = n_targ_haps; h < n_haps; ++h) refs[h - n_targ_haps] = words[h];
    /* No marker has rare carriers, so stage 2 always takes a random neighbour. */
    fixed_phase_data fpd = {.win = &w, .n_haps = n_haps, .n_ref_haps = n_haps - n_targ_haps, .stage1_ref_haps = refs,
            .ibs_step = 0.125f, .n_stage1 = n_steps, .stage1_to2 = stage1_to2, .stage1_hap_bits = bits,
            .stage1_steps = {n_steps, ends}, .stage1_ibs2 = {.n_segs = n_segs}};
    par p = {.nthreads = threads, .burnin = BURNIN, .iterations = ITERATIONS, .buffer = 0.5f};
    phase_data pd = {.par = &p, .fpd = &fpd, .n_samples = panel.n_targets, .phase = samples, .seed = -99999,
            .it = panel.stage2 ? BURNIN + ITERATIONS : bwd ? 0 : 1};
    phase_snapshot snapshot = {.n_haps = n_haps, .haps = haps};
    coded_steps cs;
    coded_steps_init(&cs, &snapshot, &pd);
    pbwt_phase_ibs pi;
    low_freq_phase_ibs lf;
    if (panel.stage2) low_freq_phase_ibs_init(&lf, &pd);
    else pbwt_phase_ibs_init(&pi, &pd, &cs, bwd);
    pbwt_ibs_data data;
    pbwt_ibs_data_init(&data, &pd, n_steps);
    for (int b = 0; b < data.n_batches; ++b) {
        pbwt_batch pb;
        pbwt_batch_init(&pb, &data, &cs, b, bwd);
        while (pbwt_batch_next(&pb)) {
            jrandom_init(&r, jrandom_seed_plus(phase_data_seed(&pd), pb.step));
            for (int i = 0; i < n_haps; ++i) {
                int h = pb.a[i];
                if (h >= n_targ_haps) continue;
                int want = expected(&pb, values[pb.step], i, &r);
                int got = panel.stage2 ? (bwd ? lf.bwd : lf.fwd)[pb.step][h]
                                    : pbwt_sample_pairs(&pi, h / 2)[pb.step].hap[h % 2];
                if (got != want) {
                    fprintf(stderr, "FAIL stage=%d steps=%d threads=%d bwd=%d step=%d h=%d: got %d, want %d\n",
                            panel.stage2 ? 2 : 1, n_steps, threads, bwd, pb.step, h, got, want);
                    exit(1);
                }
            }
        }
        pbwt_batch_free(&pb);
    }
    coded_steps_free(&cs);
    if (panel.stage2) low_freq_phase_ibs_free(&lf);
    else pbwt_phase_ibs_free(&pi);
}

/* Compare first-seen hash IDs with the stored rows, including target and
 * reference haplotypes. Test 256 codes on both paths, 257 on the wide path,
 * an empty step, and steps straddling bit 32 and a word boundary. */
static void check_codes(int threads) {
    enum { HAPS = 258 };
    int bits[] = {0, 0, 8, 17, 26, 29, 37, 56, 64, 97, 124, 132};
    enum { N = sizeof bits / sizeof *bits - 1 };
    int ends[N];
    for (int j = 0; j < N; ++j) ends[j] = j + 1;
    uint64_t haps[HAPS][3], *refs[HAPS - 2];
    for (int h = 0; h < HAPS; ++h) {
        uint64_t k = (131 * h + 17) % 256;
        haps[h][0] = k | (k << 9) | ((uint64_t)(h % 257) << 17) | (k << 29) | (k << 56);
        /* Bits 64 and 96 give distinct sequences with the same Java hash. */
        haps[h][1] = (UINT64_C(1) << (h % 2 * 32)) | (k << 60);
        haps[h][2] = k >> 4;
        if (h >= 2) refs[h - 2] = haps[h];
    }
    gt_rec target = {.n_haps = 2};
    gt_rec *records[] = {&target};
    window w = {.targ = records};
    fixed_phase_data fpd = {.win = &w, .n_haps = HAPS, .n_ref_haps = HAPS - 2, .stage1_ref_haps = refs,
            .n_stage1 = N, .stage1_hap_bits = bits, .stage1_steps = {N, ends}};
    par p = {.nthreads = threads};
    sample_phase sample = {.hap1 = haps[0], .hap2 = haps[1]};
    phase_data pd = {.par = &p, .fpd = &fpd, .n_samples = 1, .phase = &sample};
    coded_steps cs;
    phase_snapshot snapshot;
    phase_snapshot_init(&snapshot, &pd);
    coded_steps_init(&cs, &snapshot, &pd);
    int scratch[HAPS];
    for (int j = 0; j < N; ++j) {
        step_view row = coded_steps_at(&cs, j, scratch);
        const int *ids = row.ids;
        int32_t seen[HAPS];
        int count = 0;
        for (int h = 0; h < HAPS; ++h) {
            int32_t hash = bit_array_hash(haps[h], bits[j], bits[j + 1]);
            int id = 0;
            while (id < count && seen[id] != hash) ++id;
            if (id == count) seen[count++] = hash;
            if (ids[h] != id) {
                fprintf(stderr, "FAIL step=%d h=%d: ID %d, want %d\n", j, h, ids[h], id);
                exit(1);
            }
        }
        if (row.n_seq != count || (ids == scratch) != (count <= 256)) {
            fprintf(stderr, "FAIL step=%d: incorrect storage for %d codes\n", j, count);
            exit(1);
        }
    }
    coded_steps_free(&cs);
    if (snapshot.haps[0] == haps[0] || snapshot.haps[0][0] != haps[0][0] ||
            snapshot.haps[HAPS - 1] != refs[HAPS - 3]) exit(1);
    phase_snapshot_free(&snapshot);
}

int main(void) {
    check_codes(1);
    check_codes(18);
    /* Each stage without and with reference haplotypes. */
    static const panel_shape panels[] = {{25, 50, false}, {25, 64, false}, {5, 10, true}, {4, 10, true}};
    for (int bwd = 0; bwd <= 1; ++bwd) {
        for (size_t i = 0; i < sizeof panels / sizeof *panels; ++i) {
            panel_shape panel = panels[i];
            /* Direct stores, first two-row tile, and full or partial 16-row tiles. */
            check(1, 1, panel, bwd);
            check(17, 64, panel, bwd);
            check(63, 1, panel, bwd);
            check(64, 1, panel, bwd);
            check(65, 1, panel, bwd);
            check(511, 1, panel, bwd);
            check(512, 1, panel, bwd);
            check(513, 1, panel, bwd);
            check(MAX_STEPS, 3, panel, bwd);
        }
    }
    puts("PASS PBWT sample-ordered neighbours");
    return 0;
}
