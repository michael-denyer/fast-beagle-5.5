/* Compare the sample-major table with an independent step-at-a-time
 * search. In burn-in with <= 100 haplotypes the candidate cap admits the
 * entire group sharing the current sequence. */
#include <stdio.h>
#include <stdlib.h>

#include "phase/pbwt_ibs_data.h"
#include "phase/pbwt_phase_ibs.h"

enum { TARGETS = 25, MAX_HAPS = 64, MAX_STEPS = 1541 };

static int expected(const pbwt_batch *pb, int i, jrandom *r) {
    const int *seq = pb->cs->hap_to_seq[pb->step];
    int hap = pb->a[i];
    int first = i, end = i + 1;
    while (first > 0 && seq[pb->a[first - 1]] == seq[hap]) --first;
    while (end < pb->cs->n_haps && seq[pb->a[end]] == seq[hap]) ++end;
    int n = end - first;
    if (n == 1) return -1;
    int start = jrandom_next_int_bound(r, n);
    for (int j = 0; j < n; ++j) {
        int other = pb->a[first + (start + j) % n];
        if (other / 2 != hap / 2) return other;
    }
    return -1;
}

static void check(int n_steps, int threads, int n_haps, bool bwd) {
    static int values[MAX_STEPS][MAX_HAPS], *rows[MAX_STEPS], sizes[MAX_STEPS], ends[MAX_STEPS];
    jrandom r;
    jrandom_init(&r, 123);
    for (int j = 0; j < n_steps; ++j) {
        rows[j] = values[j];
        ends[j] = j + 1;
        /* Singletons, ties, same-sample matches only, and mixed groups. */
        if (j % 7 == 0 || j % 7 == 2) {
            int group_size = j % 7 == 0 ? 1 : 2;
            sizes[j] = n_haps / group_size;
            for (int h = 0; h < n_haps; ++h) rows[j][h] = h / group_size;
        } else {
            sizes[j] = j % 7 == 1 ? 1 : 7;
            for (int h = 0; h < n_haps; ++h) rows[j][h] = jrandom_next_int_bound(&r, sizes[j]);
        }
    }
    gt_rec target = {.n_haps = 2 * TARGETS};
    gt_rec *records[] = {&target};
    window w = {.targ = records};
    int n_segs[TARGETS] = {0};
    fixed_phase_data fpd = {.win = &w, .n_haps = n_haps, .ibs_step = 0.125f,
            .stage1_steps = {n_steps, ends}, .stage1_ibs2 = {.n_segs = n_segs}};
    par p = {.nthreads = threads, .burnin = 3, .iterations = 12, .buffer = 0.5f};
    phase_data pd = {.par = &p, .fpd = &fpd, .n_samples = TARGETS, .seed = -99999, .it = bwd ? 0 : 1};
    coded_steps cs = {.n_haps = n_haps, .n_steps = n_steps, .hap_to_seq = rows, .n_seq = sizes};
    pbwt_phase_ibs pi;
    pbwt_phase_ibs_init(&pi, &pd, &cs, bwd);
    pbwt_ibs_data data;
    pbwt_ibs_data_init(&data, &pd, n_steps);
    for (int b = 0; b < data.n_batches; ++b) {
        pbwt_batch pb;
        pbwt_batch_init(&pb, &data, &cs, b, bwd);
        while (pbwt_batch_next(&pb)) {
            jrandom_init(&r, jrandom_seed_plus(phase_data_seed(&pd), pb.step));
            for (int i = 0; i < n_haps; ++i) {
                int h = pb.a[i];
                if (h >= 2 * TARGETS) continue;
                int want = expected(&pb, i, &r);
                int got = pbwt_sample_pairs(&pi, h / 2)[pb.step].hap[h % 2];
                if (got != want) {
                    fprintf(stderr, "FAIL steps=%d threads=%d bwd=%d step=%d h=%d: got %d, want %d\n",
                            n_steps, threads, bwd, pb.step, h, got, want);
                    exit(1);
                }
            }
        }
        pbwt_batch_free(&pb);
    }
    pbwt_phase_ibs_free(&pi);
}

int main(void) {
    for (int bwd = 0; bwd <= 1; ++bwd) {
        for (int ref = 0; ref <= 1; ++ref) {
            int n = ref ? MAX_HAPS : 2 * TARGETS;
            /* Direct stores, first two-row tile, and full or partial 16-row tiles. */
            check(1, 1, n, bwd);
            check(17, 64, n, bwd);
            check(63, 1, n, bwd);
            check(64, 1, n, bwd);
            check(65, 1, n, bwd);
            check(511, 1, n, bwd);
            check(512, 1, n, bwd);
            check(513, 1, n, bwd);
            check(MAX_STEPS, 3, n, bwd);
        }
    }
    puts("PASS PBWT sample-ordered neighbours");
    return 0;
}
