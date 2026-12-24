/* A failed allocation while a VCF line is built ends the run. It used to drop
 * the text, such as the '|' of a genotype, from a run that then exited 0. */
#include "../failing_realloc.h"

#include "main/window_writer.c"

static const char RECORD[] = "1\t100\trs1\tA\tC,<DEL>\t.\t.\tEND=200\tGT\t0|1\t1";

static void write_record(out_rec_kind kind) {
    samples s = {.n = 3, .is_diploid = (bool[]){true, true, false}};
    window_writer ww = {.samples = &s, .n_haps = 5, .ap = true, .gp = true, .path = "/dev/null"};
    hom_ref_fields(ww.hom_ref, true, true);
    ww.out = bgzf_open(ww.path, "w");
    assert(ww.out != NULL);
    marker mk;
    marker_parse(&mk, RECORD, strlen(RECORD));
    out_rec r = {0};
    window_writer_rec_begin(&ww, &r, &mk, kind);
    for (int j = 0; j < s.n; ++j) {
        if (kind == OUT_PHASED) {
            window_writer_rec_gt(&r, 0, 1);
        } else {
            float ref[] = {1.0f, 0.0f, 0.0f}, mixed[] = {0.25f, 0.5f, 0.25f}, p2[] = {1.0f, 0.0f, 0.0f};
            window_writer_rec_probs(&r, j == 0 ? ref : mixed, p2);
        }
    }
    encode(NULL, &r);
    put(&ww, &r);
}

static void write_phased(void) {
    write_record(OUT_PHASED);
}

static void write_imputed(void) {
    write_record(OUT_IMPUTED);
}

int main(void) {
    init_tables();
    return check_failed_allocations("phased record", write_phased) +
            check_failed_allocations("imputed record", write_imputed);
}
