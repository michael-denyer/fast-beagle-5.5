/* A failed allocation while a VCF line or a BGEN header is built ends the run.
 * It used to drop the text, such as the '|' of a genotype, from a run that then
 * exited 0. */
#include "../failing_allocations.h"

#include "main/run_outputs.c"

/* The real functions remove and truncate files. */
#define run_outputs_path(out, file) "/dev/null"
#define run_outputs_open_vcf(out) open("/dev/null", O_WRONLY)
#define run_outputs_open_stream(out, file) fopen("/dev/null", "w")
#include "blbutil/trace.h"
#define trace_line(...) ((void)0)
#include "bgen/bgen_writer.c"
#include "main/window_writer.c"

static const char NO_ALT[] = "1\t100\trs1\tA\t.\t.\t.\t.\tGT\t0|0\t0";
static const char RECORD[] = "1\t100\trs1\tA\tC,<DEL>\t.\t.\tEND=200\tGT\t0|1\t1";

static void write_record(const char *record, out_rec_kind kind) {
    samples s = {.n = 3, .is_diploid = (bool[]){true, true, false}};
    window_writer ww = {.samples = &s, .n_haps = 5, .ap = true, .gp = true, .path = "/dev/null"};
    hom_ref_fields(ww.hom_ref, true, true);
    ww.out = bgzf_open(ww.path, "w");
    assert(ww.out != NULL);
    marker mk;
    marker_parse(&mk, record, strlen(record));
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
    if (kind == OUT_IMPUTED) window_writer_rec_trace(&r, 0, 0);
    encode(NULL, &r);
    put(&ww, &r);
}

static void write_headers(void) {
    samples s = {.n = 2, .ids = (char *[]){"S1", "S2"}, .is_diploid = (bool[]){true, false}};
    par p = {.ap = true, .gp = true, .nthreads = 1, .bgen = BGEN_PHASED, .bgen_bits = 8};
    window_writer_open(&p, NULL, &s);
}

static void describe_alias(void) {
    open_error("output", "out.vcf.gz", "in.vcf.gz");
}

static void describe_open_failure(void) {
    open_error("output", "out.vcf.gz", NULL);
}

static void write_phased(void) {
    write_record(RECORD, OUT_PHASED);
}

static void write_imputed(void) {
    write_record(RECORD, OUT_IMPUTED);
}

static void write_no_alt(void) {
    write_record(NO_ALT, OUT_IMPUTED);
}

int main(void) {
    init_tables();
    return check_failed_allocations("VCF and BGEN headers", write_headers) +
            check_failed_allocations("aliased output message", describe_alias) +
            check_failed_allocations("unopened output message", describe_open_failure) +
            check_failed_allocations("phased record", write_phased) +
            check_failed_allocations("imputed record", write_imputed) +
            check_failed_allocations("imputed record without ALT", write_no_alt);
}
