/* A failed allocation while a BGEN record is built ends the run. It used to
 * leave bytes out of the record, from a run that then exited 0. */
#include "../failing_allocations.h"

#include "bgen/bgen_phased.c"
#include "bgen/bgen_plink2.c"
#include "bgen/bgen_writer.c"

static const char RECORD[] = "1\t100\trs1\tA\tC\t.\t.\t.\tGT\t0|1\t1|1";
static const char INFO[] = "DR2=0.90;AF=0.7500;IMP";

static void encode_record(bgen_mode mode) {
    samples s = {.n = 2, .is_diploid = (bool[]){true, true}};
    bgen_writer bw = {.mode = mode, .samples = &s, .has_min_dr2 = true, .min_dr2 = 0.5, .bits = 8, .max = 255, .autosome_ct = 22};
    marker mk;
    marker_parse(&mk, RECORD, strlen(RECORD));
    bgen_scratch *sc = bgen_scratch_new(&bw);
    bgen_rec *rec = bgen_rec_begin(&bw, NULL, &mk);
    bgen_rec_set_gt(rec, 0, 0, 1, "1");
    bgen_rec_set_gt(rec, 1, 1, 1, "2");
    bgen_writer_encode(&bw, sc, (span){INFO, (int)strlen(INFO)}, rec);
    assert(rec->kind == BGEN_REC_WRITE);
}

static void encode_phased(void) {
    encode_record(BGEN_PHASED);
}

static void encode_plink2(void) {
    encode_record(BGEN_PLINK2);
}

int main(void) {
    return check_failed_allocations("bgen=phased record", encode_phased) +
            check_failed_allocations("bgen=plink2 record", encode_plink2);
}
