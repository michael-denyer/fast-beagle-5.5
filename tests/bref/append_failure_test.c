/* A failed allocation while a bref3 record's marker is rebuilt as VCF text
 * ends the run. It used to drop part of that text from the marker. */
#include "../failing_allocations.h"

#include "bref/bref3_it.c"
#include "bref3_writer.h"

static char path[] = "/tmp/fast-beagle-bref3-append-XXXXXX";

/* One block of one sample and two markers: an SNV with two IDs, one of them
 * with characters of 2 to 4 bytes and a lone surrogate, and an indel with an
 * END. */
static void write_file(FILE *f) {
    write_be32(f, 2055763188);  /* MAGIC_NUMBER_V3 */
    write_utf(f, "test");
    write_be32(f, 1);
    write_utf(f, "S0");
    write_be32(f, 2);           /* n_recs */
    write_utf(f, "1");
    write_be16(f, 1);           /* n_seq */
    for (int h = 0; h < 2; ++h) write_be16(f, 0);
    write_be32(f, 1000);
    fputc(2, f);                /* 2 IDs */
    write_utf(f, "rs1");
    write_utf(f, "\xc3\xa9\xe2\x82\xac\xed\xa0\xbd\xed\xb8\x80\xed\xa0\x80");
    fputc(1, f);                /* allele_code: A, C */
    fputc(1, f);                /* ALLELE_CODED */
    write_be32(f, -1);
    write_be32(f, 1);
    write_be32(f, 1);
    write_be32(f, 2000);
    fputc(0, f);                /* 0 IDs */
    fputc(0xff, f);             /* allele_code -1: the alleles follow */
    write_be32(f, 2);
    write_utf(f, "A");
    write_utf(f, "<DEL>");
    write_be32(f, 2500);        /* END */
    fputc(1, f);                /* ALLELE_CODED */
    write_be32(f, -1);
    write_be32(f, 1);
    write_be32(f, 1);
    write_be32(f, 0);           /* end-of-data sentinel */
}

static void read_file(void) {
    sample_file_it it = bref3_it_open(path, NULL, NULL);
    int n = 0;
    while (sample_file_it_next(it) != NULL) ++n;
    assert(n == 2);
}

int main(void) {
    int fd = mkstemp(path);
    assert(fd >= 0);
    FILE *f = fdopen(fd, "wb");
    assert(f != NULL);
    write_file(f);
    assert(fclose(f) == 0);
    int failures = check_failed_allocations("bref3 records", read_file);
    unlink(path);
    return failures;
}
