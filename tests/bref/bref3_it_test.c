/* Regression test for geometric growth in bref3_it.c, for the header's samples
 * and an allele-coded record of a valid file. */
#define _POSIX_C_SOURCE 200809L

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

#include "blbutil/str_set.h"
#include "bref/bref3_it.h"
#include "bref3_writer.h"
#include "vcf/ref_gt_rec.h"

static void test_bref3_geometric_growth(void) {
    char path[] = "/tmp/fast-beagle-bref3-XXXXXX";
    int fd = mkstemp(path);
    assert(fd >= 0);
    FILE *f = fdopen(fd, "wb");
    assert(f != NULL);

    /* 40 samples -> 80 haplotypes: exercises geometric growth in read_header
     * (16 -> 32 -> 40) and read_allele_record (16 -> 32 -> 40). */
    const int n_samples = 40;
    const int n_haps = n_samples * 2;
    write_be32(f, 2055763188);  /* MAGIC_NUMBER_V3 */
    write_utf(f, "test");
    write_be32(f, n_samples);
    for (int j = 0; j < n_samples; ++j) {
        char id[16];
        snprintf(id, sizeof id, "S%d", j);
        write_utf(f, id);
    }
    /* One block with one allele-coded biallelic SNV marker. */
    write_be32(f, 1);           /* n_recs */
    write_utf(f, "1");          /* chrom */
    write_be16(f, 1);           /* n_seq */
    for (int h = 0; h < n_haps; ++h) write_be16(f, 0);
    write_be32(f, 1000);        /* pos */
    fputc(0, f);                /* 0 IDs */
    fputc(1, f);                /* allele_code: n_alleles=2, perm=0 (A, C) */
    fputc(1, f);                /* ALLELE_CODED */
    write_be32(f, -1);          /* allele 0 is major */
    write_be32(f, n_samples);   /* allele 1 carried by all odd haplotypes (40 entries) */
    for (int j = 0; j < n_samples; ++j) write_be32(f, 2 * j + 1);
    write_be32(f, 0);           /* end-of-data sentinel */
    assert(fclose(f) == 0);

    /* Unfiltered read. */
    sample_file_it it = bref3_it_open(path, NULL, NULL);
    const samples *smp = sample_file_it_samples(it);
    assert(smp->n == n_samples);
    ref_gt_rec *rec = sample_file_it_next(it);
    assert(rec != NULL);
    for (int h = 0; h < n_haps; ++h) assert(ref_gt_rec_get(rec, h) == (h & 1));
    ref_gt_rec_release(rec);
    assert(sample_file_it_next(it) == NULL);
    sample_file_it_close(it);

    /* With excluded samples (including excluding half the samples). */
    str_set *excl = str_set_new();
    for (int j = 0; j < n_samples; j += 2) {
        char id[16];
        int len = snprintf(id, sizeof id, "S%d", j);
        str_set_index(excl, id, (size_t)len);
    }
    it = bref3_it_open(path, excl, NULL);
    smp = sample_file_it_samples(it);
    assert(smp->n == n_samples / 2);
    rec = sample_file_it_next(it);
    assert(rec != NULL);
    for (int h = 0; h < n_samples; ++h) assert(ref_gt_rec_get(rec, h) == (h & 1));
    ref_gt_rec_release(rec);
    assert(sample_file_it_next(it) == NULL);
    sample_file_it_close(it);
    str_set_free(excl);

    unlink(path);
    printf("PASS bref3 geometric growth (40 samples, with and without exclusions)\n");
}

int main(void) {
    test_bref3_geometric_growth();
    return 0;
}
