/* Leak-free security regression tests for PBWT bounds, VCF header geometric
 * growth, and valid bref3 geometric growth (header + allele records). */
#define _POSIX_C_SOURCE 200809L

#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include <htslib/kstring.h>

#include "beagleutil/pbwt_div_updater.h"
#include "beagleutil/pbwt_updater.h"
#include "blbutil/line_reader.h"
#include "blbutil/str_set.h"
#include "blbutil/utilities.h"
#include "bref/bref3_it.h"
#include "vcf/ref_gt_rec.h"
#include "vcf/vcf_header.h"

typedef struct {
    pbwt_updater *u;
    const int *alleles;
    int n_alleles;
    int *prefix;
} pbwt_ctx;

static void run_pbwt(void *arg) {
    const pbwt_ctx *c = arg;
    pbwt_updater_update(c->u, c->alleles, c->n_alleles, c->prefix);
}

typedef struct {
    pbwt_div_updater *u;
    const int *rec;
    int n_alleles;
    int *prefix;
    int *div;
    int bwd;
} pbwt_div_ctx;

static void run_pbwt_div(void *arg) {
    const pbwt_div_ctx *c = arg;
    if (c->bwd) pbwt_div_updater_bwd(c->u, c->rec, c->n_alleles, 0, c->prefix, c->div);
    else pbwt_div_updater_fwd(c->u, c->rec, c->n_alleles, 0, c->prefix, c->div);
}

static void test_pbwt_negative_allele(void) {
    pbwt_updater u;
    pbwt_updater_init(&u, 2);
    int alleles[2] = {0, -1};
    int prefix[2] = {0, 1};
    pbwt_ctx ctx = {&u, alleles, 2, prefix};
    char *err = util_try(run_pbwt, &ctx);
    assert(err != NULL && strstr(err, "IndexOutOfBoundsException: -1") != NULL);
    free(err);
    pbwt_updater_free(&u);

    pbwt_div_updater du;
    pbwt_div_updater_init(&du, 2);
    int div[2] = {0, 0};
    pbwt_div_ctx dctx = {&du, alleles, 2, prefix, div, 0};
    err = util_try(run_pbwt_div, &dctx);
    assert(err != NULL && strstr(err, "IndexOutOfBoundsException: -1") != NULL);
    free(err);
    dctx.bwd = 1;
    err = util_try(run_pbwt_div, &dctx);
    assert(err != NULL && strstr(err, "IndexOutOfBoundsException: -1") != NULL);
    free(err);
    pbwt_div_updater_free(&du);
    printf("PASS pbwt_updater and pbwt_div_updater reject negative alleles\n");
}

static void write_be32(FILE *f, int32_t v) {
    uint32_t u = (uint32_t)v;
    uint8_t b[4] = {(uint8_t)(u >> 24), (uint8_t)(u >> 16), (uint8_t)(u >> 8), (uint8_t)u};
    assert(fwrite(b, 1, 4, f) == 4);
}

static void write_be16(FILE *f, uint16_t v) {
    uint8_t b[2] = {(uint8_t)(v >> 8), (uint8_t)v};
    assert(fwrite(b, 1, 2, f) == 2);
}

static void write_utf(FILE *f, const char *s) {
    size_t n = strlen(s);
    write_be16(f, (uint16_t)n);
    if (n > 0) assert(fwrite(s, 1, n, f) == n);
}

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

static void test_vcf_header_geometric_growth(void) {
    char path[] = "/tmp/fast-beagle-vcfhdr-XXXXXX";
    int fd = mkstemp(path);
    assert(fd >= 0);
    FILE *f = fdopen(fd, "wb");
    assert(f != NULL);
    fputs("##fileformat=VCFv4.2\n", f);
    for (int i = 0; i < 60; ++i) fprintf(f, "##INFO=<ID=X%d,Number=1,Type=String,Description=\"d\">\n", i);
    fputs("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n", f);
    fputs("1\t100\t.\tA\tC\t.\t.\t.\tGT\t0|1\t1\n", f);
    assert(fclose(f) == 0);

    line_reader *r = line_reader_open(path, 1);
    kstring_t first = {0, 0, NULL};
    vcf_header h = {0};
    vcf_header_read(&h, r, &first, NULL);
    assert(h.samples.n == 2);
    assert(h.samples.is_diploid[0] && !h.samples.is_diploid[1]);
    vcf_header_free(&h);
    free(first.s);
    line_reader_close(r);
    unlink(path);
    printf("PASS vcf_header_read geometric growth (60 meta-info lines)\n");
}

int main(void) {
    test_pbwt_negative_allele();
    test_bref3_geometric_growth();
    test_vcf_header_geometric_growth();
    return 0;
}
