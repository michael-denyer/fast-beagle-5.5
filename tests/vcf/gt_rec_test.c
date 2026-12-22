/* Target and reference records of every class, built from lines whose alleles
 * the test chooses: each must print its Java class name and return the allele
 * of every haplotype, before and after sequence coding. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/kstring.h>

#include "blbutil/utilities.h"
#include "bref/seq_coder3.h"
#include "vcf/gt_rec.h"
#include "vcf/ref_gt_rec.h"

/* A record keeps haplotype lists when at most N_SAMPLES / 128 = 2 haplotypes
 * carry a non-major allele. */
enum { N_SAMPLES = 256, N_HAPS = 2 * N_SAMPLES, MISSING = -1 };

static vcf_header header;

static void init_header(void) {
    kstring_t names = {0, 0, NULL}, first = {0, 0, NULL};
    kputs("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT", &names);
    kputs("1\t1\t.\tA\tC\t.\t.\t.\tGT", &first);
    for (int s = 0; s < N_SAMPLES; ++s) {
        ksprintf(&names, "\tS%d", s);
        kputs("\t0|0", &first);
    }
    vcf_header_init(&header, "test.vcf", &names.s, 1, first.s, first.l, NULL);
    assert(header.samples.n == N_SAMPLES);
    free(names.s);
    free(first.s);
}

static void fill(int *alleles, int allele) {
    for (int h = 0; h < N_HAPS; ++h) alleles[h] = allele;
}

static void put_allele(int allele, kstring_t *s) {
    if (allele == MISSING) kputc('.', s);
    else kputw(allele, s);
}

/* A phased record with these alleles. alt is the ALT field. */
static kstring_t line_of(const char *alt, const int *alleles) {
    kstring_t s = {0, 0, NULL};
    ksprintf(&s, "1\t100\t.\tA\t%s\t.\t.\t.\tGT", alt);
    for (int h = 0; h < N_HAPS; ++h) {
        kputc(h % 2 == 0 ? '\t' : '|', &s);
        put_allele(alleles[h], &s);
    }
    return s;
}

static void check_target(const char *class_name, const char *alt, const int *alleles) {
    kstring_t line = line_of(alt, alleles);
    gt_rec *rec = util_malloc(sizeof *rec);
    gt_rec_parse(rec, line.s, line.l, &header);
    rec->refs = 1;
    free(line.s);
    assert(strcmp(gt_rec_class_name(rec), class_name) == 0);
    assert(rec->n_haps == N_HAPS);
    bool any_missing = false;
    for (int h = 0; h < N_HAPS; ++h) {
        assert(gt_rec_get(rec, h) == alleles[h]);
        any_missing |= alleles[h] == MISSING;
    }
    assert(rec->is_phased == !any_missing);
    gt_rec_release(rec);
}

static void check_targets(void) {
    int alleles[N_HAPS];
    fill(alleles, 0);
    check_target("LowMafDiallelicGTRec", "C", alleles);
    alleles[5] = 1;
    alleles[400] = alleles[401] = MISSING;
    check_target("LowMafDiallelicGTRec", "C", alleles);
    alleles[300] = 2;
    check_target("LowMafGTRec", "C,G", alleles);
    alleles[301] = 1;
    check_target("BitArrayGTRec", "C,G", alleles);

    fill(alleles, 1);
    alleles[0] = alleles[N_HAPS - 1] = 0;
    check_target("LowMafDiallelicGTRec", "C", alleles);
    puts("PASS low-frequency target records return every allele");

    for (int h = 0; h < N_HAPS; ++h) alleles[h] = h % 3 == 0;
    check_target("BitArrayGTRec", "C", alleles);
    alleles[0] = alleles[1] = alleles[130] = alleles[131] = alleles[N_HAPS - 2] = alleles[N_HAPS - 1] = MISSING;
    check_target("BitArrayGTRec", "C", alleles);
    for (int h = 0; h < N_HAPS; ++h) alleles[h] = alleles[h] == MISSING ? MISSING : h % 5;
    check_target("BitArrayGTRec", "C,G,T,AA", alleles);
    puts("PASS bit-array target records return every allele");
}

static void check_ref(const ref_gt_rec *rec, const char *class_name, int major, const int *alleles) {
    assert(strcmp(ref_gt_rec_class_name(rec), class_name) == 0);
    assert(rec->n_haps == N_HAPS);
    assert(ref_gt_rec_major_allele(rec) == major);
    for (int h = 0; h < N_HAPS; ++h) assert(ref_gt_rec_get(rec, h) == alleles[h]);

    int haps[N_HAPS], got[N_HAPS], n = 0;
    for (int h = 1; h < N_HAPS; h += 3) haps[n++] = h;
    ref_gt_rec_alleles(rec, haps, n, got);
    for (int i = 0; i < n; ++i) assert(got[i] == alleles[haps[i]]);

    bool seq_coded = strcmp(class_name, "HapRefGTRec") == 0;
    assert((ref_gt_rec_seqs(rec) != NULL) == seq_coded);
    assert((ref_gt_rec_lists(rec) != NULL) == !seq_coded);
}

static ref_gt_rec *ref_rec(const char *alt, const int *alleles) {
    kstring_t line = line_of(alt, alleles);
    ref_gt_rec *rec = util_malloc(sizeof *rec);
    ref_gt_rec_parse(rec, line.s, line.l, &header);
    rec->refs = 1;
    free(line.s);
    return rec;
}

/* Two records with different major alleles, coded into one group in place. */
static void check_refs(void) {
    int two[N_HAPS], four[N_HAPS];
    for (int h = 0; h < N_HAPS; ++h) {
        two[h] = h % 3 != 0;
        four[h] = h % 7 == 0 ? 3 : h % 5 == 0 ? 0 : 2;
    }
    ref_gt_rec *recs[] = {ref_rec("C", two), ref_rec("C,G,T", four)};
    check_ref(recs[0], "TwoAlleleRefGTRec", 1, two);
    check_ref(recs[1], "AlleleRefGTRec", 2, four);
    puts("PASS allele-coded reference records return every allele");

    seq_coder3 *coder = seq_coder3_new(N_SAMPLES, seq_coder3_default_max_nseq(N_SAMPLES));
    assert(seq_coder3_add(coder, recs[0]) && seq_coder3_add(coder, recs[1]));
    seq_coder3_flush(coder);
    check_ref(recs[0], "HapRefGTRec", 1, two);
    check_ref(recs[1], "HapRefGTRec", 2, four);
    seq_coder3_free(coder);
    for (int j = 0; j < 2; ++j) ref_gt_rec_release(recs[j]);
    puts("PASS sequence coding in place keeps every allele");
}

int main(void) {
    init_header();
    check_targets();
    check_refs();
    vcf_header_free(&header);
    return 0;
}
