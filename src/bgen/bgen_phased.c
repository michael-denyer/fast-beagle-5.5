/* SPDX-License-Identifier: GPL-3.0-or-later */
#include "bgen/bgen_internal.h"

#include <math.h>
#include <stdlib.h>

#include "blbutil/kstring_util.h"
#include "blbutil/utilities.h"

enum { BGEN_QUANTISE_STACK = 256 };

void bgen_quantise(const float *p, int n, uint32_t max, uint32_t *out) {
    if (n <= 0) return;
    uint32_t q_stack[BGEN_QUANTISE_STACK];
    double rem_stack[BGEN_QUANTISE_STACK];
    uint32_t *q = q_stack;
    double *rem = rem_stack;
    if (n > BGEN_QUANTISE_STACK) {
        q = util_malloc((size_t)n * sizeof *q);
        rem = util_malloc((size_t)n * sizeof *rem);
    }
    uint32_t sum = 0;
    for (int a = 0; a < n; ++a) {
        if (!isfinite(p[a])) {
            if (q != q_stack) {
                free(q);
                free(rem);
            }
            util_exit(PROGRAM ": bgen=phased: cannot encode a non-finite allele probability");
        }
        double v = (double)p[a] * max;
        q[a] = (uint32_t)v;
        rem[a] = v - q[a];
        sum += q[a];
    }
    while (sum < max) {
        int best = 0;
        for (int a = 1; a < n; ++a) {
            if (rem[a] > rem[best]) best = a;
        }
        ++q[best];
        rem[best] = -1.0;
        ++sum;
    }
    for (int a = 0; a + 1 < n; ++a) out[a] = q[a];
    if (q != q_stack) {
        free(q);
        free(rem);
    }
}

/* The uncompressed probability data of a bgen=phased record: layout 2,
 * phased, one value per haplotype for alleles 0 to K-2. */
static void phased_block(const bgen_writer *bw, bgen_scratch *sc, const bgen_rec *rec) {
    kstring_t *b = &sc->block;
    const samples *s = bw->samples;
    int min_ploidy = 2, max_ploidy = 1;
    for (int j = 0; j < s->n; ++j) {
        int ploidy = s->is_diploid[j] ? 2 : 1;
        if (ploidy < min_ploidy) min_ploidy = ploidy;
        if (ploidy > max_ploidy) max_ploidy = ploidy;
    }
    put_u32(b, (uint32_t)s->n);
    put_u16(b, (uint32_t)rec->n_alleles);
    util_kputc_((char)min_ploidy, b);
    util_kputc_((char)max_ploidy, b);
    for (int j = 0; j < s->n; ++j) util_kputc_(s->is_diploid[j] ? 2 : 1, b);
    util_kputc_(1, b);
    util_kputc_((char)bw->bits, b);
    size_t per_hap = (size_t)(rec->n_alleles - 1);
    uint32_t *probs = probs_buf(sc, 2 * (size_t)s->n * per_hap);
    size_t n_probs = 0;
    for (int j = 0; j < s->n; ++j) {
        size_t n = (s->is_diploid[j] ? 2 : 1) * per_hap;
        const uint32_t *q = sample_q(rec, j);
        for (size_t k = 0; k < n; ++k) probs[n_probs++] = q[k];
    }
    put_bits(b, probs, n_probs, bw->bits);
}

void phased_encode(const bgen_writer *bw, bgen_scratch *sc, span info, bgen_rec *rec) {
    const marker *mk = rec->mk;
    sc->block.l = 0;
    phased_block(bw, sc, rec);
    size_t zlen = compress_block(sc);

    kstring_t *r = &sc->rec;
    r->l = 0;
    span alleles = marker_alleles(mk);
    put_variant_id(r, mk, marker_chrom(mk), rec->n_alleles);
    /* REF, a tab, then the ALT alleles separated by commas */
    const char *a = alleles.s, *end = alleles.s + alleles.n;
    for (int k = 0; k < rec->n_alleles; ++k) {
        const char *stop = a;
        while (stop < end && *stop != '\t' && *stop != ',') ++stop;
        put_u32(r, (uint32_t)(stop - a));
        util_kputsn(a, (size_t)(stop - a), r);
        a = stop + 1;
    }
    finish_rec(sc, zlen, info, rec);
}
