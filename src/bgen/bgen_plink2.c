/*
 * Copyright (C) 2005-2026 Shaun Purcell, Christopher Chang
 * Ported to C from PLINK 2.0 v2.0.0-a.7.8 plink2_import.cc (VCF dosage and
 * hardcall import), plink2_data.cc (ApplyHardCallThreshPhased),
 * plink2_pvar.cc (--extract-if-info), plink2_filter.cc (--maf),
 * plink2_export.cc (--export bgen-1.2), plink2_common.cc (chromosome codes)
 * and plink2_common.h (dosage units); modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#include "bgen/bgen_internal.h"

#include <string.h>

#include "bgen/plink2_num.h"
#include "blbutil/kstring_util.h"
#include "blbutil/utilities.h"

/* Dosages in 1/16384 ALT alleles (plink2_common.h). */
enum { DOSAGE_MAX = 32768, DOSAGE_MID = 16384, DOSAGE_4TH = 8192 };
/* --hard-call-threshold 0.1 */
enum { HARD_CALL_HALFDIST = DOSAGE_4TH - DOSAGE_MID / 10 };

/* GetChrCodeRaw for the autosomes, an optional "chr" and one or two digits:
 * the code of chrom if GetChrCode makes it an autosome under --chr-set
 * autosome_ct, or 0 for any other chromosome. */
static int autosome_code(const bgen_writer *bw, const char *chrom) {
    const char *c = chrom;
    if ((c[0] | 0x20) == 'c' && (c[1] | 0x20) == 'h' && (c[2] | 0x20) == 'r') c += 3;
    int code = 0;
    if (c[0] >= '0' && c[0] <= '9') {
        if (c[1] == '\0') code = c[0] - '0';
        else if (c[1] >= '0' && c[1] <= '9' && c[2] == '\0') code = 10 * (c[0] - '0') + (c[1] - '0');
    }
    return code <= bw->autosome_ct ? code : 0;
}

void bgen_writer_check_chrom(bgen_writer *bw, const char *chrom) {
    if (bw->mode == BGEN_PLINK2 && autosome_code(bw, chrom) == 0) {
        util_exit("bgen=plink2 supports autosomes 1-%d only, not chromosome %s: plink2 needs sex information for "
                "chrX, chrY and MT, and --allow-extra-chr for other contigs (bgen-chr-set=N sets the autosome count)",
                bw->autosome_ct, chrom);
    }
}

/* BiallelicDosageHalfdist */
static int32_t halfdist(int32_t d) {
    int32_t h = (d & (DOSAGE_MID - 1)) - DOSAGE_4TH;
    return h < 0 ? -h : h;
}

/* A phased biallelic sample through VCF import with dosage=DS and then
 * ApplyHardCallThreshPhased. */
static plink2_geno import_call(const bgen_call *c, bool diploid) {
    plink2_geno x = {0};
    if (diploid) {
        x.g = c->a1 + c->a2;
        if (x.g == 1) {
            x.hp = true;
            x.pi = c->a1 == 1;
        }
    } else {
        x.g = 2 * c->a1;
    }
    if (c->ds == NULL) return x;
    double v;
    if (plink2_scanadv_double(c->ds, &v) == NULL || v < 0.0) util_exit("bgen=plink2: invalid dosage %s", c->ds);
    if (!diploid) v *= 2;
    if (v > 2.0) util_exit("bgen=plink2: invalid dosage %s", c->ds);
    int32_t d = (int32_t)(v * DOSAGE_MID + 0.5);
    int32_t hd = halfdist(d);
    if (hd == DOSAGE_4TH) {
        /* an integer dosage is not stored, but overrides the hardcall */
        x.g = (d + DOSAGE_4TH) / DOSAGE_MID;
        if (x.hp && x.g != 1) x.hp = false;
        return x;
    }
    x.has_dosage = true;
    x.d = d;
    int new_g = hd < HARD_CALL_HALFDIST ? 3 : (d + DOSAGE_4TH) / DOSAGE_MID;
    if (new_g != x.g) {
        if (x.hp) {
            x.hp = false;
            x.has_dphase = true;
            x.dphase = d <= DOSAGE_MID ? d : DOSAGE_MAX - d;
            if (!x.pi) x.dphase = -x.dphase;
        }
        x.g = new_g;
    }
    return x;
}

/* ComputeAlleleFreqs and GetTypedFreq on an autosome: the minor allele
 * frequency from dosages, or hardcalls where no dosage is stored. */
static double maf(const plink2_geno *geno, int n) {
    uint64_t alt_sum = 0, ref_sum = 0;
    for (int j = 0; j < n; ++j) {
        int32_t alt;
        if (geno[j].has_dosage) alt = geno[j].d;
        else if (geno[j].g != 3) alt = geno[j].g * DOSAGE_MID;
        else continue;
        alt_sum += (uint64_t)alt;
        ref_sum += (uint64_t)(DOSAGE_MAX - alt);
    }
    uint64_t total = alt_sum + ref_sum;
    double ref_freq = total == 0 ? 0.5 : (double)ref_sum * (1.0 / (double)total);
    double alt_freq = 1.0 - ref_freq;
    return alt_freq < ref_freq ? alt_freq : ref_freq;
}

static uint32_t scaled(uint32_t num, uint32_t max) {
    return (num * max + DOSAGE_4TH) / DOSAGE_MID;
}

/* A sample's two values in the probability data: P(ALT/ALT) and P(ALT/REF),
 * or in a phased record P(hap1 = ALT) and P(hap2 = ALT). */
typedef struct {
    uint32_t v0, v1;
} prob_pair;

static prob_pair sample_probs(const plink2_geno *x, bool phased, bool dphase_on, uint32_t max) {
    uint32_t d = (uint32_t)x->d;
    if (!phased) {
        if (!x->has_dosage) return (prob_pair){x->g == 2 ? max : 0, x->g == 1 ? max : 0};
        if (d <= DOSAGE_MID) return (prob_pair){0, scaled(d, max)};
        uint32_t hom = scaled(d - DOSAGE_MID, max);
        return (prob_pair){hom, max - hom};
    }
    if (!x->has_dosage) {
        if (x->g == 2) return (prob_pair){max, max};
        if (x->g != 1) return (prob_pair){0, 0};
        if (x->hp) return x->pi ? (prob_pair){max, 0} : (prob_pair){0, max};
        /* ConstructBgen13LookupTables: half_val_roundeven */
        uint32_t half = ((max + 1) / 2) & ~1u;
        return (prob_pair){half, half};
    }
    if (dphase_on && x->has_dphase) {
        return (prob_pair){scaled((uint32_t)((x->d + x->dphase) >> 1), max),
                           scaled((uint32_t)((x->d - x->dphase) >> 1), max)};
    }
    if (!x->hp) {
        uint32_t v = (d * max + DOSAGE_MID) / DOSAGE_MAX;
        return (prob_pair){v, v};
    }
    uint32_t carrier = d > DOSAGE_MID ? max : scaled(d, max);
    uint32_t other = d > DOSAGE_MID ? scaled(d - DOSAGE_MID, max) : 0;
    return x->pi ? (prob_pair){carrier, other} : (prob_pair){other, carrier};
}

/* The uncompressed probability data of a diploid autosome record
 * (plink2_export.cc, the !is_haploid path). */
static void probability_block(const bgen_writer *bw, bgen_scratch *sc, const plink2_geno *geno, int n) {
    kstring_t *b = &sc->block;
    uint32_t max = bw->max;
    bool phased = false;
    bool dphase_on = false;
    for (int j = 0; j < n; ++j) {
        const plink2_geno *x = &geno[j];
        if (x->hp) phased = true;
        if (x->has_dphase) {
            uint32_t l = (uint32_t)((x->d + x->dphase) >> 1) * max + DOSAGE_4TH;
            uint32_t r = (uint32_t)((x->d - x->dphase) >> 1) * max + DOSAGE_4TH;
            /* plink2 skips this test at 15 and 16 bits, where any dosage
             * phase already passes it */
            if ((l ^ r) / DOSAGE_MID) dphase_on = true;
        }
    }
    phased = phased || dphase_on;
    put_u32(b, (uint32_t)n);
    put_u16(b, 2);
    util_kputc_(2, b);
    util_kputc_(2, b);
    for (int j = 0; j < n; ++j) util_kputc_((char)(2 | (geno[j].g == 3 && !geno[j].has_dosage ? 0x80 : 0)), b);
    util_kputc_(phased ? 1 : 0, b);
    util_kputc_((char)bw->bits, b);
    uint32_t *probs = probs_buf(sc, 2 * (size_t)n);
    for (int j = 0; j < n; ++j) {
        prob_pair p = sample_probs(&geno[j], phased, dphase_on, max);
        probs[2 * j] = p.v0;
        probs[2 * j + 1] = p.v1;
    }
    put_bits(b, probs, 2 * (size_t)n, bw->bits);
}

void plink2_encode(const bgen_writer *bw, bgen_scratch *sc, span info, bgen_rec *rec) {
    const marker *mk = rec->mk;
    if (marker_n_alleles(mk) > 2) {
        rec->kind = BGEN_REC_MULTIALLELIC;
        return;
    }
    if (bw->has_min_dr2) {
        /* InfoConditionSatisfiedInternal for "DR2 >= x": the whole value
         * must parse */
        span v = bgen_info_value(info, "DR2");
        sc->info.l = 0;
        util_kputsn(v.s, (size_t)v.n, &sc->info);
        double x;
        if (plink2_scanadv_double(sc->info.s, &x) != sc->info.s + v.n || !(x >= bw->min_dr2)) return;
    }
    int n = bw->samples->n;
    plink2_geno *geno = sc->geno;
    for (int j = 0; j < n; ++j) geno[j] = import_call(&rec->calls[j], bw->samples->is_diploid[j]);
    if (bw->min_maf != 0.0 && maf(geno, n) < bw->min_maf) return;

    sc->block.l = 0;
    probability_block(bw, sc, geno, n);
    size_t zlen = compress_block(sc);

    kstring_t *r = &sc->rec;
    r->l = 0;
    span alleles = marker_alleles(mk);
    const char *tab = memchr(alleles.s, '\t', (size_t)alleles.n);
    int ref_len = (int)(tab - alleles.s);
    char chrom[12];
    snprintf(chrom, sizeof chrom, "%d", autosome_code(bw, marker_chrom(mk)));
    put_variant_id(r, mk, chrom, 2);
    put_u32(r, (uint32_t)(alleles.n - ref_len - 1));  /* ALT first */
    util_kputsn(tab + 1, (size_t)(alleles.n - ref_len - 1), r);
    put_u32(r, (uint32_t)ref_len);
    util_kputsn(alleles.s, (size_t)ref_len, r);
    finish_rec(sc, zlen, info, rec);

    for (int j = 0; j < n; ++j) rec->n_missing += geno[j].g == 3 && !geno[j].has_dosage;
    if (rec->n_missing > 0) {
        rec->missing = util_realloc(rec->missing, (size_t)rec->n_missing * sizeof *rec->missing);
        for (int j = 0, k = 0; j < n; ++j) {
            if (geno[j].g == 3 && !geno[j].has_dosage) rec->missing[k++] = j;
        }
    }
}
