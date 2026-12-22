/*
 * Copyright (C) 2005-2026 Shaun Purcell, Christopher Chang
 * Ported to C from PLINK 2.0 v2.0.0-a.7.8 plink2_import.cc (VCF dosage and
 * hardcall import), plink2_data.cc (ApplyHardCallThreshPhased),
 * plink2_pvar.cc (--extract-if-info), plink2_filter.cc (--maf) and
 * plink2_export.cc (--export bgen-1.2, .sample); modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#ifndef BGEN_BGEN_INTERNAL_H
#define BGEN_BGEN_INTERNAL_H

/* Private to src/bgen and its tests. */

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>

#include <htslib/kstring.h>

#include "bgen/bgen_writer.h"

/* A sample after plink2's import: hardcall g (3 = missing), the stored
 * dosage, hardcall phase (pi: the GT was 1|0) and dosage phase. */
typedef struct {
    int g;
    bool has_dosage, hp, pi, has_dphase;
    int32_t d, dphase;
} plink2_geno;

struct bgen_writer {
    bgen_mode mode;
    const run_outputs *outputs;
    FILE *bgen, *info_file;
    const char *bgen_path, *sample_path, *info_path;
    const samples *samples;
    bool has_min_dr2;
    double min_dr2, min_maf;
    int bits;
    uint32_t max;
    uint32_t n_variants;
    long n_multiallelic;
    uint32_t *n_missing;
    int chrom_index;
    int autosome_ct;
    kstring_t rec;
};

/* bgen=plink2: one sample's fields as the VCF record prints them, its GT
 * alleles and its DS string, NULL when not printed. */
typedef struct {
    int a1, a2;
    const char *ds;
} bgen_call;

/* What bgen_writer_put does with an encoded record. */
typedef enum { BGEN_REC_WRITE, BGEN_REC_FILTERED, BGEN_REC_MULTIALLELIC } bgen_rec_kind;

/* The calls live from bgen_rec_begin to bgen_writer_encode, so records
 * waiting to be put hold only their output. For BGEN_REC_WRITE, bytes holds
 * the record header and compressed probability data, info the .info row,
 * and missing the n_missing samples plink2 counts as missing in the .sample
 * file. */
struct bgen_rec {
    const marker *mk;
    bgen_call *calls;  /* bgen=plink2: per sample; NULL for bgen=phased */
    /* bgen=phased: for each sample's two haplotypes, the probabilities of
     * alleles 0 to n_alleles - 2 from bgen_quantise, an exact call's as 0 or
     * max; a haploid sample's second haplotype may be unset. NULL for
     * bgen=plink2 */
    uint32_t *hap_q;
    int n_alleles;     /* bgen=phased: the BGEN record's allele count */
    uint32_t max;      /* the value of probability 1 in hap_q */
    bgen_rec_kind kind;
    uint8_t *bytes;
    size_t len;
    kstring_t info;
    int *missing;
    int n_missing;
};

struct bgen_scratch {
    struct libdeflate_compressor *compressor;
    plink2_geno *geno;
    uint32_t *probs;
    size_t probs_len;
    kstring_t block, rec, info;
    uint8_t *zbuf;
    size_t zbuf_len;
};

/* Sample s's part of hap_q, haplotype by haplotype. */
static inline uint32_t *sample_q(const bgen_rec *rec, int s) {
    return rec->hap_q + (size_t)s * 2 * (size_t)(rec->n_alleles - 1);
}

/* bgen_writer.c */

void put_u16(kstring_t *s, uint32_t v);
void put_u32(kstring_t *s, uint32_t v);

/* The n values v[0, n), each below 2^bits, as BGEN v1.2 packs them: value k
 * in bits k*bits to (k+1)*bits - 1 counting from the low bit of out[0], and
 * zero bits after the last value. Writes (n*bits + 7)/8 bytes. */
void bgen_pack_bits(const uint32_t *v, size_t n, int bits, uint8_t *out);

/* Appends v[0, n) packed at bits each. */
void put_bits(kstring_t *b, const uint32_t *v, size_t n, int bits);

/* sc->probs with room for n values. */
uint32_t *probs_buf(bgen_scratch *sc, size_t n);

/* Deflates sc->block into sc->zbuf and returns the compressed length. */
size_t compress_block(bgen_scratch *sc);

/* In a VCF INFO field (semicolon-separated entries, as printed): the value
 * of entry key=value, or "." if there is none; and whether a flag entry
 * that is exactly key is present. Keys match whole entries only. */
span bgen_info_value(span info, const char *key);
bool bgen_info_flag(span info, const char *key);

/* The start of a BGEN variant record, up to its allele count. */
void put_variant_id(kstring_t *r, const marker *mk, const char *chrom, int n_alleles);

/* The record header sc->rec, then the zlen compressed bytes in sc->zbuf,
 * as a BGEN_REC_WRITE record, and its .info row: the fields BGEN has no
 * place for, as the VCF prints them. */
void finish_rec(bgen_scratch *sc, size_t zlen, span info, bgen_rec *rec);

/* bgen_plink2.c */

/* The bgen=plink2 encoding of rec, or its kind when plink2 would not
 * export it. */
void plink2_encode(const bgen_writer *bw, bgen_scratch *sc, span info, bgen_rec *rec);

/* bgen_phased.c */

/* Probabilities p[0, n) summing to 1 as integers summing to max: each
 * p * max rounded down, then one more to the largest remainders, lower
 * alleles first on ties (the BGEN v1.2 specification's suggested method).
 * Writes the values for alleles 0 to n-2; BGEN leaves the last implied. */
void bgen_quantise(const float *p, int n, uint32_t max, uint32_t *out);

/* A bgen=phased record: every allele in VCF order and the chromosome as
 * the VCF names it. */
void phased_encode(const bgen_writer *bw, bgen_scratch *sc, span info, bgen_rec *rec);

#endif
