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
#include "bgen/bgen_writer.h"

#include <stdbool.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/kstring.h>
#include <libdeflate.h>

#include "bgen/bgen_internal.h"
#include "bgen/plink2_num.h"
#include "blbutil/kstring_util.h"
#include "blbutil/utilities.h"

enum { BGEN_HEADER_LEN = 20, BGEN_FLAGS = 0x80000009 };

void put_u16(kstring_t *s, uint32_t v) {
    if (v > 0xffff) util_exit("bgen: field of %u bytes is too long for BGEN", v);
    util_kputc_((char)(v & 0xff), s);
    util_kputc_((char)(v >> 8), s);
}

void put_u32(kstring_t *s, uint32_t v) {
    for (int k = 0; k < 4; ++k) util_kputc_((char)((v >> (8 * k)) & 0xff), s);
}

static void write_bytes(bgen_writer *bw, const void *p, size_t n) {
    if (fwrite(p, 1, n, bw->bgen) != n) util_exit("Error writing %s", bw->bgen_path);
}

/* Spaces separate the .sample columns, and plink2 also splits its own sample
 * file at any byte up to a space. */
static void check_sample_ids(const par *p, const samples *s) {
    for (int j = 0; j < s->n; ++j) {
        const char *id = s->ids[j];
        if (p->bgen == BGEN_PLINK2 && strcmp(id, "0") == 0) util_exit("bgen=plink2: sample ID cannot be '0'");
        for (const char *c = id; *c != '\0'; ++c)
            if ((unsigned char)*c <= ' ')
                util_exit("bgen=: sample ID '%s' contains whitespace or a control character, which splits it in the .sample file", id);
    }
}

bgen_writer *bgen_writer_open(const par *p, const run_outputs *out, const samples *s) {
    check_sample_ids(p, s);
    bgen_writer *bw = util_malloc(sizeof *bw);
    *bw = (bgen_writer){0};
    bw->mode = p->bgen;
    bw->outputs = out;
    bw->bgen_path = run_outputs_path(out, RUN_OUTPUT_BGEN);
    bw->sample_path = run_outputs_path(out, RUN_OUTPUT_SAMPLE);
    bw->info_path = run_outputs_path(out, RUN_OUTPUT_INFO);
    bw->samples = s;
    bw->has_min_dr2 = p->has_bgen_min_dr2;
    bw->min_dr2 = p->bgen_min_dr2;
    /* EnforceFreqConstraints: defend against floating point error */
    bw->min_maf = p->bgen_min_maf * (1.0 - 0x1p-44);
    bw->autosome_ct = p->bgen_chr_set;
    bw->bits = p->bgen_bits;
    bw->max = (1u << p->bgen_bits) - 1;
    bw->n_missing = util_malloc((size_t)(s->n > 0 ? s->n : 1) * sizeof *bw->n_missing);
    for (int j = 0; j < s->n; ++j) bw->n_missing[j] = 0;
    bw->chrom_index = -1;
    bw->bgen = run_outputs_open_stream(out, RUN_OUTPUT_BGEN);
    bw->info_file = run_outputs_open_stream(out, RUN_OUTPUT_INFO);
    fputs("CHROM\tPOS\tID\tREF\tALT\tDR2\tAF\tIMP\n", bw->info_file);

    uint32_t sample_block_len = 8;
    for (int j = 0; j < s->n; ++j) sample_block_len += 2 + (uint32_t)strlen(s->ids[j]);
    kstring_t *h = &bw->rec;
    put_u32(h, BGEN_HEADER_LEN + sample_block_len);
    put_u32(h, BGEN_HEADER_LEN);
    put_u32(h, 0);  /* variant count, written at close */
    put_u32(h, (uint32_t)s->n);
    util_kputsn("bgen", 4, h);
    put_u32(h, BGEN_FLAGS);
    put_u32(h, sample_block_len);
    put_u32(h, (uint32_t)s->n);
    for (int j = 0; j < s->n; ++j) {
        size_t len = strlen(s->ids[j]);
        put_u16(h, (uint32_t)len);
        util_kputsn(s->ids[j], len, h);
    }
    write_bytes(bw, h->s, h->l);
    h->l = 0;
    return bw;
}

bgen_scratch *bgen_scratch_new(const bgen_writer *bw) {
    bgen_scratch *sc = util_malloc(sizeof *sc);
    *sc = (bgen_scratch){0};
    sc->compressor = libdeflate_alloc_compressor(6);
    if (sc->compressor == NULL) util_exit("libdeflate_alloc_compressor failed");
    sc->geno = util_malloc((size_t)(bw->samples->n > 0 ? bw->samples->n : 1) * sizeof *sc->geno);
    return sc;
}

void bgen_scratch_free(bgen_scratch *sc) {
    libdeflate_free_compressor(sc->compressor);
    free(sc->geno);
    free(sc->probs);
    free(sc->block.s);
    free(sc->rec.s);
    free(sc->info.s);
    free(sc->zbuf);
    free(sc);
}

static void release_calls(bgen_rec *rec) {
    free(rec->calls);
    free(rec->hap_q);
    rec->calls = NULL;
    rec->hap_q = NULL;
}

bgen_rec *bgen_rec_begin(const bgen_writer *bw, bgen_rec *rec, const marker *mk) {
    if (rec == NULL) {
        rec = util_malloc(sizeof *rec);
        *rec = (bgen_rec){0};
    }
    release_calls(rec);
    size_t n = (size_t)bw->samples->n;
    rec->mk = mk;
    if (bw->mode == BGEN_PLINK2) {
        rec->calls = util_malloc(n * sizeof *rec->calls);
        return rec;
    }
    /* PLINK reads a reference-only site as REF and the missing ALT label ".". */
    int n_alleles = marker_n_alleles(mk);
    rec->n_alleles = n_alleles == 1 ? 2 : n_alleles;
    rec->hap_q = util_malloc(n * 2 * (size_t)(rec->n_alleles - 1) * sizeof *rec->hap_q);
    rec->max = bw->max;
    return rec;
}

void bgen_rec_set_gt(bgen_rec *rec, int s, int a1, int a2, const char *ds) {
    if (rec->calls != NULL) {
        rec->calls[s] = (bgen_call){a1, a2, ds};
        return;
    }
    int per_hap = rec->n_alleles - 1;
    uint32_t *q = sample_q(rec, s);
    for (int a = 0; a < per_hap; ++a) {
        q[a] = a1 == a ? rec->max : 0;
        q[per_hap + a] = a2 == a ? rec->max : 0;
    }
}

void bgen_rec_set_probs(bgen_rec *rec, int s, int a1, int a2, const char *ds, const float *p1, const float *p2) {
    /* Every haplotype of a reference-only site carries REF, and p1 and p2
     * have no value for its missing ALT. */
    if (rec->calls != NULL || marker_n_alleles(rec->mk) == 1) {
        bgen_rec_set_gt(rec, s, a1, a2, ds);
        return;
    }
    int n = rec->n_alleles;
    uint32_t *q = sample_q(rec, s);
    bgen_quantise(p1, n, rec->max, q);
    if (p2 != NULL) bgen_quantise(p2, n, rec->max, q + (n - 1));
}

void bgen_rec_free(bgen_rec *rec) {
    if (rec == NULL) return;
    release_calls(rec);
    free(rec->bytes);
    free(rec->info.s);
    free(rec->missing);
    free(rec);
}

void bgen_pack_bits(const uint32_t *v, size_t n, int bits, uint8_t *out) {
    uint32_t acc = 0;
    int acc_bits = 0;
    for (size_t k = 0; k < n; ++k) {
        acc |= v[k] << acc_bits;
        acc_bits += bits;
        for (; acc_bits >= 8; acc_bits -= 8) {
            *out++ = (uint8_t)acc;
            acc >>= 8;
        }
    }
    if (acc_bits > 0) *out = (uint8_t)acc;
}

void put_bits(kstring_t *b, const uint32_t *v, size_t n, int bits) {
    size_t len = (n * (size_t)bits + 7) / 8;
    if (ks_resize(b, b->l + len) != 0) util_oom();
    bgen_pack_bits(v, n, bits, (uint8_t *)b->s + b->l);
    b->l += len;
}

uint32_t *probs_buf(bgen_scratch *sc, size_t n) {
    if (n > sc->probs_len) {
        sc->probs = util_realloc(sc->probs, n * sizeof *sc->probs);
        sc->probs_len = n;
    }
    return sc->probs;
}

size_t compress_block(bgen_scratch *sc) {
    size_t bound = libdeflate_zlib_compress_bound(sc->compressor, sc->block.l);
    if (bound > sc->zbuf_len) {
        sc->zbuf = util_realloc(sc->zbuf, bound);
        sc->zbuf_len = bound;
    }
    size_t zlen = libdeflate_zlib_compress(sc->compressor, sc->block.s, sc->block.l, sc->zbuf, bound);
    if (zlen == 0) util_exit("bgen: libdeflate_zlib_compress failed");
    return zlen;
}

span bgen_info_value(span info, const char *key) {
    size_t n = strlen(key);
    const char *p = info.s, *end = info.s + info.n;
    while (p < end) {
        const char *stop = memchr(p, ';', (size_t)(end - p));
        if (stop == NULL) stop = end;
        if ((size_t)(stop - p) > n && memcmp(p, key, n) == 0 && p[n] == '=') return (span){p + n + 1, (int)(stop - p - n - 1)};
        p = stop + 1;
    }
    return (span){".", 1};
}

bool bgen_info_flag(span info, const char *key) {
    size_t n = strlen(key);
    const char *p = info.s, *end = info.s + info.n;
    while (p < end) {
        const char *stop = memchr(p, ';', (size_t)(end - p));
        if (stop == NULL) stop = end;
        if ((size_t)(stop - p) == n && memcmp(p, key, n) == 0) return true;
        p = stop + 1;
    }
    return false;
}

void finish_rec(bgen_scratch *sc, size_t zlen, span info, bgen_rec *rec) {
    kstring_t *r = &sc->rec;
    if (sc->block.l > UINT32_MAX || zlen > UINT32_MAX - 4) util_exit("bgen: record too large for BGEN");
    put_u32(r, (uint32_t)(zlen + 4));
    put_u32(r, (uint32_t)sc->block.l);
    rec->kind = BGEN_REC_WRITE;
    rec->len = r->l + zlen;
    rec->bytes = util_realloc(rec->bytes, rec->len);
    memcpy(rec->bytes, r->s, r->l);
    memcpy(rec->bytes + r->l, sc->zbuf, zlen);

    const marker *mk = rec->mk;
    span id = marker_id(mk), alleles = marker_alleles(mk);
    const char *tab = memchr(alleles.s, '\t', (size_t)alleles.n);
    int ref_len = (int)(tab - alleles.s);
    span dr2 = bgen_info_value(info, "DR2"), af = bgen_info_value(info, "AF");
    util_ksprintf(&rec->info, "%s\t%d\t%.*s\t%.*s\t%.*s\t%.*s\t%.*s\t%d\n", marker_chrom(mk), mk->pos, id.n, id.s, ref_len,
            alleles.s, alleles.n - ref_len - 1, tab + 1, dr2.n, dr2.s, af.n, af.s, bgen_info_flag(info, "IMP"));
}

void put_variant_id(kstring_t *r, const marker *mk, const char *chrom, int n_alleles) {
    span id = marker_id(mk);
    put_u16(r, 0);
    put_u16(r, (uint32_t)id.n);
    util_kputsn(id.s, (size_t)id.n, r);
    put_u16(r, (uint32_t)strlen(chrom));
    util_kputs(chrom, r);
    put_u32(r, (uint32_t)mk->pos);
    put_u16(r, (uint32_t)n_alleles);
}

void bgen_writer_encode(const bgen_writer *bw, bgen_scratch *sc, span info, bgen_rec *rec) {
    rec->kind = BGEN_REC_FILTERED;
    rec->len = 0;
    rec->info.l = 0;
    rec->n_missing = 0;
    if (bw->mode == BGEN_PHASED) phased_encode(bw, sc, info, rec);
    else plink2_encode(bw, sc, info, rec);
    release_calls(rec);
}

void bgen_writer_put(bgen_writer *bw, bgen_rec *rec) {
    const marker *mk = rec->mk;
    if (bw->mode == BGEN_PLINK2 && mk->chrom_index != bw->chrom_index) {
        bgen_writer_check_chrom(bw, marker_chrom(mk));
        bw->chrom_index = mk->chrom_index;
    }
    if (rec->kind == BGEN_REC_MULTIALLELIC) ++bw->n_multiallelic;
    if (rec->kind == BGEN_REC_WRITE) {
        write_bytes(bw, rec->bytes, rec->len);
        if (fwrite(rec->info.s, 1, rec->info.l, bw->info_file) != rec->info.l) util_exit("Error writing %s", bw->info_path);
        ++bw->n_variants;
        for (int k = 0; k < rec->n_missing; ++k) ++bw->n_missing[rec->missing[k]];
    }
}

/* ExportOxSample: no phenotypes, FID 0, sex unknown. */
static void write_sample_file(bgen_writer *bw) {
    FILE *f = run_outputs_open_stream(bw->outputs, RUN_OUTPUT_SAMPLE);
    fputs("ID_1 ID_2 missing sex\n0 0 0 D\n", f);
    double recip = bw->n_variants == 0 ? 0.0 : 1.0 / (double)bw->n_variants;
    char buf[16];
    for (int j = 0; j < bw->samples->n; ++j) {
        plink2_dtoa_g_unit((double)bw->n_missing[j] * recip, buf);
        fprintf(f, "0 %s %s NA\n", bw->samples->ids[j], buf);
    }
    bool write_failed = ferror(f);
    if (fclose(f) != 0 || write_failed) util_exit("Error writing %s", bw->sample_path);
}

void bgen_writer_close(bgen_writer *bw) {
    if (bw->n_multiallelic > 0) {
        fprintf(stderr, "bgen=plink2: skipped %ld multiallelic record%s, as plink2 --import-max-alleles 2 would\n",
                bw->n_multiallelic, bw->n_multiallelic == 1 ? "" : "s");
    }
    if (bw->mode == BGEN_PLINK2 && bw->n_variants == 0) util_exit("bgen=plink2: no variants remaining after the bgen filters");
    bw->rec.l = 0;
    put_u32(&bw->rec, bw->n_variants);
    if (fseek(bw->bgen, 8, SEEK_SET) != 0) util_exit("Error writing %s", bw->bgen_path);
    write_bytes(bw, bw->rec.s, bw->rec.l);
    if (fclose(bw->bgen) != 0) util_exit("Error writing %s", bw->bgen_path);
    if (fclose(bw->info_file) != 0) util_exit("Error writing %s", bw->info_path);
    write_sample_file(bw);
    run_outputs_complete_bgen(bw->outputs);
    free(bw->rec.s);
    free(bw->n_missing);
    free(bw);
}
