/*
 * Copyright (C) 2014-2021 Brian L. Browning
 * Ported to C from Beagle 5.5 (27Feb25) vcf/RefIt.java; modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#include "vcf/ref_it.h"

#include <assert.h>
#include <math.h>
#include <stdlib.h>

#include "blbutil/line_reader.h"
#include "blbutil/trace.h"
#include "blbutil/utilities.h"
#include "bref/seq_coder3.h"
#include "jcompat/jnum.h"
#include "vcf/block_reader.h"
#include "vcf/filter_util.h"
#include "vcf/ref_gt_rec.h"
#include "vcf/vcf_header.h"

/* A batch is filled in order, then read in order. No mutation after publication. */
typedef struct {
    ref_gt_rec **v;
    int n, cap;
} rec_batch;

static void append(rec_batch *q, ref_gt_rec *rec) {
    if (q->n == q->cap) {
        q->cap = q->cap == 0 ? 64 : 2 * q->cap;
        q->v = util_realloc(q->v, (size_t)q->cap * sizeof *q->v);
    }
    q->v[q->n++] = rec;
}

typedef struct {
    line_reader *reader;
    vcf_header header;
    block_reader *blocks;
    const str_set *exclude;
    seq_coder3 *coder;
    int max_seq_coded_alleles;
    int max_seq_coding_major_cnt;
    int last_chrom;
    rec_batch pending, ready;
    int next;
} ref_it;

static void flush_compressed(ref_it *it) {
    assert(it->next == it->ready.n);
    seq_coder3_flush(it->coder);
    rec_batch empty = it->ready;
    it->ready = it->pending;
    it->pending = empty;
    it->pending.n = it->next = 0;
}

/* RefIt.applySeqCoding */
static bool apply_seq_coding(const ref_it *it, const ref_gt_rec *rec) {
    int n_alleles = marker_n_alleles(&rec->marker);
    if (n_alleles > it->max_seq_coded_alleles) return false;
    int maj_cnt = rec->n_haps;
    for (int a = 0; a < n_alleles; ++a) {
        if (a != rec->major_allele) maj_cnt -= rec->hap_list_len[a];
    }
    return maj_cnt <= it->max_seq_coding_major_cnt;
}

/* RefIt.fillRecBuffer */
static void fill(ref_it *it) {
    while (it->next == it->ready.n) {
        ref_gt_rec *rec = block_reader_next(it->blocks);
        if (rec == NULL) {
            flush_compressed(it);
            return;
        }
        if (!filter_accept_marker(it->exclude, &rec->marker)) {
            ref_gt_rec_release(rec);
            continue;
        }
        int chrom = rec->marker.chrom_index;
        if (it->last_chrom == -1) it->last_chrom = chrom;
        if (chrom != it->last_chrom) {
            flush_compressed(it);
            it->last_chrom = chrom;
        }
        if (apply_seq_coding(it, rec) && !seq_coder3_add(it->coder, rec)) {
            flush_compressed(it);
            if (!seq_coder3_add(it->coder, rec)) util_exit("java.lang.AssertionError: SeqCoder3.add");
        }
        append(&it->pending, rec);
    }
}

static const sample_file_it_ops ref_it_ops;

/* RefIt.create(...): reading, parsing and sequence coding the VCF records. */
sample_file_it ref_it_open(const char *path, const str_set *exclude_samples, const str_set *exclude_markers,
        int n_threads) {
    ref_it *it = util_malloc(sizeof *it);
    *it = (ref_it){0};
    it->reader = line_reader_open(path, n_threads);
    it->exclude = exclude_markers;
    it->last_chrom = -1;
    kstring_t line = {0, 0, NULL};
    vcf_header_read(&it->header, it->reader, &line, exclude_samples);
    if (trace_on()) vcf_header_trace(&it->header, "T1b-ref");

    int n_samples = it->header.samples.n;
    it->coder = seq_coder3_new(n_samples, seq_coder3_default_max_nseq(n_samples));
    int max_nseq = seq_coder3_max_nseq(it->coder);
    it->max_seq_coded_alleles = max_nseq < SEQ_CODER3_MAX_NALLELES ? max_nseq : SEQ_CODER3_MAX_NALLELES;
    /* (int) Math.floor(nHaps*0.995f - 1): the product and difference are float. */
    float threshold = (float)(n_samples << 1) * SEQ_CODER3_COMPRESS_FREQ_THRESHOLD - 1.0f;
    it->max_seq_coding_major_cnt = jnum_d2i(floor((double)threshold));
    it->blocks = block_reader_open(it->reader, line, &it->header, n_threads);
    fill(it);
    return (sample_file_it){&ref_it_ops, it};
}

static const samples *ref_it_samples(const void *self) {
    const ref_it *it = self;
    return &it->header.samples;
}

/* RefIt.next */
static void *ref_it_next(void *self) {
    ref_it *it = self;
    if (it->next == it->ready.n) return NULL;
    ref_gt_rec *rec = it->ready.v[it->next++];
    if (trace_on()) ref_gt_rec_trace(rec);
    if (it->next == it->ready.n) fill(it);
    return rec;
}

static void ref_it_close(void *self) {
    ref_it *it = self;
    block_reader_close(it->blocks);
    seq_coder3_free(it->coder);
    for (int j = it->next; j < it->ready.n; ++j) ref_gt_rec_release(it->ready.v[j]);
    for (int j = 0; j < it->pending.n; ++j) ref_gt_rec_release(it->pending.v[j]);
    free(it->ready.v);
    free(it->pending.v);
    vcf_header_free(&it->header);
    line_reader_close(it->reader);
    free(it);
}

static const sample_file_it_ops ref_it_ops = {.samples = ref_it_samples, .next = ref_it_next, .close = ref_it_close,
        .marker = ref_gt_rec_it_marker, .release = ref_gt_rec_it_release};
