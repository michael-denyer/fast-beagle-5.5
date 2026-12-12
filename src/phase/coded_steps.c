/*
 * Copyright (C) 2014-2021 Brian L. Browning
 * Ported to C from Beagle 5.5 (27Feb25) phase/CodedSteps.java and the parts
 * of vcf/XRefGT.java it uses; modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#include "phase/coded_steps.h"

#include <stdlib.h>
#include <string.h>

#include <htslib/khash.h>

#include "blbutil/bit_array.h"
#include "blbutil/parallel.h"
#include "blbutil/utilities.h"

KHASH_MAP_INIT_INT(seq_index, int)

typedef struct {
    coded_steps *cs;
    const fixed_phase_data *fpd;
    khash_t(seq_index) *map;
    int *seq;
} step_worker;

/* For up to eight consecutive bits of one word, BitArray.hash folds each
 * bit into a distinct position. Index by the bits themselves and still
 * assign IDs in order of first appearance. */
static coded_step short_step(const coded_steps *cs, int from, int width) {
    int ids[256];
    unsigned size = 1u << width;
    for (unsigned k = 0; k < size; ++k) ids[k] = -1;
    int word = from >> 6, shift = from & 63;
    uint8_t *seq = util_malloc((size_t)cs->n_haps);
    int n_seq = 0;
    for (int h = 0; h < cs->n_haps; ++h) {
        unsigned key = (unsigned)(cs->haps[h][word] >> shift) & (size - 1);
        if (ids[key] < 0) ids[key] = n_seq++;
        seq[h] = (uint8_t)ids[key];
    }
    return (coded_step){n_seq, seq};
}

/* Keep Java's hash collisions for longer or multi-word sequences. */
static coded_step hashed_step(step_worker *w, int from, int to) {
    const coded_steps *cs = w->cs;
    int n_seq = 0;
    kh_clear(seq_index, w->map);
    for (int h = 0; h < cs->n_haps; ++h) {
        int absent;
        khiter_t k = kh_put(seq_index, w->map, (khint32_t)bit_array_hash(cs->haps[h], from, to), &absent);
        if (absent < 0) util_oom();
        if (absent) kh_value(w->map, k) = n_seq++;
        w->seq[h] = kh_value(w->map, k);
    }
    if (n_seq <= UINT8_MAX + 1) {
        uint8_t *ids = util_malloc((size_t)cs->n_haps);
        for (int h = 0; h < cs->n_haps; ++h) ids[h] = (uint8_t)w->seq[h];
        return (coded_step){n_seq, ids};
    }
    size_t bytes = (size_t)cs->n_haps * sizeof *w->seq;
    int *ids = util_malloc(bytes);
    memcpy(ids, w->seq, bytes);
    return (coded_step){n_seq, ids};
}

static void step_task(void *worker, int j) {
    step_worker *w = worker;
    const steps *st = &w->fpd->stage1_steps;
    int from = w->fpd->stage1_hap_bits[steps_start(st, j)];
    int to = w->fpd->stage1_hap_bits[st->ends[j]];
    int width = to - from;
    if (width > 0 && width <= 8 && (from & 63) + width <= 64) {
        w->cs->rows[j] = short_step(w->cs, from, width);
    } else {
        w->cs->rows[j] = hashed_step(w, from, to);
    }
}

const int *coded_steps_ids(const coded_steps *cs, int step, int *scratch) {
    const coded_step *row = &cs->rows[step];
    if (row->n_seq > UINT8_MAX + 1) return row->ids;
    const uint8_t *ids = row->ids;
    for (int h = 0; h < cs->n_haps; ++h) scratch[h] = ids[h];
    return scratch;
}

void coded_steps_init(coded_steps *cs, const phase_data *pd) {
    const fixed_phase_data *fpd = pd->fpd;
    const steps *st = &fpd->stage1_steps;
    int n_targ_haps = fpd_n_targ_haps(fpd);
    cs->n_steps = st->n;
    cs->n_haps = n_targ_haps + fpd->n_ref_haps;
    cs->haps = util_malloc((size_t)cs->n_haps * sizeof *cs->haps);
    /* EstPhase.phasedHaps copies the target haplotypes: phasing a sample
     * during the iteration must not change what the others see. */
    size_t n_words = ((size_t)fpd->stage1_hap_bits[fpd->n_stage1] + 63) >> 6;
    size_t n_bytes = n_words * sizeof(uint64_t);
    cs->targ_bits = util_malloc((size_t)n_targ_haps * n_bytes);
    for (int s = 0; s < pd->n_samples; ++s) {
        uint64_t *h1 = cs->targ_bits + (size_t)(s << 1) * n_words;
        uint64_t *h2 = h1 + n_words;
        memcpy(h1, pd->phase[s].hap1, n_bytes);
        memcpy(h2, pd->phase[s].hap2, n_bytes);
        cs->haps[s << 1] = h1;
        cs->haps[(s << 1) | 1] = h2;
    }
    for (int h = 0; h < fpd->n_ref_haps; ++h) cs->haps[n_targ_haps + h] = fpd->stage1_ref_haps[h];

    cs->rows = util_malloc((size_t)cs->n_steps * sizeof *cs->rows);
    int n_threads = parallel_threads(pd->par->nthreads, cs->n_steps);
    step_worker *workers = util_malloc((size_t)n_threads * sizeof *workers);
    for (int t = 0; t < n_threads; ++t) {
        workers[t] = (step_worker){cs, fpd, kh_init(seq_index), util_malloc((size_t)cs->n_haps * sizeof(int))};
    }
    parallel_for(n_threads, cs->n_steps, workers, sizeof *workers, step_task);
    for (int t = 0; t < n_threads; ++t) {
        free(workers[t].seq);
        kh_destroy(seq_index, workers[t].map);
    }
    free(workers);
}

void coded_steps_free_rows(coded_steps *cs) {
    if (!cs->rows) return;
    for (int j = 0; j < cs->n_steps; ++j) free(cs->rows[j].ids);
    free(cs->rows);
    cs->rows = NULL;
}

void coded_steps_free(coded_steps *cs) {
    coded_steps_free_rows(cs);
    free(cs->haps);
    free(cs->targ_bits);
}
