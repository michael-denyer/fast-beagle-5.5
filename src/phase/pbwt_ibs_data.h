/*
 * Copyright (C) 2014-2021 Brian L. Browning
 * Ported to C from Beagle 5.5 (27Feb25) phase/PbwtIbsData.java; modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#ifndef PHASE_PBWT_IBS_DATA_H
#define PHASE_PBWT_IBS_DATA_H

#include <stdbool.h>

#include "beagleutil/pbwt_div_updater.h"
#include "phase/coded_steps.h"
#include "phase/phase_data.h"

/* The parameters of an IBS neighbour search over n_steps steps: the number
 * of candidates by iteration (10 after the stage-1 iterations), the buffer
 * and the stage-2 backoff in steps, and the batches of steps, which depend on
 * nthreads. */
typedef struct {
    int n_steps;
    int n_candidates;
    int n_overlap_steps;
    int max_backoff_steps;
    int steps_per_batch;
    int n_batches;
} pbwt_ibs_data;

void pbwt_ibs_data_init(pbwt_ibs_data *d, const phase_data *pd, int n_steps);

/* One batch's PBWT over the coded steps. pbwt_batch_init restarts the PBWT
 * and runs it over the batch's buffer steps; each pbwt_batch_next adds the
 * batch's next step (backward if bwd) to a and d and sets step, until the
 * batch is done. */
typedef struct {
    const coded_steps *cs;
    bool bwd;
    int step;
    int stop;
    int *a;   /* prefix array */
    int *d;   /* divergence array, n_haps + 1 entries */
    int *seq; /* one expanded row, private to this batch */
    pbwt_div_updater u;
} pbwt_batch;

void pbwt_batch_init(pbwt_batch *b, const pbwt_ibs_data *data, const coded_steps *cs, int batch, bool bwd);
bool pbwt_batch_next(pbwt_batch *b);
void pbwt_batch_free(pbwt_batch *b);

static inline int min_int(int a, int b) {
    return a < b ? a : b;
}

static inline int max_int(int a, int b) {
    return a > b ? a : b;
}

/* The neighbour search both stages run once per haplotype and step. It is
 * inline because calls into another file cost phasing 0.5% more instructions. */
typedef struct {
    int u, v;   /* [u, v) in PBWT order */
} hap_interval;

/* Beagle's one-edge-at-a-time search outward from position i, at most limit
 * wide, while either edge's match still covers step. The matches at d[0] and
 * d[n_haps] must not cover step, so the search stops there. */
static inline hap_interval pbwt_scan_interval(const int *d, int i, int step, int limit, bool bwd) {
    int u = i, v = i + 1;
    int left = d[u], right = d[v];
    if (bwd) {
        while (v - u < limit && (step <= left || step <= right)) {
            if (left <= right) right = min_int(d[++v], right);
            else left = min_int(d[--u], left);
        }
    } else {
        while (v - u < limit && (left <= step || right <= step)) {
            if (right <= left) right = max_int(d[++v], right);
            else left = max_int(d[--u], left);
        }
    }
    return (hap_interval){u, v};
}

/* Scanning a[u..v) cyclically from a random start, the first haplotype
 * outside a[i]'s sample and not IBS2 with it at step, or -1. */
static inline int pbwt_select_hap(const fixed_phase_data *fpd, int step, const int *a, int i, int u, int v, jrandom *r) {
    int n = v - u;
    if (n <= 1) return -1;
    int m_start = steps_start(&fpd->stage1_steps, step);
    int m_incl_end = fpd->stage1_steps.ends[step] - 1;
    int index = u + jrandom_next_int_bound(r, n);
    for (int j = 0; j < n; ++j, ++index) {
        if (index == v) index = u;
        if (index != i && !ibs2_are_ibs2(&fpd->stage1_ibs2, a[i] >> 1, a[index] >> 1, m_start, m_incl_end)) {
            return a[index];
        }
    }
    return -1;
}

#endif
