/*
 * Copyright (C) 2014-2021 Brian L. Browning
 * Ported to C from Beagle 5.5 (27Feb25) phase/PbwtPhaseIbs.java and
 * phase/PbwtIbsData.java; modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#include "phase/pbwt_phase_ibs.h"

#include <stdio.h>
#include <stdlib.h>

#include <htslib/kstring.h>

#include "blbutil/parallel.h"
#include "blbutil/trace.h"
#include "blbutil/utilities.h"
#include "jcompat/jrandom.h"
#include "phase/pbwt_ibs_data.h"

static int min_int(int a, int b) {
    return a < b ? a : b;
}

static int max_int(int a, int b) {
    return a > b ? a : b;
}

/* Scanning a[u..v) cyclically from a random start, the first haplotype
 * outside a[i]'s sample and not IBS2 with it, or -1. */
static int select_hap(const pbwt_phase_ibs *pi, int step, const int *a, int i, int u, int v, jrandom *r) {
    int n = v - u;
    if (n <= 1) return -1;
    const fixed_phase_data *fpd = pi->pd->fpd;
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

typedef struct {
    int u, v;   /* [u, v) in PBWT order */
} hap_interval;

/* Beagle's one-edge-at-a-time search. */
static hap_interval scan_interval(const int *d, int i, int step, int limit, bool bwd) {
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

typedef struct {
    int left, right;   /* distances to the first strictly worse edges */
} edge_jumps;

/* A later match end is better backward, an earlier start forward. */
static bool as_good(int a, int b, bool bwd) {
    return bwd ? a >= b : a <= b;
}

/* Skip an already measured run when its first edge is at least as good
 * as d[i]. Each pass is linear, since a skipped edge is never visited again. */
static void build_jumps(const int *d, int n, bool bwd, edge_jumps *jumps) {
    for (int i = 1; i < n; ++i) {
        int j = i - 1;
        while (j > 0 && as_good(d[j], d[i], bwd)) j -= jumps[j].left;
        jumps[i].left = i - j;
    }
    for (int i = n - 1; i > 0; --i) {
        int j = i + 1;
        while (j < n && as_good(d[j], d[i], bwd)) j += jumps[j].right;
        jumps[i].right = j - i;
    }
}

/* The scan chooses the better side (right on ties) until its bound
 * worsens. A full jump lands on the new bound. A partial one fills the
 * interval. Neither sentinel can pass the step test. */
static hap_interval jump_interval(const int *d, int i, int step, int limit, bool bwd, const edge_jumps *jumps) {
    int u = i, v = i + 1;
    while (v - u < limit) {
        int room = limit - (v - u);
        if (as_good(d[v], d[u], bwd)) {
            if (!as_good(d[v], step, bwd)) break;
            v += min_int(room, jumps[v].right);
        } else {
            if (!as_good(d[u], step, bwd)) break;
            u -= min_int(room, jumps[u].left);
        }
    }
    return (hap_interval){u, v};
}

static int *ibs_haps(const pbwt_phase_ibs *pi, const pbwt_batch *pb, edge_jumps *jumps) {
    int n = pb->cs->n_haps;
    int step = pb->step;
    int *d = pb->d;
    const int *a = pb->a;
    d[0] = d[n] = pb->bwd ? step - 2 : step + 2;
    if (jumps) build_jumps(d, n, pb->bwd, jumps);
    jrandom r;
    jrandom_init(&r, jrandom_seed_plus(phase_data_seed(pi->pd), step));
    int *selected = util_malloc((size_t)pi->n_targ_haps * sizeof *selected);
    for (int i = 0; i < n; ++i) {
        if (a[i] >= pi->n_targ_haps) continue;
        hap_interval s = jumps ? jump_interval(d, i, step, pi->n_candidates, pb->bwd, jumps)
                               : scan_interval(d, i, step, pi->n_candidates, pb->bwd);
        selected[a[i]] = select_hap(pi, step, a, i, s.u, s.v, &r);
    }
    return selected;
}

static void trace(const pbwt_phase_ibs *pi, bool use_bwd) {
    const phase_data *pd = pi->pd;
    const coded_steps *cs = pi->cs;
    char seam[32];
    snprintf(seam, sizeof seam, "T3d-%d-%s", pd->it, use_bwd ? "bwd" : "fwd");
    trace_line(seam, "ibs\t%d\t%s\t%d\t%d\t%d", pd->it, use_bwd ? "true" : "false", pi->n_candidates,
            pi->steps_per_batch, pi->n_overlap_steps);
    kstring_t s = {0, 0, NULL};
    for (int j = 0; j < cs->n_steps; ++j) {
        s.l = 0;
        ksprintf(&s, "code\t%d\t%d\t", j, cs->n_seq[j]);
        for (int h = 0; h < cs->n_haps; ++h) {
            if (h > 0) kputc(',', &s);
            kputw(cs->hap_to_seq[j][h], &s);
        }
        trace_line(seam, "%s", s.s);
    }
    for (int j = 0; j < pi->n_steps; ++j) {
        s.l = 0;
        ksprintf(&s, "ibsHaps\t%d\t", j);
        for (int h = 0; h < pi->n_targ_haps; ++h) {
            if (h > 0) kputc(',', &s);
            kputw(pi->ibs_haps[j][h], &s);
        }
        trace_line(seam, "%s", s.s);
    }
    free(s.s);
}

typedef struct {
    const pbwt_ibs_data *data;
    pbwt_phase_ibs *pi;
    bool use_bwd;
} batch_job;

static void batch_task(void *worker, int b) {
    const batch_job *job = worker;
    pbwt_batch pb;
    pbwt_batch_init(&pb, job->data, job->pi->cs, b, job->use_bwd);
    /* Building both tables pays off only when many long scans share them. */
    const int min_jump_candidates = 45;
    int n = pb.cs->n_haps;
    bool use_jumps = n == job->pi->n_targ_haps && job->pi->n_candidates >= min_jump_candidates;
    edge_jumps *jumps = use_jumps ? util_malloc((size_t)n * sizeof *jumps) : NULL;
    while (pbwt_batch_next(&pb)) {
        job->pi->ibs_haps[pb.step] = ibs_haps(job->pi, &pb, jumps);
    }
    free(jumps);
    pbwt_batch_free(&pb);
}

void pbwt_phase_ibs_init(pbwt_phase_ibs *pi, phase_data *pd, const coded_steps *cs, bool use_bwd) {
    const fixed_phase_data *fpd = pd->fpd;
    pbwt_ibs_data data;
    pbwt_ibs_data_init(&data, pd, cs->n_steps);
    pi->pd = pd;
    pi->cs = cs;
    pi->n_steps = cs->n_steps;
    pi->n_targ_haps = fpd_n_targ_haps(fpd);
    pi->n_candidates = data.n_candidates;
    pi->n_overlap_steps = data.n_overlap_steps;
    pi->steps_per_batch = data.steps_per_batch;
    int n_batches = data.n_batches;
    pi->ibs_haps = util_malloc((size_t)pi->n_steps * sizeof *pi->ibs_haps);
    /* Each batch restarts the PBWT and writes only its own steps. */
    batch_job job = {&data, pi, use_bwd};
    parallel_for(parallel_threads(pd->par->nthreads, n_batches), n_batches, &job, 0, batch_task);
    if (trace_on()) trace(pi, use_bwd);
}

void pbwt_phase_ibs_free(pbwt_phase_ibs *pi) {
    for (int j = 0; j < pi->n_steps; ++j) free(pi->ibs_haps[j]);
    free(pi->ibs_haps);
}
