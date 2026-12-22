/*
 * Copyright (C) 2014-2021 Brian L. Browning
 * Ported to C from Beagle 5.5 (27Feb25) phase/PhaseLS.java; modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#include "phase/phase_ls.h"

#include <inttypes.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/kstring.h>

#include "blbutil/parallel.h"
#include "blbutil/trace.h"
#include "blbutil/utilities.h"
#include "jcompat/jnum.h"
#include "jcompat/jrandom.h"
#include "phase/coded_steps.h"
#include "phase/hmm_param_data.h"
#include "phase/param_estimates.h"
#include "phase/pbwt_phase_ibs.h"

/* PhaseLS.samplesToAnalyze: all target samples, or a random 500. */
static int *samples_to_analyze(const phase_data *pd, jrandom *r, int *n_out) {
    int max_samples = 500;
    int *ia = util_malloc((size_t)pd->n_samples * sizeof *ia);
    for (int s = 0; s < pd->n_samples; ++s) ia[s] = s;
    *n_out = pd->n_samples;
    if (pd->n_samples > max_samples) {
        util_shuffle(ia, pd->n_samples, max_samples, r);
        *n_out = max_samples;
    }
    return ia;
}

static uint64_t double_bits(double d) {
    uint64_t bits;
    memcpy(&bits, &d, sizeof bits);
    return bits;
}

static void trace_estimates(const phase_data *pd, const param_estimates *pe, float p_mismatch, float recomb_intensity) {
    kstring_t s = {0, 0, NULL};
    kputs("mismatch\t", &s);
    for (int j = 0; j < pe->n_mismatch; ++j) {
        if (j > 0) kputc(',', &s);
        ksprintf(&s, "%d:%" PRIx64, pe->mismatch[j].marker_cnt, double_bits(pe->mismatch[j].p_mismatch_sum));
    }
    trace_line("T3c", "%s", s.s);
    s.l = 0;
    kputs("switch\t", &s);
    for (int j = 0; j < pe->n_recomb; ++j) {
        if (j > 0) kputc(',', &s);
        ksprintf(&s, "%" PRIx64 ":%" PRIx64, double_bits(pe->recomb[j].gen_distance), double_bits(pe->recomb[j].switch_prob));
    }
    trace_line("T3c", "%s", s.s);
    free(s.s);
    trace_line("T3c", "params\t%d\t%" PRIx32 "\t%" PRIx32 "\t%" PRIx32 "\t%" PRIx32, pd->it, jnum_float_bits(p_mismatch),
            jnum_float_bits(recomb_intensity), jnum_float_bits(pd->p_mismatch), jnum_float_bits(pd->recomb_intensity));
}

typedef struct {
    hmm_param_data hpd;
    param_estimates pe;
    const int *samples;
} param_worker;

static void param_task(void *worker, int j) {
    param_worker *pw = worker;
    hmm_param_data_update(&pw->hpd, pw->samples[j]);
    hmm_param_data_add_estimation_data(&pw->hpd, &pw->pe);
}

static void add_all(param_estimates *pe, const param_estimates *from) {
    for (int j = 0; j < from->n_mismatch; ++j) {
        param_estimates_add_mismatch_data(pe, from->mismatch[j].marker_cnt, from->mismatch[j].p_mismatch_sum);
    }
    for (int j = 0; j < from->n_recomb; ++j) {
        param_estimates_add_switch_data(pe, from->recomb[j].gen_distance, from->recomb[j].switch_prob);
    }
}

/* PhaseLS.getParamEst. Each sample's sums are independent of the others and
 * the estimates sort them before adding, so the threads can take samples in
 * any order. Java's stopping rule on the switch probability sum never stops
 * early: the sum is reset after every sample. */
static void get_param_est(param_estimates *pe, const pbwt_phase_ibs *ibs, jrandom *r) {
    const phase_data *pd = ibs->pd;
    int n_samples;
    int *samples = samples_to_analyze(pd, r, &n_samples);
    int n_threads = parallel_threads(pd->par->nthreads, n_samples);
    param_worker *workers = util_malloc((size_t)n_threads * sizeof *workers);
    for (int t = 0; t < n_threads; ++t) {
        hmm_param_data_init(&workers[t].hpd, ibs);
        param_estimates_init(&workers[t].pe);
        workers[t].samples = samples;
    }
    parallel_for(n_threads, n_samples, workers, sizeof *workers, param_task);
    for (int t = 0; t < n_threads; ++t) {
        add_all(pe, &workers[t].pe);
        param_estimates_free(&workers[t].pe);
        hmm_param_data_free(&workers[t].hpd);
    }
    free(workers);
    free(samples);
}

/* pd is the model that ibs reads. */
static void update_parameters(phase_data *pd, const pbwt_phase_ibs *ibs, jrandom *r) {
    param_estimates pe;
    param_estimates_init(&pe);
    get_param_est(&pe, ibs, r);
    float prev_p_mismatch = pd->p_mismatch;
    float p_mismatch = param_estimates_p_mismatch(&pe);
    float recomb_intensity = param_estimates_recomb_intensity(&pe);
    if (isfinite(p_mismatch) && p_mismatch > prev_p_mismatch) phase_data_update_p_mismatch(pd, p_mismatch);
    if (isfinite(recomb_intensity) && recomb_intensity > 0.0f) phase_data_update_recomb_intensity(pd, recomb_intensity);
    if (trace_on()) trace_estimates(pd, &pe, p_mismatch, recomb_intensity);
    param_estimates_free(&pe);
}

static void initialize_parameters(phase_data *pd, const pbwt_phase_ibs *ibs, jrandom *r) {
    float prev_rec_int = pd->recomb_intensity;
    int max_initial_its = 15;
    for (int j = 0; j < max_initial_its; ++j) {
        update_parameters(pd, ibs, r);
        float rec_int = pd->recomb_intensity;
        if (fabsf(rec_int - prev_rec_int) <= 0.1 * prev_rec_int) break;
        prev_rec_int = rec_int;
    }
}

typedef struct {
    phase_baum2 baum[2];
    swap_rate rate;
} baum_worker;

static void baum_task(void *worker, int pair) {
    baum_worker *bw = worker;
    int sample0 = pair << 1;
    int sample1 = sample0 + 1 < bw->baum[0].pd->n_samples ? sample0 + 1 : -1;
    phase_baum2_phase_pair(&bw->baum[0], sample0, &bw->baum[1], sample1, &bw->rate);
}

void phase_ls_run_stage1(phase_data *pd, est_phase *est, swap_rate *rate) {
    phase_snapshot snapshot;
    phase_snapshot_init(&snapshot, pd->fpd, est);
    coded_steps cs;
    coded_steps_init(&cs, &snapshot, pd);
    pbwt_phase_ibs ibs;
    pbwt_phase_ibs_init(&ibs, pd, &cs, (pd->it & 1) == 0);
    coded_steps_free(&cs);
    if (pd->par->em) {
        jrandom r;
        jrandom_init(&r, phase_data_seed(pd));
        if (pd->it == 0) initialize_parameters(pd, &ibs, &r);
        else if (pd->it < pd->par->burnin) update_parameters(pd, &ibs, &r);
    }
    /* Each sample is phased only against the haplotypes copied at the start
     * of the iteration, so the threads can take pairs of samples in any
     * order. */
    int n_pairs = (pd->n_samples + 1) / 2;
    int n_threads = parallel_threads(pd->par->nthreads, n_pairs);
    baum_worker *workers = util_malloc((size_t)n_threads * sizeof *workers);
    for (int t = 0; t < n_threads; ++t) {
        phase_baum2_init(&workers[t].baum[0], &ibs, est);
        phase_baum2_init(&workers[t].baum[1], &ibs, est);
        workers[t].rate = (swap_rate){0, 0};
    }
    parallel_for(n_threads, n_pairs, workers, sizeof *workers, baum_task);
    for (int t = 0; t < n_threads; ++t) {
        rate->n_swaps += workers[t].rate.n_swaps;
        rate->n_unph_hets += workers[t].rate.n_unph_hets;
        phase_baum2_free(&workers[t].baum[0]);
        phase_baum2_free(&workers[t].baum[1]);
    }
    free(workers);
    pbwt_phase_ibs_free(&ibs);
    phase_snapshot_free(&snapshot);
}
