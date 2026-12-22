/*
 * Copyright (C) 2014-2021 Brian L. Browning
 * Ported to C from Beagle 5.5 (27Feb25) phase/PhaseData.java and
 * vcf/MarkerMap.java pRecomb; modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#ifndef PHASE_PHASE_DATA_H
#define PHASE_PHASE_DATA_H

#include <stdint.h>

#include "jcompat/jrandom.h"
#include "main/par.h"
#include "phase/fixed_phase_data.h"
#include "phase/sample_phase.h"

/* The model parameters of a window, which the iterations update. Java's
 * PhaseData also holds the EstPhase; here the caller owns both. */
typedef struct {
    const fixed_phase_data *fpd;
    const par *par;
    int n_samples;
    int64_t seed;
    int it;
    float lr_threshold;
    float recomb_intensity;
    float *p_recomb;       /* per stage-1 marker */
    float p_mismatch;
} phase_data;

/* new PhaseData(fpd, seed), without its EstPhase. */
void phase_data_init(phase_data *pd, const fixed_phase_data *fpd, const par *p, int64_t seed);
void phase_data_free(phase_data *pd);
/* Trace seam T3b1: the initial parameters and phase. */
void phase_data_trace_init(const phase_data *pd, const est_phase *est);
/* Trace seam T3b: the iteration just finished, its swap rate (raw bits), the
 * next LR threshold, and each sample's haplotypes and clusters. */
void phase_data_trace_iteration(const phase_data *pd, const est_phase *est, double swap_rate);
/* PhaseData.incrementIt and advanceToFirstPhasingIt, with the LR threshold
 * for the new iteration. */
void phase_data_increment_it(phase_data *pd);
void phase_data_advance_to_first_phasing_it(phase_data *pd);
/* PhaseData.updatePMismatch: p_mismatch must be in [0, 1]. */
void phase_data_update_p_mismatch(phase_data *pd, float p_mismatch);
/* PhaseData.updateRecombIntensity: recomputes pRecomb. */
void phase_data_update_recomb_intensity(phase_data *pd, float recomb_intensity);
/* PhaseData.ne(): the effective population size the recombination intensity
 * implies. */
int64_t phase_data_ne(const phase_data *pd);

/* PhaseData.seed(): the window seed plus the iteration */
static inline int64_t phase_data_seed(const phase_data *pd) {
    return jrandom_seed_plus(pd->seed, pd->it);
}

#endif
