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
#ifndef PHASE_CODED_STEPS_H
#define PHASE_CODED_STEPS_H

#include <stdint.h>

#include "phase/phase_data.h"

/* An iteration owns its copies of target haplotypes and borrows the
 * reference rows from fixed_phase_data. These outlive the PBWT search. */
typedef struct {
    int n_haps;
    const uint64_t **haps;
    uint64_t *targ_bits;
} phase_snapshot;

void phase_snapshot_init(phase_snapshot *snapshot, const fixed_phase_data *fpd, const est_phase *est);
void phase_snapshot_free(phase_snapshot *snapshot);

/* Search-only codes. Sequences are numbered in order of first appearance
 * by BitArray.hash, including Java's treatment of hash collisions. */
typedef struct {
    const phase_snapshot *snapshot;
    int n_steps;
    struct coded_step *rows;
} coded_steps;

typedef struct {
    int n_seq;
    const int *ids;
} step_view;

void coded_steps_init(coded_steps *cs, const phase_snapshot *snapshot, const phase_data *pd);
void coded_steps_free(coded_steps *cs);
/* Valid until the caller reuses its n_haps scratch entries or frees cs. */
step_view coded_steps_at(const coded_steps *cs, int step, int *scratch);

#endif
