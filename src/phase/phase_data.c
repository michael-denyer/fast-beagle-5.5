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
#include "phase/phase_data.h"

#include <inttypes.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/kstring.h>

#include "blbutil/trace.h"
#include "blbutil/utilities.h"
#include "jcompat/jmath.h"
#include "jcompat/jnum.h"

/* PhaseData.lrThreshold: infinite during burn-in, then falling
 * geometrically from initial-lr to 1 at the last iteration. */
static float lr_threshold(const par *p, int it) {
    int n_its_m1 = p->iterations - 1;
    if (it < p->burnin) return INFINITY;
    if (it == n_its_m1 + p->burnin) return 1.0f;
    double last_val = 4.0;
    double exp = (double)(n_its_m1 - (it - p->burnin)) / n_its_m1;
    double base = p->initial_lr / last_val;
    return (float)(last_val * jmath_pow(base, exp));
}

/* MarkerMap.pRecomb(recombIntensity) */
static float *p_recomb(const marker_map *map, float recomb_intensity) {
    double c = -recomb_intensity;
    float *p = util_malloc((size_t)map->n * sizeof *p);
    for (int m = 0; m < map->n; ++m) p[m] = (float)-jmath_expm1(c * map->gen_dist[m]);
    return p;
}

/* Each target sample's haplotypes and clusters as type:size. */
static void trace_samples(const fixed_phase_data *fpd, const est_phase *est, const char *seam) {
    kstring_t s = {0, 0, NULL};
    for (int j = 0; j < est->n_samples; ++j) {
        const sample_phase *sp = &est->samples[j];
        s.l = 0;
        ksprintf(&s, "sample\t%d\t", sp->sample);
        for (int m = 0; m < fpd->n_stage1; ++m) {
            kputw(sample_phase_allele1(sp, m), &s);
            kputc(m + 1 < fpd->n_stage1 ? ',' : '\t', &s);
        }
        for (int m = 0; m < fpd->n_stage1; ++m) {
            kputw(sample_phase_allele2(sp, m), &s);
            kputc(m + 1 < fpd->n_stage1 ? ',' : '\t', &s);
        }
        for (int c = 0; c < sp->n_clusters; ++c) {
            if (c > 0) kputc(',', &s);
            ksprintf(&s, "%d:%d", sp->clust_type[c], sp->clust_size[c]);
        }
        trace_line(seam, "%s", s.s);
    }
    free(s.s);
}

void phase_data_trace_init(const phase_data *pd, const est_phase *est) {
    const fixed_phase_data *fpd = pd->fpd;
    trace_line("T3b1", "pd\t%" PRId64 "\t%" PRIx32 "\t%" PRIx32 "\t%" PRIx32, pd->seed,
            jnum_float_bits(pd->recomb_intensity), jnum_float_bits(pd->p_mismatch), jnum_float_bits(pd->lr_threshold));
    kstring_t s = {0, 0, NULL};
    kputs("pRecomb\t", &s);
    for (int m = 0; m < fpd->n_stage1; ++m) {
        if (m > 0) kputc(',', &s);
        ksprintf(&s, "%" PRIx32, jnum_float_bits(pd->p_recomb[m]));
    }
    trace_line("T3b1", "%s", s.s);
    free(s.s);
    trace_samples(fpd, est, "T3b1");
}

void phase_data_trace_iteration(const phase_data *pd, const est_phase *est, double swap_rate) {
    uint64_t bits;
    memcpy(&bits, &swap_rate, sizeof bits);
    trace_line("T3b", "it\t%d\t%" PRIx64 "\t%" PRIx32, pd->it, bits, jnum_float_bits(pd->lr_threshold));
    trace_samples(pd->fpd, est, "T3b");
}

void phase_data_init(phase_data *pd, const fixed_phase_data *fpd, const par *p, int64_t seed) {
    pd->fpd = fpd;
    pd->par = p;
    pd->n_samples = fpd_n_targ_haps(fpd) >> 1;
    pd->seed = seed;
    pd->it = 0;
    pd->lr_threshold = lr_threshold(p, pd->it);
    pd->recomb_intensity = 0.04f * p->ne / (float)fpd->n_haps;
    pd->p_recomb = p_recomb(&fpd->stage1_map, pd->recomb_intensity);
    pd->p_mismatch = par_li_stephens_p_mismatch(fpd->n_haps);
}

void phase_data_free(phase_data *pd) {
    free(pd->p_recomb);
}

void phase_data_update_p_mismatch(phase_data *pd, float p_mismatch) {
    if (p_mismatch < 0.0 || p_mismatch > 1.0 || !isfinite(p_mismatch)) {
        util_exit(PROGRAM ": mismatch probability %g outside [0, 1]", (double)p_mismatch);
    }
    pd->p_mismatch = p_mismatch;
}

void phase_data_update_recomb_intensity(phase_data *pd, float recomb_intensity) {
    free(pd->p_recomb);
    pd->recomb_intensity = recomb_intensity;
    pd->p_recomb = p_recomb(&pd->fpd->stage1_map, recomb_intensity);
}

int64_t phase_data_ne(const phase_data *pd) {
    return jnum_d2l(ceil(25 * pd->recomb_intensity * pd->fpd->n_haps));
}

void phase_data_increment_it(phase_data *pd) {
    ++pd->it;
    pd->lr_threshold = lr_threshold(pd->par, pd->it);
}

void phase_data_advance_to_first_phasing_it(phase_data *pd) {
    if (pd->it < pd->par->burnin) {
        pd->it = pd->par->burnin;
        pd->lr_threshold = lr_threshold(pd->par, pd->it);
    }
}
