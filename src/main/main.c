/*
 * Copyright (C) 2014-2021 Brian L. Browning
 * Ported to C from Beagle 5.5 (27Feb25) main/Main.java; modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#define _XOPEN_SOURCE 700
#include <signal.h>
#include <stdbool.h>
#include <stdint.h>
#include <stdlib.h>

#include "blbutil/trace.h"
#include "blbutil/utilities.h"
#include "imp/imp_data.h"
#include "imp/imp_ls.h"
#include "imp/imputed_writer.h"
#include "jcompat/jrandom.h"
#include "main/par.h"
#include "main/run_outputs.h"
#include "main/run_stats.h"
#include "main/window_writer.h"
#include "phase/fixed_phase_data.h"
#include "phase/pbwt_phaser.h"
#include "phase/phase_data.h"
#include "phase/phase_ls.h"
#include "phase/stage2.h"
#include "vcf/sliding_window.h"

/* BasicGT.isPhased: every target genotype in the window is phased, so
 * Beagle writes the input phase without running the phasing iterations. */
static bool targ_is_phased(const window *w) {
    for (int j = 0; j < w->n_targ; ++j) {
        if (!w->targ[j]->is_phased) return false;
    }
    return true;
}

/* Main's fields: the state that every window's phasing and output share. */
typedef struct {
    const par *p;
    sliding_window *sw;
    window_writer *ww;
    run_stats rs;
} beagle_run;

/* Main.phaseStage1Variants: burn-in and phasing iterations, leaving burn-in
 * early once at most 1% of unphased heterozygotes switch phase. */
static void phase_stage1_variants(beagle_run *run, phase_data *pd, est_phase *est) {
    const par *p = run->p;
    int n_its = p->burnin + p->iterations;
    double max_burnin_swap_rate = 0.01;
    while (pd->it < n_its) {
        swap_rate rate = {0, 0};
        int64_t t0 = run_stats_nanos();
        phase_ls_run_stage1(pd, est, &rate);
        run_stats_stage1(&run->rs, pd, run_stats_nanos() - t0);
        phase_data_increment_it(pd);
        double swap = (double)rate.n_swaps / rate.n_unph_hets;
        if (trace_on()) phase_data_trace_iteration(pd, est, swap);
        if (pd->it < p->burnin && swap <= max_burnin_swap_rate) phase_data_advance_to_first_phasing_it(pd);
    }
}

static int stage1_allele(const void *ctx, int m, int hap) {
    const est_phase *est = ctx;
    const sample_phase *sp = &est->samples[hap >> 1];
    return (hap & 1) == 0 ? sample_phase_allele1(sp, m) : sample_phase_allele2(sp, m);
}

/* The next window's phased overlap (Main.phasedOverlap): each target
 * haplotype's alleles at target markers [targOverlapStart, nextTargSplice). */
typedef struct {
    int n_markers;
    int n_haps;
    int **alleles;   /* [hap][marker] */
} phased_overlap;

static void phased_overlap_free(phased_overlap *po) {
    for (int h = 0; h < po->n_haps; ++h) free(po->alleles[h]);
    free(po->alleles);
    *po = (phased_overlap){0, 0, NULL};
}

static void set_phased_overlap(phased_overlap *po, const window *w, phased_view phased) {
    int start = w->indices.targ_overlap_start;
    int end = w->indices.targ_next_splice;
    po->n_markers = end - start;
    po->n_haps = w->targ[0]->n_haps;
    po->alleles = util_malloc((size_t)po->n_haps * sizeof *po->alleles);
    for (int h = 0; h < po->n_haps; ++h) {
        po->alleles[h] = util_malloc((size_t)po->n_markers * sizeof **po->alleles);
        for (int m = start; m < end; ++m) po->alleles[h][m - start] = phased_allele(phased, m, h);
    }
}

/* The caller owns the results until writing and overlap copying finish.
 * A supplied window still draws a seed in main and traces Java's initial
 * estimate, but ordinary output needs only the spliced input. */
static phased_view phase_target(beagle_run *run, const fixed_phase_data *fpd, int64_t seed,
        phase_data *pd, est_phase **est, stage2_haps *s2) {
    bool supplied = targ_is_phased(fpd->win);
    if (!supplied || trace_on()) {
        *est = pbwt_phaser_init_phase(fpd, run->p->nthreads, seed);
        phase_data_init(pd, fpd, run->p, seed);
        if (trace_on()) phase_data_trace_init(pd, *est);
    }
    if (supplied) return (phased_view){fpd_spliced_allele, fpd};
    phase_stage1_variants(run, pd, *est);
    if (fpd->n_stage1 == fpd->n_markers) return (phased_view){stage1_allele, *est};
    int64_t t0 = run_stats_nanos();
    phase_ls_run_stage2(s2, pd, *est);
    run_stats_stage2(&run->rs, run_stats_nanos() - t0);
    return (phased_view){stage2_haps_allele, s2};
}

/* Main.phaseAndImpute for one window: phases the target genotypes, then
 * writes target markers [prevTargSplice, nextTargSplice), or when the window
 * has markers to impute, the imputed reference markers [prevSplice,
 * nextSplice). Returns the phased overlap in next. */
static void phase_window(beagle_run *run, const fixed_phase_data *fpd, int64_t seed, phased_overlap *next) {
    const par *p = run->p;
    const window *w = fpd->win;
    phase_data pd = {0};
    est_phase *est = NULL;
    stage2_haps s2 = {0};
    phased_view phased = phase_target(run, fpd, seed, &pd, &est, &s2);
    if (w->indices.n_markers != w->indices.n_targ_markers) {
        int64_t t0 = run_stats_nanos();
        imp_data id;
        imp_data_init(&id, p, w, sliding_window_targ_samples(run->sw), phased, sliding_window_gen_map(run->sw));
        state_probs *sp = imp_ls_state_probs(&id, p);
        imputed_writer_print(run->ww, &id, sp, p, w->indices.prev_splice, w->indices.next_splice);
        state_probs_free(sp);
        imp_data_free(&id);
        run_stats_imputation(&run->rs, run_stats_nanos() - t0);
    } else {
        window_writer_print_phased(run->ww, w, w->indices.targ_prev_splice, w->indices.targ_next_splice, phased);
    }
    set_phased_overlap(next, w, phased);
    stage2_haps_free(&s2);
    phase_data_free(&pd);
    est_phase_free(est);
}

int main(int argc, char **argv) {
    /* As in a JVM: a write to a closed pipe or past the file size limit fails
     * instead of killing the run. Every output file checks its writes. */
    signal(SIGPIPE, SIG_IGN);
    signal(SIGXFSZ, SIG_IGN);
    par p;
    par_parse(&p, argc - 1, argv + 1);
    run_outputs *outputs = run_outputs_new(&p);
    /* Beagle checks the prefix before the window/overlap relation. */
    if (p.window < 1.1 * p.overlap)
        util_exit("ERROR: The \"window\" parameter must be at least 1.1 times the \"overlap\" parameter");
    if (p.trace != NULL) trace_init(p.trace, run_outputs_open_trace, outputs);
    beagle_run run = {.p = &p};
    run_stats_open(&run.rs, &p, outputs, argv[0]);
    run_outputs_stage(outputs, &p);
    run.sw = sliding_window_open(&p);
    run.ww = window_writer_open(&p, outputs, sliding_window_targ_samples(run.sw));
    jrandom rand;
    jrandom_init(&rand, p.seed);
    phased_overlap overlap = {0, 0, NULL};
    window *w = sliding_window_next(run.sw);
    if (w != NULL) {
        run_stats_sample_summary(&run.rs, sliding_window_n_ref_samples(run.sw), sliding_window_targ_samples(run.sw)->n);
    }
    for (; w != NULL; w = sliding_window_next(run.sw)) {
        window_writer_begin_window(run.ww, w);
        fixed_phase_data fpd;
        fixed_phase_data_init(&fpd, &p, sliding_window_gen_map(run.sw), w, overlap.n_markers,
                (const int *const *)overlap.alleles);
        if (trace_on()) fixed_phase_data_trace(&fpd);
        run_stats_window_update(&run.rs, w, &fpd);
        phased_overlap next;
        phase_window(&run, &fpd, jrandom_next_long(&rand), &next);
        phased_overlap_free(&overlap);
        overlap = next;
        fixed_phase_data_free(&fpd);
        window_free(w);
    }
    phased_overlap_free(&overlap);
    char *no_index = window_writer_close(run.ww);   /* before the samples it holds are freed */
    if (no_index != NULL) run_outputs_skip_index(outputs);
    run_outputs_publish(outputs);
    if (no_index != NULL)
        run_stats_warn(&run.rs, "no tabix index for %s: %s", run_outputs_path(outputs, RUN_OUTPUT_VCF), no_index);
    free(no_index);
    char *old_index = run_outputs_leftover_csi(outputs);
    if (old_index != NULL)
        run_stats_warn(&run.rs, "delete the old index %s, which tabix reads before a .tbi index", old_index);
    free(old_index);
    run_stats_close(&run.rs, sliding_window_cum_targ_markers(run.sw), sliding_window_cum_markers(run.sw));
    sliding_window_close(run.sw);
    trace_close();
    run_outputs_free(outputs);
    return 0;
}
