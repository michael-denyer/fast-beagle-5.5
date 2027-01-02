/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef MAIN_RUN_OUTPUTS_H
#define MAIN_RUN_OUTPUTS_H

#include <stdio.h>

#include "main/par.h"

/* fast-beagle's output destinations. Paths are immutable and borrowed by
 * their format writers. */
typedef struct run_outputs run_outputs;
typedef enum {
    RUN_OUTPUT_VCF, RUN_OUTPUT_LOG, RUN_OUTPUT_BGEN, RUN_OUTPUT_INFO,
    RUN_OUTPUT_SAMPLE, RUN_OUTPUT_TBI,
    RUN_OUTPUT_CSI,   /* never written: an earlier index, removed with its VCF if possible */
    RUN_OUTPUT_COUNT
} run_output_file;

/* Check destinations against inputs and each other during parameter
 * validation, before opening any writer. */
run_outputs *run_outputs_new(const par *p);
/* Paths include an existing index scheduled for invalidation. */
const char *run_outputs_path(const run_outputs *out, run_output_file file);
/* Before starting workers and opening any BGEN file, stage replacements of
 * ordinary data files. From then on exit() on any thread, SIGHUP, SIGINT and
 * SIGTERM remove the staged files and a partial BGEN group.
 * Publish after closing every writer, before closing the log. */
void run_outputs_stage(run_outputs *out, const par *p);
void run_outputs_publish(run_outputs *out);
/* The VCF cannot have the index that tbi=true asked for: publish without it. */
void run_outputs_skip_index(run_outputs *out);
/* After publication: the path of a .csi index that could not be removed or
 * that appeared during the run, or of a .csi file that cannot be read, or
 * NULL. The caller frees it. */
char *run_outputs_leftover_csi(const run_outputs *out);
const char *run_outputs_work_path(const run_outputs *out, run_output_file file);
/* Open and check the actual destination before truncation. Direct VCF
 * writes invalidate the old index. A failed open calls util_exit. A BGEN
 * file written in place is removed unless run_outputs_complete_bgen runs
 * first, and cannot be opened after the removal. */
int run_outputs_open_vcf(const run_outputs *out);
FILE *run_outputs_open_stream(const run_outputs *out, run_output_file file);
/* After every BGEN file is written and closed. */
void run_outputs_complete_bgen(const run_outputs *out);
/* A trace_opener whose arg is the run_outputs. */
FILE *run_outputs_open_trace(const void *arg, const char *path, char **error);
void run_outputs_free(run_outputs *out);

#endif
