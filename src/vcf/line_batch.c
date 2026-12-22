/*
 * Copyright (C) 2014-2021 Brian L. Browning
 * Ported to C from Beagle 5.5 (27Feb25) vcf/VcfIt.java and
 * blbutil/BlockLineReader.java; modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#include "vcf/line_batch.h"

#include <stdlib.h>

#include "blbutil/parallel.h"
#include "blbutil/utilities.h"
#include "jcompat/jutf8.h"

typedef struct {
    line_batch *b;
    line_reader *reader;
    next_line_fn next_line;
    kstring_t *line;
    bool *have_line;
} read_job;

/* Counts each line before reading the next, so a failed read keeps it. */
static void read_lines(void *arg) {
    const read_job *job = arg;
    line_batch *b = job->b;
    while (b->n < LINE_BATCH_SIZE && *job->have_line) {
        kstring_t t = b->lines[b->n];
        b->lines[b->n++] = *job->line;
        *job->line = t;
        job->line->l = 0;
        *job->have_line = job->next_line(job->reader, job->line);
    }
}

void line_batch_read(line_batch *b, line_reader *reader, next_line_fn next_line, kstring_t *line, bool *have_line) {
    b->n = 0;
    b->read_error = util_try(read_lines, &(read_job){b, reader, next_line, line, have_line});
}

typedef struct {
    line_batch *b;
    parse_line_fn parse;
    const vcf_header *header;
    int j;
} parse_job;

static void parse_line(void *arg) {
    const parse_job *job = arg;
    kstring_t *line = &job->b->lines[job->j];
    jutf8_sanitize(line);
    job->b->recs[job->j] = job->parse(line, job->header);
}

static void parse_task(void *worker, int j) {
    parse_job job = *(const parse_job *)worker;
    job.j = j;
    job.b->recs[j] = NULL;
    job.b->errors[j] = util_try(parse_line, &job);
}

void line_batch_parse(line_batch *b, int n_threads, parse_line_fn parse, const vcf_header *header) {
    parallel_for(parallel_threads(n_threads, b->n), b->n, &(parse_job){b, parse, header, 0}, 0, parse_task);
}

void line_batch_free(line_batch *b) {
    for (int j = 0; j < LINE_BATCH_SIZE; ++j) {
        free(b->lines[j].s);
        free(b->errors[j]);
    }
    free(b->read_error);
}
