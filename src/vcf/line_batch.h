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
#ifndef VCF_LINE_BATCH_H
#define VCF_LINE_BATCH_H

#include <stdbool.h>

#include <htslib/kstring.h>

#include "blbutil/line_reader.h"
#include "vcf/vcf_header.h"

/* VcfIt.DEFAULT_BUFFER_SIZE: lines parsed together on the worker threads. */
#define LINE_BATCH_SIZE 1024

/* Consecutive data lines of a VCF and their records. The functions below store
 * read and parse errors and never raise them: vcf_it.c and block_reader.c each
 * decide when the caller sees one, by different rules. */
typedef struct {
    kstring_t lines[LINE_BATCH_SIZE];
    void *recs[LINE_BATCH_SIZE];     /* NULL where the parse failed; the reader releases them */
    char *errors[LINE_BATCH_SIZE];   /* each line's parse error, or NULL */
    char *read_error;                /* from reading the line after lines[n - 1], or NULL */
    int n;
} line_batch;

typedef bool (*next_line_fn)(line_reader *reader, kstring_t *line);
typedef void *(*parse_line_fn)(const kstring_t *line, const vcf_header *header);

/* Refills b, up to LINE_BATCH_SIZE lines or a failed read. *line is the next
 * unread line while *have_line is true, and next_line reads the one after it. */
void line_batch_read(line_batch *b, line_reader *reader, next_line_fn next_line, kstring_t *line, bool *have_line);
/* Sanitises each line and parses it to a new record, on up to n_threads threads. */
void line_batch_parse(line_batch *b, int n_threads, parse_line_fn parse, const vcf_header *header);
/* Frees everything but the records. */
void line_batch_free(line_batch *b);

#endif
