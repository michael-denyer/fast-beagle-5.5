/*
 * Copyright (C) 2014-2021 Brian L. Browning
 * Ported to C from Beagle 5.5 (27Feb25) blbutil/Utilities.java; modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#include "blbutil/utilities.h"

#include <limits.h>
#include <setjmp.h>
#include <stdarg.h>
#include <stdatomic.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

static FILE *exit_log;
static atomic_bool exiting;

/* Thread-local util_try frames, and the message util_exit passes back. */
#define UTIL_TRY_MAX_DEPTH 8

typedef struct try_frame {
    jmp_buf env;
    void (*fn)(void *);
    void *arg;
} try_frame;

static _Thread_local try_frame try_stack[UTIL_TRY_MAX_DEPTH];
static _Thread_local size_t try_depth;
static _Thread_local char *caught;

void util_exit_log(FILE *log) {
    exit_log = log;
}

char *util_try(void (*fn)(void *), void *arg) {
    if (try_depth >= UTIL_TRY_MAX_DEPTH) {
        try_depth = 0;
        util_exit("ERROR: util_try nesting depth exceeded");
    }
    try_frame *f = &try_stack[try_depth++];
    f->fn = fn;
    f->arg = arg;
    if (setjmp(f->env) != 0) return caught;
    f->fn(f->arg);
    --try_depth;
    return NULL;
}

void util_exit(const char *fmt, ...) {
    if (try_depth > 0) {
        va_list ap;
        va_start(ap, fmt);
        va_list ap2;
        va_copy(ap2, ap);
        int n = vsnprintf(NULL, 0, fmt, ap);
        caught = n < 0 ? NULL : malloc((size_t)n + 1);
        if (caught != NULL) vsnprintf(caught, (size_t)n + 1, fmt, ap2);
        va_end(ap2);
        va_end(ap);
        if (caught != NULL) {
            try_frame *f = &try_stack[--try_depth];
            longjmp(f->env, 1);
        }
    }
    if (atomic_exchange(&exiting, true)) {
        for (;;) pause();
    }
    fflush(stdout);   /* progress lines first, as Java's autoflushed System.out */
    va_list ap;
    va_start(ap, fmt);
    va_list ap2;
    va_copy(ap2, ap);
    vfprintf(stderr, fmt, ap);
    fputc('\n', stderr);
    if (exit_log != NULL) {
        vfprintf(exit_log, fmt, ap2);
        fputc('\n', exit_log);
    }
    va_end(ap2);
    va_end(ap);
    exit(1);
}

bool util_exiting(void) {
    return atomic_load(&exiting);
}

void util_exit_silence(void) {
    atomic_store(&exiting, true);
}

void util_oom(void) {
    try_depth = 0;
    util_exit("ERROR: out of memory");
}

void *util_malloc(size_t size) {
    void *p = malloc(size == 0 ? 1 : size);
    if (p == NULL) util_oom();
    return p;
}

void *util_realloc(void *p, size_t size) {
    p = realloc(p, size == 0 ? 1 : size);
    if (p == NULL) util_oom();
    return p;
}

void *util_grow(void *v, int n, int *cap, int first, size_t size) {
    if (n < *cap) return v;
    if (*cap > INT_MAX / 2) util_oom();
    *cap = *cap == 0 ? first : 2 * *cap;
    return util_realloc(v, (size_t)*cap * size);
}

char *util_strndup(const char *s, size_t n) {
    char *d = util_malloc(n + 1);
    memcpy(d, s, n);
    d[n] = '\0';
    return d;
}

int util_compare_ints(const void *a, const void *b) {
    int x = *(const int *)a, y = *(const int *)b;
    return (x > y) - (x < y);
}

void util_shuffle(int *a, int n, int n_elements, jrandom *r) {
    for (int j = 0; j < n_elements; ++j) {
        int x = jrandom_next_int_bound(r, n - j);
        int tmp = a[j];
        a[j] = a[j + x];
        a[j + x] = tmp;
    }
}
