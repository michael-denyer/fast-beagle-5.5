/*
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#ifndef BLBUTIL_KSTRING_UTIL_H
#define BLBUTIL_KSTRING_UTIL_H

#include <stddef.h>
#include <stdio.h>

#include <htslib/kstring.h>

#include "blbutil/utilities.h"

/* fast-beagle only: htslib's string appends, ending the run through util_oom
 * when an allocation fails. htslib's own append nothing then and return EOF,
 * so an unchecked call leaves text out of a run that exits 0. */

static inline void util_kputsn(const char *p, size_t n, kstring_t *s) {
    if (kputsn(p, n, s) == EOF) util_oom();
}

static inline void util_kputs(const char *p, kstring_t *s) {
    if (kputs(p, s) == EOF) util_oom();
}

static inline void util_kputc(int c, kstring_t *s) {
    if (kputc(c, s) == EOF) util_oom();
}

/* Leaves the string without a terminating NUL, for binary data. */
static inline void util_kputc_(int c, kstring_t *s) {
    if (kputc_(c, s) == EOF) util_oom();
}

static inline void util_kputw(int v, kstring_t *s) {
    if (kputw(v, s) == EOF) util_oom();
}

/* A macro, so that the compiler checks the arguments against the format. */
#define util_ksprintf(s, ...) \
    do { \
        if (ksprintf(s, __VA_ARGS__) < 0) util_oom(); \
    } while (0)

#endif
