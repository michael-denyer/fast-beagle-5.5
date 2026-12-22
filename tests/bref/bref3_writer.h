/* Writes the big-endian fields of a bref3 file, for the tests in this folder. */
#ifndef TESTS_BREF_BREF3_WRITER_H
#define TESTS_BREF_BREF3_WRITER_H

#include <assert.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

static inline void write_be32(FILE *f, int32_t v) {
    uint32_t u = (uint32_t)v;
    uint8_t b[4] = {(uint8_t)(u >> 24), (uint8_t)(u >> 16), (uint8_t)(u >> 8), (uint8_t)u};
    assert(fwrite(b, 1, 4, f) == 4);
}

static inline void write_be16(FILE *f, uint16_t v) {
    uint8_t b[2] = {(uint8_t)(v >> 8), (uint8_t)v};
    assert(fwrite(b, 1, 2, f) == 2);
}

static inline void write_utf(FILE *f, const char *s) {
    size_t n = strlen(s);
    write_be16(f, (uint16_t)n);
    if (n > 0) assert(fwrite(s, 1, n, f) == n);
}

#endif
