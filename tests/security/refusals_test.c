/* Security refusal tests for malformed bref3 headers/allele records and
 * malformed BGZF blocks in vcf_index. Run with detect_leaks=0 under LSan
 * because util_exit intentionally leaves file handles allocated on fatal exit. */
#define _POSIX_C_SOURCE 200809L

#include <assert.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#include "blbutil/utilities.h"
#include "main/vcf_index.h"

/* Interpose allocator wrappers in this translation unit to verify bref3_it
 * never requests multi-GB upfront allocations on truncated/malformed inputs. */
static size_t alloc_calls;
static size_t alloc_max;
static size_t alloc_total;

static void reset_alloc_stats(void) {
    alloc_calls = 0;
    alloc_max = 0;
    alloc_total = 0;
}

static void record_alloc(size_t size) {
    ++alloc_calls;
    if (size > alloc_max) alloc_max = size;
    alloc_total += size;
}

static void *tracked_malloc(size_t size) {
    record_alloc(size);
    return util_malloc(size);
}

static void *tracked_realloc(void *p, size_t size) {
    record_alloc(size);
    return util_realloc(p, size);
}

static void *tracked_grow(void *v, int n, int *cap, int first, size_t size) {
    int old_cap = *cap;
    v = util_grow(v, n, cap, first, size);
    if (*cap != old_cap) record_alloc((size_t)*cap * size);
    return v;
}

static char *tracked_strndup(const char *s, size_t n) {
    record_alloc(n + 1);
    return util_strndup(s, n);
}

#define util_malloc tracked_malloc
#define util_realloc tracked_realloc
#define util_grow tracked_grow
#define util_strndup tracked_strndup
#include "bref/bref3_it.c"
#undef util_malloc
#undef util_realloc
#undef util_grow
#undef util_strndup

static void write_be32(FILE *f, int32_t v) {
    uint32_t u = (uint32_t)v;
    uint8_t b[4] = {(uint8_t)(u >> 24), (uint8_t)(u >> 16), (uint8_t)(u >> 8), (uint8_t)u};
    assert(fwrite(b, 1, 4, f) == 4);
}

static void write_be16(FILE *f, uint16_t v) {
    uint8_t b[2] = {(uint8_t)(v >> 8), (uint8_t)v};
    assert(fwrite(b, 1, 2, f) == 2);
}

static void write_utf(FILE *f, const char *s) {
    size_t n = strlen(s);
    write_be16(f, (uint16_t)n);
    if (n > 0) assert(fwrite(s, 1, n, f) == n);
}

static void open_bref3(void *arg) {
    sample_file_it it = bref3_it_open((const char *)arg, NULL, NULL);
    sample_file_it_close(it);
}

/* A 20-byte bref3 claiming n_ids = INT_MAX/2 must hit EOF without allocating
 * multi-GB upfront arrays. */
static void test_bref3_header_oom_amplification(void) {
    char path[] = "/tmp/fast-beagle-bref3-oom-XXXXXX";
    int fd = mkstemp(path);
    assert(fd >= 0);
    FILE *f = fdopen(fd, "wb");
    assert(f != NULL);
    write_be32(f, 2055763188);
    write_utf(f, "x");
    write_be32(f, INT_MAX / 2);
    for (int i = 0; i < 4; ++i) write_be16(f, 0);
    assert(fclose(f) == 0);

    reset_alloc_stats();
    char *err = util_try(open_bref3, path);
    assert(err != NULL && strstr(err, "java.io.EOFException") != NULL);
    /* Prove no multi-GB upfront allocation occurred (which could otherwise
     * still reach EOF on overcommitting allocators). */
    assert(alloc_calls > 0);
    assert(alloc_max <= 65536);
    assert(alloc_total <= 65536);
    free(err);
    unlink(path);
    printf("PASS bref3 header n_ids=INT_MAX/2 truncated fails with EOF (max alloc=%zu, total=%zu)\n",
            alloc_max, alloc_total);
}

static void write_allele_rec_bref3(const char *path, int32_t bad_len, int write_data) {
    FILE *f = fopen(path, "wb");
    assert(f != NULL);
    write_be32(f, 2055763188);
    write_utf(f, "x");
    write_be32(f, 2);           /* 2 samples -> n_file_haps = 4 */
    write_utf(f, "S1");
    write_utf(f, "S2");
    write_be32(f, 1);           /* n_recs = 1 */
    write_utf(f, "1");          /* chrom */
    write_be16(f, 1);           /* n_seq = 1 */
    for (int h = 0; h < 4; ++h) write_be16(f, 0);
    write_be32(f, 100);         /* pos */
    fputc(0, f);                /* 0 IDs */
    fputc(1, f);                /* biallelic SNV A/C */
    fputc(1, f);                /* ALLELE_CODED */
    write_be32(f, -1);          /* allele 0 major */
    write_be32(f, bad_len);     /* allele 1 list len */
    if (write_data) write_be32(f, 0);
    assert(fclose(f) == 0);
}

static void test_bref3_allele_record_bounds(void) {
    char path[] = "/tmp/fast-beagle-bref3-len-XXXXXX";
    int fd = mkstemp(path);
    assert(fd >= 0);
    close(fd);

    /* len = 5 (> n_file_haps = 4) rejected before allocating. */
    write_allele_rec_bref3(path, 5, 0);
    reset_alloc_stats();
    char *err = util_try(open_bref3, path);
    assert(err != NULL && strstr(err, "IllegalArgumentException: invalid array") != NULL);
    assert(alloc_calls > 0 && alloc_max <= 65536 && alloc_total <= 65536);
    free(err);

    /* len = INT_MAX rejected before allocating. */
    write_allele_rec_bref3(path, INT_MAX, 0);
    reset_alloc_stats();
    err = util_try(open_bref3, path);
    assert(err != NULL && strstr(err, "IllegalArgumentException: invalid array") != NULL);
    assert(alloc_calls > 0 && alloc_max <= 65536 && alloc_total <= 65536);
    free(err);

    /* len = 4 (<= n_file_haps) truncated after 1 entry hits EOF cleanly. */
    write_allele_rec_bref3(path, 4, 1);
    err = util_try(open_bref3, path);
    assert(err != NULL && strstr(err, "java.io.EOFException") != NULL);
    free(err);

    unlink(path);
    printf("PASS bref3 read_allele_record rejects len > n_file_haps and truncated lists\n");
}

typedef struct {
    const char *vcf_path;
    const char *tbi_path;
} index_ctx;

static void run_index_write(void *arg) {
    const index_ctx *c = arg;
    vcf_index *idx = vcf_index_new(c->vcf_path, c->tbi_path, 1);
    vcf_index_write(idx, 1);
}

static void test_vcf_index_tiny_bgzf_block(void) {
    char vcf[] = "/tmp/fast-beagle-bgzf-XXXXXX";
    char tbi[] = "/tmp/fast-beagle-tbi-XXXXXX";
    int fd1 = mkstemp(vcf);
    int fd2 = mkstemp(tbi);
    assert(fd1 >= 0 && fd2 >= 0);
    close(fd1);
    close(fd2);

    uint16_t bad_bsizes[] = {0, 3, 24, 25, 26}; /* size = 1, 4, 25, 26, 27 (< 28) */
    for (size_t i = 0; i < sizeof bad_bsizes / sizeof bad_bsizes[0]; ++i) {
        uint8_t blk[28] = {0};
        blk[0] = 31;
        blk[1] = 139;
        blk[12] = 'B';
        blk[13] = 'C';
        blk[16] = (uint8_t)(bad_bsizes[i] & 0xff);
        blk[17] = (uint8_t)(bad_bsizes[i] >> 8);
        FILE *f = fopen(vcf, "wb");
        assert(f != NULL);
        assert(fwrite(blk, 1, sizeof blk, f) == sizeof blk);
        assert(fclose(f) == 0);

        index_ctx ctx = {vcf, tbi};
        char *err = util_try(run_index_write, &ctx);
        assert(err != NULL && strstr(err, "invalid BGZF block size") != NULL);
        free(err);
    }

    unlink(vcf);
    unlink(tbi);
    printf("PASS vcf_index rejects malformed BGZF blocks with size < 28\n");
}

int main(void) {
    test_bref3_header_oom_amplification();
    test_bref3_allele_record_bounds();
    test_vcf_index_tiny_bgzf_block();
    return 0;
}
