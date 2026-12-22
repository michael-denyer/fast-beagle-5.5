/*
 * bgen_quantise: each probability times max rounded down, then one more unit
 * to the largest remainders, lower alleles first on ties; the last allele's
 * value is left for the reader to infer.
 */
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "bgen/bgen_internal.h"
#include "blbutil/utilities.h"

static int failures;

static void check(const char *name, const float *p, int n, uint32_t max, const uint32_t *want) {
    uint32_t got[8];
    bgen_quantise(p, n, max, got);
    for (int a = 0; a + 1 < n; ++a) {
        if (got[a] != want[a]) {
            printf("FAIL %s: allele %d is %u, want %u\n", name, a, got[a], want[a]);
            ++failures;
            return;
        }
    }
    printf("pass %s\n", name);
}

typedef struct {
    const float *p;
    int n;
    uint32_t *out;
} quantise_nan_ctx;

static void call_quantise_nan(void *arg) {
    const quantise_nan_ctx *c = arg;
    bgen_quantise(c->p, c->n, 255, c->out);
}

static void check_many(const char *name, int n, uint32_t max) {
    float *p = util_malloc((size_t)n * sizeof *p);
    uint32_t *out = util_malloc((size_t)(n - 1) * sizeof *out);
    for (int a = 0; a < n; ++a) p[a] = 1.0f / (float)n;
    bgen_quantise(p, n, max, out);
    uint32_t sum = 0;
    for (int a = 0; a + 1 < n; ++a) sum += out[a];
    uint32_t expected_base = max / (uint32_t)n;
    uint32_t rem = max % (uint32_t)n;
    int ok = 1;
    for (int a = 0; a + 1 < n; ++a) {
        uint32_t want = expected_base + ((uint32_t)a < rem ? 1u : 0u);
        if (out[a] != want) {
            printf("FAIL %s: allele %d is %u, want %u\n", name, a, out[a], want);
            ++failures;
            ok = 0;
            break;
        }
    }
    if (ok && sum > max) {
        printf("FAIL %s: sum %u exceeds max %u\n", name, sum, max);
        ++failures;
        ok = 0;
    }
    if (ok) printf("pass %s\n", name);
    free(out);
    free(p);
}

int main(void) {
    check("certain first allele", (const float[]){1.0f, 0.0f}, 2, 255, (const uint32_t[]){255});
    check("certain last allele", (const float[]){0.0f, 1.0f}, 2, 255, (const uint32_t[]){0});
    /* 127.5 and 127.5: one unit left, the tie goes to allele 0 */
    check("even split", (const float[]){0.5f, 0.5f}, 2, 255, (const uint32_t[]){128});
    /* As floats, 25.50000038, 76.50000304 and 153.00000608: floors sum to 254
     * and the unit goes to allele 1, whose remainder is largest */
    check("three alleles", (const float[]){0.1f, 0.3f, 0.6f}, 3, 255, (const uint32_t[]){25, 77});
    /* 85.0000025 each: floors already sum to 255 */
    check("thirds", (const float[]){1.0f / 3, 1.0f / 3, 1.0f / 3}, 3, 255, (const uint32_t[]){85, 85});
    /* 1.02 and 253.98: floors sum to 254, the unit goes to allele 1 */
    check("larger remainder wins", (const float[]){0.004f, 0.996f}, 2, 255, (const uint32_t[]){1});
    /* 4 bits: 10.4999998 and 4.5000002, the unit goes to allele 1 */
    check("max 15", (const float[]){0.7f, 0.3f}, 2, 15, (const uint32_t[]){10});
    /* 16 bits: 45874.4992 and 19660.5008, the unit goes to allele 1 */
    check("max 65535", (const float[]){0.7f, 0.3f}, 2, 65535, (const uint32_t[]){45874});
    /* 1 bit: 0.6 and 0.4 floor to 0, the unit goes to the larger */
    check("max 1", (const float[]){0.6f, 0.4f}, 2, 1, (const uint32_t[]){1});
    check("max 1 minor allele", (const float[]){0.4f, 0.6f}, 2, 1, (const uint32_t[]){0});
    /* Exact stack-buffer boundary (256) and heap fallback (> 256). */
    check_many("stack boundary 256 alleles", 256, 255);
    check_many("heap fallback 300 alleles", 300, 65535);
    /* Non-finite probability on heap fallback path rejects cleanly without leaking. */
    int n_nan = 300;
    float *p_nan = util_malloc((size_t)n_nan * sizeof *p_nan);
    uint32_t *out_nan = util_malloc((size_t)(n_nan - 1) * sizeof *out_nan);
    for (int a = 0; a < n_nan; ++a) p_nan[a] = 0.0f;
    p_nan[n_nan - 1] = NAN;
    quantise_nan_ctx ctx = {p_nan, n_nan, out_nan};
    char *err = util_try(call_quantise_nan, &ctx);
    if (err == NULL || strstr(err, "non-finite allele probability") == NULL) {
        printf("FAIL heap fallback non-finite: got %s\n", err ? err : "(null)");
        ++failures;
    } else {
        printf("pass heap fallback non-finite\n");
    }
    free(err);
    free(out_nan);
    free(p_nan);
    return failures != 0;
}
