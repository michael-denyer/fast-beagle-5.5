/* Regression test for allele bounds in pbwt_updater.c and pbwt_div_updater.c. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "beagleutil/pbwt_div_updater.h"
#include "beagleutil/pbwt_updater.h"
#include "blbutil/utilities.h"

typedef struct {
    pbwt_updater *u;
    const int *alleles;
    int n_alleles;
    int *prefix;
} pbwt_ctx;

static void run_pbwt(void *arg) {
    const pbwt_ctx *c = arg;
    pbwt_updater_update(c->u, c->alleles, c->n_alleles, c->prefix);
}

typedef struct {
    pbwt_div_updater *u;
    const int *rec;
    int n_alleles;
    int *prefix;
    int *div;
    int bwd;
} pbwt_div_ctx;

static void run_pbwt_div(void *arg) {
    const pbwt_div_ctx *c = arg;
    if (c->bwd) pbwt_div_updater_bwd(c->u, c->rec, c->n_alleles, 0, c->prefix, c->div);
    else pbwt_div_updater_fwd(c->u, c->rec, c->n_alleles, 0, c->prefix, c->div);
}

static void test_pbwt_negative_allele(void) {
    pbwt_updater u;
    pbwt_updater_init(&u, 2);
    int alleles[2] = {0, -1};
    int prefix[2] = {0, 1};
    pbwt_ctx ctx = {&u, alleles, 2, prefix};
    char *err = util_try(run_pbwt, &ctx);
    assert(err != NULL && strstr(err, "IndexOutOfBoundsException: -1") != NULL);
    free(err);
    pbwt_updater_free(&u);

    pbwt_div_updater du;
    pbwt_div_updater_init(&du, 2);
    int div[2] = {0, 0};
    pbwt_div_ctx dctx = {&du, alleles, 2, prefix, div, 0};
    err = util_try(run_pbwt_div, &dctx);
    assert(err != NULL && strstr(err, "IndexOutOfBoundsException: -1") != NULL);
    free(err);
    dctx.bwd = 1;
    err = util_try(run_pbwt_div, &dctx);
    assert(err != NULL && strstr(err, "IndexOutOfBoundsException: -1") != NULL);
    free(err);
    pbwt_div_updater_free(&du);
    printf("PASS pbwt_updater and pbwt_div_updater reject negative alleles\n");
}

int main(void) {
    test_pbwt_negative_allele();
    return 0;
}
