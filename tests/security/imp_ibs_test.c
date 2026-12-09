/* Regression test for code_step seq_map overflow (imp_ibs.c): seq_cnt * n_alleles
 * exceeding INT_MAX must be rejected before allocation/indexing instead of
 * wrapping signed 32-bit int negative under -fwrapv. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "imp/imp_ibs.c"

typedef struct {
    const imp_data *id;
    int start, end;
    int *seq;
} code_step_ctx;

static void run_code_step(void *arg) {
    const code_step_ctx *c = arg;
    (void)code_step(c->id, c->start, c->end, c->seq);
}

static void test_valid_code_step(void) {
    int c0_ref[] = {1, 2, 0};
    int c0_targ[] = {1, 2};
    int c1_ref[] = {1, 1, 2};
    int c1_targ[] = {1, 2};
    hap_seq_map clusters[2] = {
        {.group = NULL, .ref_seq = c0_ref, .targ_seq = c0_targ, .n_seq = 3},
        {.group = NULL, .ref_seq = c1_ref, .targ_seq = c1_targ, .n_seq = 3},
    };
    imp_data id = {0};
    id.n_clusters = 2;
    id.n_ref_haps = 3;
    id.n_targ_haps = 2;
    id.n_haps = 5;
    id.hap_to_seq = clusters;
    int seq[5];
    int n_seq = code_step(&id, 0, 2, seq);
    /* Target haps (1,1) -> 1 and (2,2) -> 2; ref 0 matches target 0 -> 1;
     * ref 1 has (2,1) unmatched -> 0; ref 2 has (0,2) unmatched -> 0. */
    assert(n_seq == 3);
    assert(seq[3] == 1 && seq[4] == 2);
    assert(seq[0] == 1 && seq[1] == 0 && seq[2] == 0);
    printf("PASS code_step valid clusters\n");
}

static void test_overflow_rejected(void) {
    /* 46341 target haplotypes with distinct sequences in cluster 0 produce
     * seq_cnt = 46342 entering cluster 1. With cluster 1 n_seq = 46342,
     * seq_cnt * n_alleles = 2,147,580,964 > INT_MAX (2,147,483,647). */
    const int n_targ = 46341;
    int *c0_targ = util_malloc((size_t)n_targ * sizeof *c0_targ);
    int *c1_targ = util_malloc((size_t)n_targ * sizeof *c1_targ);
    int *seq = util_malloc((size_t)n_targ * sizeof *seq);
    for (int h = 0; h < n_targ; ++h) {
        c0_targ[h] = h + 1;
        c1_targ[h] = h + 1;
    }
    hap_seq_map clusters[2] = {
        {.group = NULL, .ref_seq = NULL, .targ_seq = c0_targ, .n_seq = n_targ + 1},
        {.group = NULL, .ref_seq = NULL, .targ_seq = c1_targ, .n_seq = n_targ + 1},
    };
    imp_data id = {0};
    id.n_clusters = 2;
    id.n_ref_haps = 0;
    id.n_targ_haps = n_targ;
    id.n_haps = n_targ;
    id.hap_to_seq = clusters;
    code_step_ctx ctx = {&id, 0, 2, seq};
    char *err = util_try(run_code_step, &ctx);
    assert(err != NULL && strstr(err, "sequence table size overflows int") != NULL);
    free(err);
    free(seq);
    free(c1_targ);
    free(c0_targ);
    printf("PASS code_step rejects seq_map INT_MAX overflow cleanly\n");
}

int main(void) {
    test_valid_code_step();
    test_overflow_rejected();
    return 0;
}
