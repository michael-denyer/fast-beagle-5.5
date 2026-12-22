/* Compare the actual intervals before pbwt_select_hap can hide a difference.
 * Include the implementation to exercise the private jump search directly. */
#include "phase/pbwt_phase_ibs.c"

enum { N = 128, STEP = 2 };

static void check(int *d, int n, bool bwd) {
    edge_jumps jumps[N];
    d[0] = d[n] = bwd ? STEP - 2 : STEP + 2;
    build_jumps(d, n, bwd, jumps);
    for (int i = 0; i < n; ++i) {
        for (int limit = 1; limit <= n; ++limit) {
            hap_interval want = pbwt_scan_interval(d, i, STEP, limit, bwd);
            hap_interval got = jump_interval(d, i, STEP, limit, bwd, jumps);
            if (got.u != want.u || got.v != want.v) {
                fprintf(stderr, "FAIL bwd=%d n=%d i=%d limit=%d: [%d,%d), want [%d,%d)\n",
                        bwd, n, i, limit, got.u, got.v, want.u, want.v);
                exit(1);
            }
        }
    }
}

int main(void) {
    int d[N + 1];
    for (int bwd = 0; bwd <= 1; ++bwd) {
        /* Every combination of a mismatch, a match at the step and two
         * longer matches. Includes ties on both sides and isolated haps. */
        for (int n = 1; n <= 8; ++n) {
            for (int pattern = 0; pattern < (1 << (2 * (n - 1))); ++pattern) {
                int bits = pattern;
                for (int j = 1; j < n; ++j) {
                    int length = (bits & 3) - 1;
                    d[j] = bwd ? STEP + length : STEP - length;
                    bits >>= 2;
                }
                check(d, n, bwd);
            }
        }
        /* A cap can split a run of equal matches well before a sentinel. */
        for (int j = 1; j < N; ++j) d[j] = STEP;
        check(d, N, bwd);

        /* Starting at haplotype 32 with a cap of 45, take a full jump to
         * edge 59, then stop at edge 77 before the next worse edge at 91. */
        int direction = bwd ? 1 : -1;
        for (int j = 33; j < 59; ++j) d[j] = STEP + 2 * direction;
        for (int j = 59; j < 91; ++j) d[j] = STEP + direction;
        check(d, N, bwd);
    }
    puts("PASS PBWT neighbour intervals");
    return 0;
}
