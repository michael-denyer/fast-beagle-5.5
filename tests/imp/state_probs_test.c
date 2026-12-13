/* SPDX-License-Identifier: GPL-3.0-or-later */
/* Exercise the private filter, then read its public slices after the worker
 * has reused and released its scratch storage. */
#include "imp/imp_ls.c"

#include <math.h>
#include <stdio.h>
#include <string.h>

enum { HAPS = 3, CLUSTERS = 5, STATES = 3 };

int main(void) {
    /* One constant segment per state, in deliberately unsorted order. */
    int refs[STATES] = {7, 12, 3}, end = CLUSTERS;
    int_list haps[STATES], ends[STATES];
    for (int j = 0; j < STATES; ++j) {
        haps[j] = (int_list){&refs[j], 1, 1};
        ends[j] = (int_list){&end, 1, 1};
    }
    imp_data id = {.n_clusters = CLUSTERS};
    int head[CLUSTERS], index[STATES], current[STATES], kept[STATES];
    float *rows[CLUSTERS];
    imp_ls_baum b = {.id = &id, .kept = kept, .fwd_val = rows,
            .states = {.id = &id, .n_used = STATES, .ev_head = head, .list_index = index,
                    .comp_hap_hap = haps, .comp_hap_end = ends, .comp_hap_to_hap = current}};
    /* Exactly 0.005 is excluded. A neighbour above the threshold retains
     * both original float values, even a signed zero or a NaN. */
    float values[HAPS][CLUSTERS][STATES] = {
        {{0}},
        {{0}, {0.005f, -0.0f, 0}, {0.005f, 0.75f, 0.25f}, {0}, {0}},
        {{1, 0, NAN}, {0}, {0}, {0, NAN, 0}, {0, 1, 0}}
    };
    const unsigned masks[HAPS][CLUSTERS] = {{0}, {0, 6, 6, 0, 0}, {1, 0, 0, 2, 2}};
    state_probs *sp = state_probs_create(HAPS, CLUSTERS);
    for (int h = 0; h < HAPS; ++h) {
        for (int m = 0; m < CLUSTERS; ++m) rows[m] = values[h][m];
        keep_state_probs(&b, STATES, h, sp);
    }
    free(b.buf);
    for (int h = 0; h < HAPS; ++h) {
        for (int m = 0; m < CLUSTERS; ++m) {
            cluster_probs cp = state_probs_at(sp, h, m);
            int next = m + 1 < CLUSTERS ? m + 1 : m;
            int k = 0;
            for (int j = 0; j < STATES; ++j) {
                if (!(masks[h][m] & (1u << j))) continue;
                if (k >= cp.n || cp.s[k].ref_hap != refs[j] ||
                        memcmp(&cp.s[k].prob, &values[h][m][j], sizeof(float)) ||
                        memcmp(&cp.s[k].prob_p1, &values[h][next][j], sizeof(float))) {
                    fprintf(stderr, "FAIL retained state h=%d m=%d j=%d\n", h, m, j);
                    return 1;
                }
                ++k;
            }
            if (k != cp.n) {
                fprintf(stderr, "FAIL h=%d m=%d kept %d, want %d\n", h, m, cp.n, k);
                return 1;
            }
        }
    }
    state_probs_free(sp);
    puts("PASS empty and singleton slices, retained state order and probability bits");
    return 0;
}
