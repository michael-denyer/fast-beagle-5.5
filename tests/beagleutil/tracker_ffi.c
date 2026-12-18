/* comp_hap_tracker behind a handle and int arguments, so that
 * tests/check_tracker_model.py can call it through ctypes without mirroring the
 * tracker's struct layout. Built by `make check-tracker-model`. */
#include <stdlib.h>

#include "beagleutil/comp_hap_queue.h"
#include "blbutil/utilities.h"

comp_hap_tracker *chq_new(int max_states, int n_haps) {
    comp_hap_tracker *t = util_malloc(sizeof *t);
    comp_hap_tracker_init(t, max_states, n_haps);
    return t;
}

void chq_free(comp_hap_tracker *t) {
    comp_hap_tracker_free(t);
    free(t);
}

/* Writes index, old_hap, start_step and end_step to out[0 .. 4). */
void chq_observe(comp_hap_tracker *t, int hap, int step, int min_steps, int *out) {
    comp_hap_change c = comp_hap_tracker_observe(t, hap, step, min_steps);
    out[0] = c.index;
    out[1] = c.old_hap;
    out[2] = c.start_step;
    out[3] = c.end_step;
}

void chq_clear(comp_hap_tracker *t) {
    comp_hap_tracker_clear(t);
}

int chq_size(const comp_hap_tracker *t) {
    return comp_hap_tracker_size(t);
}

int chq_hap(const comp_hap_tracker *t, int index) {
    return comp_hap_tracker_segment(t, index)->hap;
}
