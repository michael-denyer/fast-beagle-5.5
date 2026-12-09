/* Regression test for ds_vals / r2_vals index clamping in window_writer.c. */
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

#include "main/window_writer.c"

int main(void) {
    init_tables();
    /* In-range values keep exact formatting. */
    assert(strcmp(ds(0.0f), "0") == 0);
    assert(strcmp(ds(1.0f), "1") == 0);
    assert(strcmp(ds(2.0f), "2") == 0);
    assert(strcmp(r2_str(0.0f), "0.00") == 0);
    assert(strcmp(r2_str(0.5f), "0.50") == 0);
    assert(strcmp(r2_str(1.0f), "1.00") == 0);
    /* Out-of-range and non-finite inputs clamp instead of reading OOB. */
    assert(strcmp(ds(-0.5f), "0") == 0);
    assert(strcmp(ds(2.5f), "2") == 0);
    assert(strcmp(ds(NAN), "0") == 0);
    assert(strcmp(ds(INFINITY), "2") == 0);
    assert(strcmp(ds(-INFINITY), "0") == 0);
    assert(strcmp(r2_str(-0.5f), "0.00") == 0);
    assert(strcmp(r2_str(1.5f), "1.00") == 0);
    assert(strcmp(r2_str(NAN), "0.00") == 0);
    assert(strcmp(r2_str(INFINITY), "1.00") == 0);
    assert(strcmp(r2_str(-INFINITY), "0.00") == 0);
    printf("PASS window_writer ds/r2 table indices clamped\n");
    return 0;
}
