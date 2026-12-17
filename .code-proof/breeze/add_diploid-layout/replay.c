/* The witness of Verify.lean natively: one diploid sample of an imputed record
 * at a marker with ALT "." (n = 1), ap=false, gp=true, a1 = {0.5}, a2 = {0.25}
 * (cert = 0: the general path). Exit 42 when the sample text puts a value in
 * the DS subfield of "GT:DS:GP". Needs the project's headers, objects and
 * htslib. Usage: replay OUT_PREFIX, a path in a directory you own. */
#include <stdio.h>
#include <string.h>

#include "main/run_outputs.h"
#include "main/window_writer.h"

int main(int argc, char **argv) {
    if (argc != 2) {
        fprintf(stderr, "usage: %s OUT_PREFIX\n", argv[0]);
        return 2;
    }
    char *ids[] = {"S"};
    bool diploid[] = {true};
    samples s = {1, ids, diploid};
    par p = {.out = argv[1], .nthreads = 1, .ap = false, .gp = true, .bgen = BGEN_NONE};
    run_outputs *out = run_outputs_new(&p);
    window_writer ww;
    window_writer_open(&ww, &p, out, &s);
    const char line[] = "22\t100\tm\tA\t.\t.\t.\t.\tGT";
    marker mk;
    marker_parse(&mk, line, sizeof line - 1);
    out_rec r = {0};
    float a1[1] = {0.5f}, a2[1] = {0.25f};
    window_writer_rec_begin(&ww, &r, &mk, OUT_IMPUTED);
    window_writer_rec_probs(&r, a1, a2);
    printf("%.*s\n", (int)r.fields.l, r.fields.s);
    return strcmp(r.fields.s, "GT:DS:GP\t0|0:1") == 0 ? 42 : 0;
}
