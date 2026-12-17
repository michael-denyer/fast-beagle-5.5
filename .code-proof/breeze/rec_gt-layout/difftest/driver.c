/* Native side of the native-run check: one phased record through the public
 * window_writer API, for every case on stdin ("ns mask" per line, bit s of
 * mask set when sample s is diploid). Opens a writer for those samples, then
 * calls window_writer_rec_gt for each sample as phased_build does: a1 = 1,
 * a2 = 0 when diploid, else the placeholder 0. Prints
 * "[ns mask] => <fields>\thap=<hap_cnt>\tnhaps=<n_haps>\tnsamp=<n_samples>".
 * Writes only under argv[1], a scratch prefix. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "main/run_outputs.h"
#include "main/window_writer.h"

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    int ns, mask, c = 0;
    while (scanf("%d %d", &ns, &mask) == 2) {
        if (ns < 0 || ns > 8) return 2;
        char **ids = calloc((size_t)ns + 1, sizeof *ids);
        bool *diploid = calloc((size_t)ns + 1, sizeof *diploid);
        for (int s = 0; s < ns; ++s) {
            ids[s] = malloc(8);
            snprintf(ids[s], 8, "S%d", s);
            diploid[s] = (mask >> s) & 1;
        }
        samples *smp = malloc(sizeof *smp);
        *smp = (samples){ns, ids, diploid};
        char *prefix = malloc(4096);
        snprintf(prefix, 4096, "%s-%d", argv[1], c++);
        par p = {.out = prefix, .nthreads = 1, .bgen = BGEN_NONE};
        run_outputs *outs = run_outputs_new(&p);
        window_writer *ww = calloc(1, sizeof *ww);
        window_writer_open(ww, &p, outs, smp);
        char line[] = "22\t100\tm\tA\tC\t.\t.\t.\tGT";
        marker mk;
        marker_parse(&mk, line, strlen(line));
        printf("[%d %d] => ", ns, mask);
        fflush(stdout);
        out_rec r = {0};
        window_writer_rec_begin(ww, &r, &mk, OUT_PHASED);
        for (int s = 0; s < ns; ++s) window_writer_rec_gt(&r, 1, 0);
        printf("%.*s\thap=%d\tnhaps=%d\tnsamp=%d\n", (int)r.fields.l, r.fields.s, r.hap_cnt, ww->n_haps,
               r.n_samples);
        fflush(stdout);
        marker_free(&mk);
    }
    return 0;
}
