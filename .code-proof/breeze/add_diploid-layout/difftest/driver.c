/* Native side of the native-run check: one diploid sample of an imputed
 * record, through the public window_writer API, for every case on stdin
 * ("n ap gp cert" per line). Prints "[n ap gp cert] => FORMAT\tSAMPLE".
 * cert=1 passes a1 = a2 = {1, 0, ...}, the certain hom-ref input; cert=0
 * passes a1 = {0.5, 0.5, 0, ...}, a2 = {0.25, 0.75, 0, ...} (for n = 1,
 * {0.5} and {0.25}). Writes only under argv[1], a scratch prefix. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "main/run_outputs.h"
#include "main/window_writer.h"

static const char *alts[] = {".", "C", "C,G", "C,G,T", "C,G,T,AC", "C,G,T,AC,AG", "C,G,T,AC,AG,AT"};

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    char *ids[] = {"S"};
    bool diploid[] = {true};
    samples s = {1, ids, diploid};
    window_writer ww[2][2];
    run_outputs *outs[2][2];
    char prefix[2][2][4096];
    for (int ap = 0; ap < 2; ++ap) {
        for (int gp = 0; gp < 2; ++gp) {
            snprintf(prefix[ap][gp], sizeof prefix[ap][gp], "%s-ap%d-gp%d", argv[1], ap, gp);
            par p = {.out = prefix[ap][gp], .nthreads = 1, .ap = ap, .gp = gp, .bgen = BGEN_NONE};
            outs[ap][gp] = run_outputs_new(&p);
            window_writer_open(&ww[ap][gp], &p, outs[ap][gp], &s);
        }
    }
    int n, ap, gp, cert;
    out_rec r = {0};
    while (scanf("%d %d %d %d", &n, &ap, &gp, &cert) == 4) {
        if (n < 1 || n > 7 || ap < 0 || ap > 1 || gp < 0 || gp > 1) return 2;
        char line[96];
        int len = snprintf(line, sizeof line, "22\t100\tm\tA\t%s\t.\t.\t.\tGT", alts[n - 1]);
        marker mk;
        marker_parse(&mk, line, (size_t)len);
        float a1[8] = {0}, a2[8] = {0};
        if (cert) {
            a1[0] = a2[0] = 1.0f;
        } else if (n == 1) {
            a1[0] = 0.5f; a2[0] = 0.25f;
        } else {
            a1[0] = 0.5f; a1[1] = 0.5f;
            a2[0] = 0.25f; a2[1] = 0.75f;
        }
        printf("[%d %d %d %d] => ", n, ap, gp, cert);
        fflush(stdout);
        window_writer_rec_begin(&ww[ap][gp], &r, &mk, OUT_IMPUTED);
        window_writer_rec_probs(&r, a1, a2);
        printf("%.*s\n", (int)r.fields.l, r.fields.s);
        fflush(stdout);
        marker_free(&mk);
    }
    return 0;
}
