/* Regression test for geometric growth of the meta-info lines in vcf_header.c. */
#define _POSIX_C_SOURCE 200809L

#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <unistd.h>

#include <htslib/kstring.h>

#include "blbutil/line_reader.h"
#include "vcf/vcf_header.h"

static void test_vcf_header_geometric_growth(void) {
    char path[] = "/tmp/fast-beagle-vcfhdr-XXXXXX";
    int fd = mkstemp(path);
    assert(fd >= 0);
    FILE *f = fdopen(fd, "wb");
    assert(f != NULL);
    fputs("##fileformat=VCFv4.2\n", f);
    for (int i = 0; i < 60; ++i) fprintf(f, "##INFO=<ID=X%d,Number=1,Type=String,Description=\"d\">\n", i);
    fputs("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2\n", f);
    fputs("1\t100\t.\tA\tC\t.\t.\t.\tGT\t0|1\t1\n", f);
    assert(fclose(f) == 0);

    line_reader *r = line_reader_open(path, 1);
    kstring_t first = {0, 0, NULL};
    vcf_header h = {0};
    vcf_header_read(&h, r, &first, NULL);
    assert(h.samples.n == 2);
    assert(h.samples.is_diploid[0] && !h.samples.is_diploid[1]);
    vcf_header_free(&h);
    free(first.s);
    line_reader_close(r);
    unlink(path);
    printf("PASS vcf_header_read geometric growth (60 meta-info lines)\n");
}

int main(void) {
    test_vcf_header_geometric_growth();
    return 0;
}
