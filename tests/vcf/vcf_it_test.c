/* Where vcf_it raises a failed read, among the records and the parse errors of
 * the lines before it. The input is a BGZF file with a damaged block after its
 * last line. One thread reads it, because with more htslib can report the
 * damage before the good blocks in front of it have been read. */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/bgzf.h>
#include <htslib/kstring.h>

#include "blbutil/utilities.h"
#include "vcf/gt_rec.h"
#include "vcf/line_batch.h"
#include "vcf/vcf_it.h"

enum { NO_BAD_LINE = 0 };

static const char *path = "build/vcf/vcf_it_test.vcf.gz";

/* Line j of the n data lines is at position j. */
static void write_input(int n, int bad_line, bool damaged) {
    kstring_t text = {0, 0, NULL};
    kputs("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n", &text);
    for (int j = 1; j <= n; ++j) ksprintf(&text, "20\t%d\t.\tA\tC\t.\t.\t.\tGT\t%s\n", j, j == bad_line ? "0|x" : "0|1");
    BGZF *z = bgzf_open(path, "w");
    assert(z != NULL);
    assert(bgzf_write(z, text.s, text.l) == (ssize_t)text.l);
    assert(bgzf_close(z) == 0);
    free(text.s);
    if (damaged) {
        FILE *f = fopen(path, "ab");
        assert(f != NULL);
        assert(fputs("These bytes are not a BGZF block.", f) >= 0);
        assert(fclose(f) == 0);
    }
}

typedef struct {
    sample_file_it it;
    int n_recs;
} reading;

static void read_all(void *arg) {
    reading *r = arg;
    gt_rec *rec;
    while ((rec = sample_file_it_next(r->it)) != NULL) {
        assert(rec->marker.pos == ++r->n_recs);
        gt_rec_release(rec);
    }
}

static void check(const char *name, int n, int bad_line, bool damaged, int n_recs, const char *expected) {
    write_input(n, bad_line, damaged);
    reading r = {vcf_it_open(path, NULL, NULL, 1), 0};
    char *error = util_try(read_all, &r);
    bool ends_as_expected = expected == NULL ? error == NULL : error != NULL && strstr(error, expected) != NULL;
    if (r.n_recs != n_recs || !ends_as_expected) {
        fprintf(stderr, "FAIL %s: %d records, then %s; want %d, then %s\n", name, r.n_recs,
                error == NULL ? "the end" : error, n_recs, expected == NULL ? "the end" : expected);
        exit(1);
    }
    free(error);
    sample_file_it_close(r.it);
    printf("PASS %s\n", name);
}

int main(void) {
    const char *read_error = "Error reading ", *parse_error = "ERROR: Invalid allele [x]";
    check("an undamaged file ends after its last record", 5, NO_BAD_LINE, false, 5, NULL);
    check("a failed read is raised in place of the last record", 5, NO_BAD_LINE, true, 4, read_error);
    check("a failed read replaces a parse error in its batch", 5, 3, true, 2, read_error);
    check("a parse error in an earlier batch comes first", LINE_BATCH_SIZE + 5, 3, true, 2, parse_error);
    check("a failed read after a full batch", LINE_BATCH_SIZE, NO_BAD_LINE, true, LINE_BATCH_SIZE - 1, read_error);
    check("a failed read after the first line of a batch", LINE_BATCH_SIZE + 1, NO_BAD_LINE, true, LINE_BATCH_SIZE, read_error);
    remove(path);
    return 0;
}
