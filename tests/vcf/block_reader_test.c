/* Replay consumption and EOF refill at the parser's publication boundary.
 * Interpose unlock only in this translation unit; production needs no hook. */
#include <assert.h>
#include <pthread.h>
#include <stdio.h>

static int consume_on_unlock(pthread_mutex_t *mutex);
#include "blbutil/line_reader.h"
static bool read_test_line(line_reader *source, kstring_t *out);
#define line_reader_next_raw read_test_line
#define pthread_mutex_unlock consume_on_unlock
#include "vcf/block_reader.c"
#undef pthread_mutex_unlock
#undef line_reader_next_raw

static block_reader *reader;
static bool recycled;

static int consume_on_unlock(pthread_mutex_t *mutex) {
    int result = pthread_mutex_unlock(mutex);
    if (reader == NULL || recycled || reader->n_full == 0) return result;
    /* No other threads run in this test. Model the consumer finishing the
     * published batch, then the reader reusing that slot for EOF, before
     * the parser resumes after unlocking. */
    line_batch *b = reader->full[reader->full_head];
    ref_gt_rec *rec = b->recs[0];
    assert(b->n == 1 && rec->marker.pos == 1000);
    ref_gt_rec_release(rec);
    reader->full_head = (reader->full_head + 1) % BLOCK_READER_SLOTS;
    --reader->n_full;
    read_lines(reader, b);  /* have_line is false: refill with EOF */
    reader->read[(reader->read_head + reader->n_read++) % BLOCK_READER_SLOTS] = b;
    recycled = true;
    return result;
}

static const char *line = "20\t1000\t.\tA\tC\t.\tPASS\t.\tGT\t0|1";
static int remaining;

static bool read_test_line(line_reader *source, kstring_t *out) {
    (void)source;
    if (remaining-- == 0) util_exit("injected reference read failure");
    kputs(line, out);
    return true;
}

static void take(void *arg) {
    ref_gt_rec *rec = block_reader_next(arg);
    assert(rec != NULL && rec->marker.pos == 1000);
    ref_gt_rec_release(rec);
}

static void check_read_failure(const vcf_header *h, int complete, bool early_close) {
    kstring_t first = {0, 0, NULL};
    kputs(line, &first);
    remaining = complete * LINE_BATCH_SIZE + 2;
    block_reader *r = block_reader_open(NULL, first, h, 2);
    for (int j = 0; j < complete * LINE_BATCH_SIZE; ++j) take(r);
    if (!early_close) {
        char *error = util_try(take, r);
        assert(error && strcmp(error, "injected reference read failure") == 0);
        free(error);
    }
    block_reader_close(r);
    /* The failed read ends the file: the reader thread reads nothing after it. */
    assert(remaining >= -1);
}

int main(void) {
    char header[] = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tR1";
    char *headers[] = {header};
    vcf_header h;
    vcf_header_init(&h, "memory", headers, 1, line, strlen(line), NULL);
    reader = util_malloc(sizeof *reader);
    *reader = (block_reader){0};
    reader->header = &h;
    reader->n_threads = 1;
    pthread_mutex_init(&reader->mutex, NULL);
    pthread_cond_init(&reader->changed, NULL);
    line_batch *b = &reader->slots[0];
    kputs(line, &b->lines[0]);
    index_chrom(line, strlen(line));
    b->n = 1;
    reader->read[0] = b;
    reader->n_read = 1;

    parse_batches(reader);
    assert(recycled);
    /* A parser that rereads b->n after publishing exits before forwarding EOF. */
    assert(reader->n_full == 1 && reader->n_read == 0);
    assert(block_reader_next(reader) == NULL);
    assert(block_reader_next(reader) == NULL);

    pthread_mutex_destroy(&reader->mutex);
    pthread_cond_destroy(&reader->changed);
    free(b->lines[0].s);
    free(reader);
    reader = NULL;
    check_read_failure(&h, 0, false);
    check_read_failure(&h, 1, false);
    check_read_failure(&h, BLOCK_READER_SLOTS + 1, false);
    check_read_failure(&h, 1, true);
    puts("PASS failed reads follow complete reference batches and allow early close");
    vcf_header_free(&h);
    puts("PASS parser publishes EOF after its previous batch is recycled");
    return 0;
}
