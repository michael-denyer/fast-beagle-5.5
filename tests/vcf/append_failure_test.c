/* A failed allocation while a marker is read, or looked up in the excluded
 * markers, ends the run. It used to change the marker's stored fields or keep
 * an excluded marker, in a run that then exited 0. */
#include "../failing_realloc.h"

#include "jcompat/jutf8.c"
#include "vcf/block_reader.c"
#include "vcf/filter_util.c"
#include "vcf/marker.c"

static const char RECORD[] = "1\t100\trs1\tA\tC,<DEL>\t.\t.\tEND=200\tGT\t0|1";

static void parse_marker(void) {
    marker m;
    marker_parse(&m, RECORD, strlen(RECORD));
}

/* POS without an ID, so only CHROM:POS can match. */
static void exclude_marker(void) {
    static const char no_id[] = "1\t100\t.\tA\tC\t.\t.\t.\tGT\t0|1";
    marker m;
    marker_parse(&m, no_id, strlen(no_id));
    str_set *exclude = str_set_new();
    str_set_index(exclude, "1:100", 5);
    filter_accept_marker(exclude, &m);
}

static void index_non_ascii_chrom(void) {
    static const char line[] = "chr\xe9\t100";
    index_chrom(line, strlen(line));
}

/* Valid and invalid sequences of 1 to 4 bytes, so that every kind of append runs. */
static void sanitize_text(void) {
    static const char text[] = "a\xe9" "b\xc3\xa9\xe2\x82\xac\xf0\x9f\x98\x80\xed\xa0\x80\xf0\x80\x80\x80\xff";
    kstring_t s = {strlen(text), sizeof text, util_strndup(text, strlen(text))};
    jutf8_sanitize(&s);
}

int main(void) {
    return check_failed_allocations("marker fields", parse_marker) +
            check_failed_allocations("excluded marker", exclude_marker) +
            check_failed_allocations("non-ASCII chromosome", index_non_ascii_chrom) +
            check_failed_allocations("UTF-8 replacement", sanitize_text);
}
