/*
 * Copyright (C) 2014-2021 Brian L. Browning
 * Ported to C from Beagle 5.5 (27Feb25) vcf/RefGTRec.java,
 * vcf/TwoAlleleRefGTRec.java, vcf/AlleleRefGTRec.java, vcf/HapRefGTRec.java and
 * vcf/VcfRecGTParser.java (phasedAlleles, nonMajRefIndices); modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#include "vcf/ref_gt_rec.h"

#include <assert.h>
#include <limits.h>
#include <stdlib.h>
#include <string.h>

#include <htslib/kstring.h>

#include "blbutil/trace.h"
#include "blbutil/utilities.h"
#include "vcf/gt_parse.h"
#include "vcf/vcf_it.h"

/* VcfRecGTParser.nonMajRefIndices keeps the lower allele on a tie. */
static void init_hap_lists(ref_gt_rec *rec, int n_alleles, int n_haps, const int *counts) {
    int major = 0;
    for (int a = 1; a < n_alleles; ++a) {
        if (counts[a] > counts[major]) major = a;
    }
    hap_lists lists = hap_lists_new(n_alleles);
    lists.major = major;
    for (int a = 0; a < n_alleles; ++a) {
        if (a != major) lists.haps[a] = (int_list){util_malloc((size_t)counts[a] * sizeof(int)), counts[a], counts[a]};
    }
    rec->n_haps = n_haps;
    ref_gt_rec_set_allele_coded(rec, lists);
}

/* Try only phased diploid GT rows with no skipped samples. Validate while
 * counting, leaving the cursor untouched so the general parser still reports
 * the first error in Java's order. */
static bool parse_biallelic_row(ref_gt_rec *rec, const gt_fields *f) {
    const samples *smp = &f->h->samples;
    int n = smp->n;
    /* gt_fields_init found the ninth tab. Check the FORMAT field immediately
     * before it and include that tab in the first four-byte column. */
    const char *cols = f->rec + f->tab;
    if (n > INT_MAX / 2 || f->h->n_header_fields - 9 != n
            || f->len - (size_t)f->tab != (size_t)n * 4
            || memcmp(cols - 3, "\tGT", 3) != 0) return false;

    int alt_count = 0;
    int invalid = 0;
    for (int s = 0; s < n; ++s) {
        const char *c = cols + (size_t)s * 4;
        invalid |= !smp->is_diploid[s];
        invalid |= c[0] != '\t';
        invalid |= c[2] != '|';
        invalid |= c[1] != '0' && c[1] != '1';
        invalid |= c[3] != '0' && c[3] != '1';
        alt_count += (c[1] == '1') + (c[3] == '1');
    }
    if (invalid) return false;

    int counts[] = {2 * n - alt_count, alt_count};
    init_hap_lists(rec, 2, 2 * n, counts);
    int minor = 1 - rec->lists.major;
    if (counts[minor] == 0) return true;
    int *haps = rec->lists.haps[minor].v;
    char digit = '0' + minor;
    int k = 0;
    for (int s = 0; s < n; ++s) {
        const char *c = cols + (size_t)s * 4;
        if (c[1] == digit) haps[k++] = 2 * s;
        if (c[3] == digit) haps[k++] = 2 * s + 1;
    }
    return true;
}

void ref_gt_rec_parse(ref_gt_rec *rec, const char *line, size_t len, const vcf_header *h) {
    memset(rec, 0, sizeof *rec);
    marker_parse(&rec->marker, line, len);
    const samples *smp = &h->samples;
    int n_alleles = marker_n_alleles(&rec->marker);
    gt_fields f;
    gt_fields_init(&f, line, len, h, &rec->marker, true);
    if (n_alleles == 2 && parse_biallelic_row(rec, &f)) return;

    /* VcfRecGTParser.phasedAlleles: here the alleles are parsed before the ploidy check. */
    int n_haps = smp->n << 1;
    int *alleles = util_malloc((size_t)n_haps * sizeof *alleles);
    for (int s = 0; s < smp->n; ++s) {
        /* A phased diploid "d|d" column with no skipped column before it
         * parses directly; anything else, errors included, takes the general
         * path below. */
        size_t p = (size_t)f.tab + 1;
        if (f.tab != -1 && h->included[s] == f.unfilt + 1 && smp->is_diploid[s] && p + 3 <= len
                && (p + 3 == len || line[p + 3] == '\t') && line[p + 1] == '|'
                && line[p] >= '0' && line[p] <= '9' && line[p + 2] >= '0' && line[p + 2] <= '9'
                && line[p] - '0' < n_alleles && line[p + 2] - '0' < n_alleles) {
            alleles[s << 1] = line[p] - '0';
            alleles[(s << 1) | 1] = line[p + 2] - '0';
            f.unfilt = h->included[s];
            f.tab = p + 3 == len ? -1 : (long)(p + 3);
            continue;
        }
        gt_field gt;
        gt_fields_next(&f, s, &gt);
        int a1 = gt_parse_allele(&f, gt.start, gt.end1);
        int a2 = gt.diploid ? gt_parse_allele(&f, gt.end1 + 1, gt.end2) : a1;
        if (gt.diploid != smp->is_diploid[s]) gt_ploidy_error(&f, s, gt.diploid);
        if ((gt.diploid && line[gt.end1] != '|') || a1 == -1 || a2 == -1) {
            gt_sample_error(&f, "unphased or missing genotype", s);
        }
        alleles[s << 1] = a1;
        alleles[(s << 1) | 1] = a2;
    }

    /* VcfRecGTParser.nonMajRefIndices */
    int *counts = util_malloc((size_t)n_alleles * sizeof *counts);
    memset(counts, 0, (size_t)n_alleles * sizeof *counts);
    for (int j = 0; j < n_haps; ++j) ++counts[alleles[j]];
    init_hap_lists(rec, n_alleles, n_haps, counts);
    memset(counts, 0, (size_t)n_alleles * sizeof *counts);
    for (int j = 0; j < n_haps; ++j) {
        int a = alleles[j];
        if (a != rec->lists.major) rec->lists.haps[a].v[counts[a]++] = j;
    }
    free(counts);
    free(alleles);
}

seq_group *seq_group_new(int n_haps, int n_seq) {
    seq_group *g = util_malloc(sizeof *g);
    g->refs = 1;
    g->n_haps = n_haps;
    g->n_seq = n_seq;
    g->trace_id = -1;
    g->hap_to_seq = util_malloc((size_t)n_haps * sizeof *g->hap_to_seq);
    return g;
}

seq_group *seq_group_retain(seq_group *g) {
    ++g->refs;
    return g;
}

void seq_group_release(seq_group *g) {
    if (g != NULL && --g->refs == 0) {
        free(g->hap_to_seq);
        free(g);
    }
}

void ref_gt_rec_set_allele_coded(ref_gt_rec *rec, hap_lists lists) {
    assert(rec->kind == REF_ALLELE_CODED && rec->lists.haps == NULL);
    rec->lists = lists;
}

void ref_gt_rec_set_seq_coded(ref_gt_rec *rec, seq_group *g, uint8_t *seq_to_allele) {
    assert(rec->kind == REF_ALLELE_CODED);
    hap_lists_free(&rec->lists);
    rec->kind = REF_SEQ_CODED;
    rec->seqs = (seq_coding){seq_group_retain(g), seq_to_allele};
}

static void ref_gt_rec_free(ref_gt_rec *rec) {
    marker_free(&rec->marker);
    if (rec->kind == REF_SEQ_CODED) {
        seq_group_release(rec->seqs.group);
        free(rec->seqs.to_allele);
    } else {
        hap_lists_free(&rec->lists);
    }
    memset(rec, 0, sizeof *rec);
}

ref_gt_rec *ref_gt_rec_retain(ref_gt_rec *rec) {
    ++rec->refs;
    return rec;
}

void ref_gt_rec_release(ref_gt_rec *rec) {
    if (rec != NULL && --rec->refs == 0) {
        ref_gt_rec_free(rec);
        free(rec);
    }
}

int ref_gt_rec_get(const ref_gt_rec *rec, int hap) {
    if (hap < 0 || hap >= rec->n_haps) util_exit("java.lang.IndexOutOfBoundsException: %d", hap);
    if (rec->kind == REF_SEQ_CODED) return rec->seqs.to_allele[rec->seqs.group->hap_to_seq[hap]];
    return hap_lists_get(&rec->lists, hap);
}

void ref_gt_rec_alleles(const ref_gt_rec *rec, const int *haps, int n, int *out) {
    if (rec->kind == REF_SEQ_CODED) {
        for (int i = 0; i < n; ++i) out[i] = rec->seqs.to_allele[rec->seqs.group->hap_to_seq[haps[i]]];
        return;
    }
    const hap_lists *lists = &rec->lists;
    for (int i = 0; i < n; ++i) out[i] = lists->major;
    for (int a = 0; a < lists->n_alleles; ++a) {
        const int *v = lists->haps[a].v;
        int len = lists->haps[a].n;
        for (int i = 0, k = 0; i < n && k < len;) {
            if (haps[i] < v[k]) ++i;
            else if (haps[i] > v[k]) ++k;
            else {
                out[i++] = a;
                ++k;
            }
        }
    }
}

int ref_gt_rec_major_allele(const ref_gt_rec *rec) {
    if (rec->kind == REF_ALLELE_CODED) return rec->lists.major;
    int n_alleles = marker_n_alleles(&rec->marker);
    int *counts = util_malloc((size_t)n_alleles * sizeof *counts);
    memset(counts, 0, (size_t)n_alleles * sizeof *counts);
    for (int h = 0; h < rec->n_haps; ++h) ++counts[ref_gt_rec_get(rec, h)];
    int major = 0;
    for (int a = 1; a < n_alleles; ++a) {
        if (counts[a] > counts[major]) major = a;
    }
    free(counts);
    return major;
}

const char *ref_gt_rec_class_name(const ref_gt_rec *rec) {
    if (rec->kind == REF_SEQ_CODED) return "HapRefGTRec";
    return marker_n_alleles(&rec->marker) == 2 ? "TwoAlleleRefGTRec" : "AlleleRefGTRec";
}

void ref_gt_rec_trace(const ref_gt_rec *rec) {
    vcf_it_trace_marker("T1a-ref", &rec->marker);
    kstring_t s = {0, 0, NULL};
    if (rec->kind == REF_SEQ_CODED) {
        seq_group *g = rec->seqs.group;
        if (g->trace_id < 0) {
            static int n_groups;
            g->trace_id = n_groups++;
            ksprintf(&s, "group\t%d\t", g->trace_id);
            for (int h = 0; h < g->n_haps; ++h) {
                if (h > 0) kputc(',', &s);
                kputw(g->hap_to_seq[h], &s);
            }
            trace_line("T1d-ref", "%s", s.s);
            s.l = 0;
        }
    }
    ksprintf(&s, "rec\t%s\t%d\t", ref_gt_rec_class_name(rec), ref_gt_rec_major_allele(rec));
    if (rec->kind == REF_SEQ_CODED) {
        kputw(rec->seqs.group->trace_id, &s);
        kputc('\t', &s);
        for (int j = 0; j < rec->seqs.group->n_seq; ++j) {
            if (j > 0) kputc(',', &s);
            kputw(rec->seqs.to_allele[j], &s);
        }
    } else {
        kputs("-\t-", &s);
    }
    kputc('\t', &s);
    for (int h = 0; h < rec->n_haps; ++h) {
        if (h > 0) kputc(',', &s);
        kputw(ref_gt_rec_get(rec, h), &s);
    }
    trace_line("T1d-ref", "%s", s.s);
    free(s.s);
}

const marker *ref_gt_rec_it_marker(const void *rec) {
    return &((const ref_gt_rec *)rec)->marker;
}

void ref_gt_rec_it_release(void *rec) {
    ref_gt_rec_release(rec);
}
