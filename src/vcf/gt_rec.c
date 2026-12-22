/*
 * Copyright (C) 2014-2021 Brian L. Browning
 * Ported to C from Beagle 5.5 (27Feb25) vcf/VcfRecGTParser.java (hapListRep),
 * vcf/VcfIt.java (TO_LOWMEM_GT_REC), vcf/LowMafDiallelicGTRec.java,
 * vcf/LowMafGTRec.java and vcf/BitArrayGTRec.java; modified 2026.
 *
 * This file is part of fast-beagle, a C port of Beagle. It is free software:
 * you can redistribute it and/or modify it under the terms of the GNU General
 * Public License as published by the Free Software Foundation, either version 3
 * of the License, or (at your option) any later version. See LICENSE.
 */
#include "vcf/gt_rec.h"

#include <stdlib.h>
#include <string.h>

#include "blbutil/bit_array.h"
#include "blbutil/int_list.h"
#include "blbutil/utilities.h"
#include "jcompat/jarrays.h"
#include "vcf/gt_parse.h"

void gt_rec_parse(gt_rec *rec, const char *line, size_t len, const vcf_header *h) {
    memset(rec, 0, sizeof *rec);
    marker_parse(&rec->marker, line, len);
    const samples *smp = &h->samples;
    int n_alleles = marker_n_alleles(&rec->marker);
    gt_fields f;
    gt_fields_init(&f, line, len, h, &rec->marker, false);

    /* VcfRecGTParser.hapListRep */
    hap_lists lists = hap_lists_new(n_alleles);
    int_list missing = {0};
    bool is_phased = true;
    for (int s = 0; s < smp->n; ++s) {
        gt_field gt;
        gt_fields_next(&f, s, &gt);
        is_phased &= !gt.diploid || line[gt.end1] == '|';
        if (gt.diploid != smp->is_diploid[s]) gt_ploidy_error(&f, s, gt.diploid);
        int a1 = gt_parse_allele(&f, gt.start, gt.end1);
        int a2 = gt.diploid ? gt_parse_allele(&f, gt.end1 + 1, gt.end2) : a1;
        if (a1 < 0 || a2 < 0) {
            int_list_add(&missing, s);
            is_phased = false;
        } else {
            int_list_add(&lists.haps[a1], s << 1);
            int_list_add(&lists.haps[a2], (s << 1) | 1);
        }
    }

    /* HapListRep.majorAllele: the most frequent allele, the lowest index on ties. */
    lists.major = 0;
    for (int a = 1; a < n_alleles; ++a) {
        if (lists.haps[a].n > lists.haps[lists.major].n) lists.major = a;
    }

    rec->is_phased = is_phased;
    rec->n_haps = smp->n << 1;
    if (hap_lists_n_non_major(&lists) <= (smp->n >> 7)) {
        rec->kind = GT_LOW_MAF;
        free(lists.haps[lists.major].v);
        lists.haps[lists.major] = (int_list){0};
        rec->low_maf.lists = lists;
        rec->low_maf.missing = missing;
    } else {
        rec->kind = GT_BIT_ARRAY;
        int bpa = marker_bits_per_allele(&rec->marker);
        rec->bits.bits_per_allele = bpa;
        rec->bits.alleles = bit_array_new((size_t)rec->n_haps * (size_t)bpa);
        rec->bits.missing = bit_array_new((size_t)smp->n);
        for (int a = 0; a < n_alleles; ++a) {
            const int_list *haps = &lists.haps[a];
            for (int j = 0; j < haps->n; ++j) {
                for (int k = 0; k < bpa; ++k) {
                    if ((a >> k) & 1) bit_array_set(rec->bits.alleles, (size_t)haps->v[j] * (size_t)bpa + (size_t)k);
                }
            }
        }
        for (int j = 0; j < missing.n; ++j) bit_array_set(rec->bits.missing, (size_t)missing.v[j]);
        hap_lists_free(&lists);
        free(missing.v);
    }
}

void gt_rec_free(gt_rec *rec) {
    marker_free(&rec->marker);
    if (rec->kind == GT_BIT_ARRAY) {
        free(rec->bits.alleles);
        free(rec->bits.missing);
    } else {
        hap_lists_free(&rec->low_maf.lists);
        free(rec->low_maf.missing.v);
    }
    memset(rec, 0, sizeof *rec);
}

gt_rec *gt_rec_retain(gt_rec *rec) {
    ++rec->refs;
    return rec;
}

void gt_rec_release(gt_rec *rec) {
    if (rec != NULL && --rec->refs == 0) {
        gt_rec_free(rec);
        free(rec);
    }
}

int gt_rec_get(const gt_rec *rec, int hap) {
    if (hap < 0 || hap >= rec->n_haps) util_exit("java.lang.IndexOutOfBoundsException: %d", hap);
    if (rec->kind == GT_BIT_ARRAY) {
        if (bit_array_get(rec->bits.missing, (size_t)(hap >> 1))) return -1;
        return allele_bits_get(rec->bits.alleles, hap, rec->bits.bits_per_allele);
    }
    int allele = hap_lists_get(&rec->low_maf.lists, hap);
    if (allele != rec->low_maf.lists.major) return allele;
    const int_list *missing = &rec->low_maf.missing;
    return jarrays_search_int(missing->v, 0, missing->n, hap >> 1) >= 0 ? -1 : allele;
}

const char *gt_rec_class_name(const gt_rec *rec) {
    if (rec->kind == GT_BIT_ARRAY) return "BitArrayGTRec";
    return marker_n_alleles(&rec->marker) == 2 ? "LowMafDiallelicGTRec" : "LowMafGTRec";
}
