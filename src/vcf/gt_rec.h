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
#ifndef VCF_GT_REC_H
#define VCF_GT_REC_H

#include <stdatomic.h>
#include <stdbool.h>
#include <stdint.h>

#include "blbutil/int_list.h"
#include "vcf/hap_lists.h"
#include "vcf/marker.h"
#include "vcf/vcf_header.h"

/* The form TO_LOWMEM_GT_REC chooses: a low-frequency record keeps the
 * haplotypes carrying each non-major allele, any other keeps every allele in
 * a bit array. */
typedef enum { GT_LOW_MAF, GT_BIT_ARRAY } gt_rec_kind;

/* A target VCF record. A haploid sample's allele fills both of its haplotypes.
 * Phase is one flag per record: false if any genotype is unphased or missing. */
typedef struct {
    atomic_int refs;        /* owners; see gt_rec_release */
    marker marker;
    bool is_phased;
    int n_haps;
    gt_rec_kind kind;       /* which union member holds the alleles */
    union {
        struct {
            hap_lists lists;
            int_list missing;   /* increasing sample indices with a missing allele */
        } low_maf;
        struct {
            int bits_per_allele;
            uint64_t *alleles;
            uint64_t *missing;  /* one bit per sample */
        } bits;
    };
} gt_rec;

/* Parses a target record as TO_LOWMEM_GT_REC does, exiting with Java's message
 * on a format error. */
void gt_rec_parse(gt_rec *rec, const char *line, size_t len, const vcf_header *h);
void gt_rec_free(gt_rec *rec);
/* For heap records shared by windows, whose owners can be on the window reader
 * and caller threads: add an owner, or drop one and free the record with its
 * last owner. */
gt_rec *gt_rec_retain(gt_rec *rec);
void gt_rec_release(gt_rec *rec);

/* GTRec.get: the allele on a haplotype, or -1 if the sample has a missing allele. */
int gt_rec_get(const gt_rec *rec, int hap);
const char *gt_rec_class_name(const gt_rec *rec);

#endif
