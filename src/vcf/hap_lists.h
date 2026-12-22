/* SPDX-License-Identifier: GPL-3.0-or-later */
#ifndef VCF_HAP_LISTS_H
#define VCF_HAP_LISTS_H

#include <stdlib.h>
#include <string.h>

#include "blbutil/int_list.h"
#include "blbutil/utilities.h"
#include "jcompat/jarrays.h"

/* A record's alleles as the haplotypes that carry each non-major allele, the
 * form Java's low-frequency target and allele-coded reference classes share.
 * A zeroed hap_lists has no alleles and can be freed. */
typedef struct {
    int n_alleles;
    int major;       /* the allele of every haplotype that is in no list */
    int_list *haps;  /* per allele, increasing haplotypes; empty for the major allele */
} hap_lists;

/* Empty lists. The caller sets major, which is -1 here. */
static inline hap_lists hap_lists_new(int n_alleles) {
    size_t size = (size_t)n_alleles * sizeof(int_list);
    hap_lists l = {n_alleles, -1, util_malloc(size)};
    memset(l.haps, 0, size);
    return l;
}

static inline void hap_lists_free(hap_lists *l) {
    for (int a = 0; a < l->n_alleles; ++a) free(l->haps[a].v);
    free(l->haps);
}

static inline int hap_lists_get(const hap_lists *l, int hap) {
    for (int a = 0; a < l->n_alleles; ++a) {
        if (a != l->major && jarrays_search_int(l->haps[a].v, 0, l->haps[a].n, hap) >= 0) return a;
    }
    return l->major;
}

/* How many haplotypes carry a non-major allele. */
static inline int hap_lists_n_non_major(const hap_lists *l) {
    int n = 0;
    for (int a = 0; a < l->n_alleles; ++a) {
        if (a != l->major) n += l->haps[a].n;
    }
    return n;
}

#endif
