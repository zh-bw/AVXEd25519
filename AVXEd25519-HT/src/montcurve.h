/**
 * @file montcurve.h
 * @brief Header file for elliptic curve operations in projective and affine coordinates.
 *
 * This file is directly migrated from the original AVXECC library. see: https://github.com/ulhaocheng/AVXECC
 */
#ifndef _MONCURVE_H
#define _MONCURVE_H

#include "gfparith.h"
#include "utils.h"
#include <stdio.h>

// projective point (X:Y:Z), where x = X/Z, y = Y/Z
typedef struct projective_point
{
    __m256i x[NWORDS];
    __m256i y[NWORDS];
    __m256i z[NWORDS];
} ProPoint;

// affine point (x, y)
typedef struct affine_point
{
    __m256i x[NWORDS];
    __m256i y[NWORDS];
} AffPoint;


// Keep the standalone multipliers' historical pruning separate from verification.
static inline void prune_scalar(__m256i out[8], const __m256i in[8])
{
    for (int i = 0; i < 8; i++) out[i] = in[i];
    out[0] = VAND(out[0], VSET164(0xFFFFFFF8U));
    out[7] = VOR(VAND(out[7], VSET164(0x7FFFFFFFU)), VSET164(0x40000000U));
}

// Compute the x-coordinates of [k]P and [k+1]P for a supplied 255-bit scalar.
void mon_ladder(ProPoint *q1, ProPoint *q2, const __m256i *k, const __m256i *x);
void mon_ladder_step(ProPoint *p, ProPoint *q, const __m256i *xd);
void mon_mul_varbase(ProPoint *q1, ProPoint *q2, const __m256i *k, const __m256i *x);
#endif