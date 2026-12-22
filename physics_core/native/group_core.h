// Copyright 2026 Shi-Yu Li
// SPDX-License-Identifier: Apache-2.0

#ifndef MODEL_ANALYSIS_GROUP_CORE_H
#define MODEL_ANALYSIS_GROUP_CORE_H

#include <stdint.h>

#if defined(_WIN32)
#define MA_EXPORT __declspec(dllexport)
#else
#define MA_EXPORT
#endif

#ifdef __cplusplus
extern "C" {
#endif

enum ma_status {
    MA_OK = 0,
    MA_INVALID_ARGUMENT = 1,
    MA_OVERFLOW = 2,
    MA_INSUFFICIENT_CAPACITY = 3,
    MA_NO_MEMORY = 4,
    MA_NONINTEGRAL = 5
};

/*
 * The Cartan matrix is rank by rank, in row-major order, with
 * C[i,j] = 2 (alpha_i, alpha_j) / (alpha_j, alpha_j).
 * out_roots has space for capacity rows of rank simple-root coefficients.
 * The result starts with the positive simple roots, then the negative simple
 * roots, and is completed in breadth-first reflection order. On failure
 * out_count is zero and out_roots may have been partially written.
 */
MA_EXPORT int ma_root_system(int rank, const int *cartan, int capacity,
                             int *out_roots, int *out_count);

/*
 * positive_roots has count rows of rank nonnegative simple-root coefficients.
 * d_scaled has rank positive entries proportional to the half squared root
 * lengths. labels has rank nonnegative Dynkin labels. On success each output
 * array of length count holds the exact unreduced factors of the Weyl product.
 */
MA_EXPORT int ma_weyl_factors(int rank, int count, const int *positive_roots,
                              const int *d_scaled, const int64_t *labels,
                              int64_t *numerators, int64_t *denominators);

/*
 * Evaluate the Weyl product with exact cancellation in uint64_t arithmetic.
 * MA_OVERFLOW allows callers to repeat the calculation with wider integers.
 * out_dimension is set only on success.
 *
 * All functions require distinct, nonoverlapping input and output buffers.
 */
MA_EXPORT int ma_dimension_u64(int rank, int count, const int *positive_roots,
                               const int *d_scaled, const int64_t *labels,
                               uint64_t *out_dimension);

#ifdef __cplusplus
}
#endif

#endif
