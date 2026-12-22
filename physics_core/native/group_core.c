// Copyright 2026 Shi-Yu Li
// SPDX-License-Identifier: Apache-2.0

#include "group_core.h"

#include <limits.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

#if INT_MAX > INT32_MAX
#error "The group_core int ABI requires signed int no wider than 32 bits."
#endif

typedef struct {
    int rank;
    size_t capacity;
    size_t count;
    size_t table_size;
    int *roots;
    size_t *table;
} RootQueue;

static int matrix_fits(int rows, int columns)
{
    return (size_t)rows <= SIZE_MAX / sizeof(int) / (size_t)columns;
}

static uint64_t root_hash(const int *root, int rank)
{
    uint64_t hash = UINT64_C(14695981039346656037);
    for (int i = 0; i < rank; ++i) {
        hash ^= (uint32_t)root[i];
        hash *= UINT64_C(1099511628211);
    }
    return hash ^ (hash >> 32);
}

static int enqueue_root(RootQueue *queue, const int *root)
{
    const size_t mask = queue->table_size - 1;
    const size_t width = (size_t)queue->rank;
    const size_t row_bytes = width * sizeof(int);
    size_t slot = (size_t)root_hash(root, queue->rank) & mask;
    while (queue->table[slot] != 0) {
        const int *other = queue->roots + (queue->table[slot] - 1) * width;
        if (memcmp(other, root, row_bytes) == 0) {
            return MA_OK;
        }
        slot = (slot + 1) & mask;
    }
    if (queue->count == queue->capacity) {
        return MA_INSUFFICIENT_CAPACITY;
    }
    memcpy(queue->roots + queue->count * width, root, row_bytes);
    ++queue->count;
    queue->table[slot] = queue->count;
    return MA_OK;
}

static int64_t cartan_entry(const int *cartan, int rank, int row, int column)
{
    return cartan[(size_t)row * (size_t)rank + (size_t)column];
}

static int populate_roots(RootQueue *queue, const int *cartan, int *reflected)
{
    const int rank = queue->rank;
    const size_t row_bytes = (size_t)rank * sizeof(int);
    for (int sign = 1; sign >= -1; sign -= 2) {
        for (int i = 0; i < rank; ++i) {
            memset(reflected, 0, row_bytes);
            reflected[i] = sign;
            int status = enqueue_root(queue, reflected);
            if (status != MA_OK) {
                return status;
            }
        }
    }

    for (size_t head = 0; head < queue->count; ++head) {
        const int *root = queue->roots + head * (size_t)rank;
        for (int i = 0; i < rank; ++i) {
            int64_t coordinate = 0;
            for (int j = 0; j < rank; ++j) {
                int64_t term = root[j] * cartan_entry(cartan, rank, j, i);
                if ((term > 0 && coordinate > INT64_MAX - term) ||
                    (term < 0 && coordinate < INT64_MIN - term)) {
                    return MA_OVERFLOW;
                }
                coordinate += term;
            }
            if (!coordinate) {
                continue;
            }
            if (coordinate < (int64_t)root[i] - INT_MAX ||
                coordinate > (int64_t)root[i] - INT_MIN) {
                return MA_OVERFLOW;
            }
            memcpy(reflected, root, row_bytes);
            reflected[i] = (int)((int64_t)root[i] - coordinate);
            int status = enqueue_root(queue, reflected);
            if (status != MA_OK) {
                return status;
            }
        }
    }
    return MA_OK;
}

int ma_root_system(int rank, const int *cartan, int capacity, int *out_roots,
                   int *out_count)
{
    if (!out_count) {
        return MA_INVALID_ARGUMENT;
    }
    *out_count = 0;
    if (rank < 1 || capacity < 1 || !cartan || !out_roots) {
        return MA_INVALID_ARGUMENT;
    }
    if (rank > capacity / 2) {
        return MA_INSUFFICIENT_CAPACITY;
    }
    if (!matrix_fits(rank, rank) || !matrix_fits(capacity, rank)) {
        return MA_OVERFLOW;
    }

    size_t table_size = 1;
    const size_t largest = SIZE_MAX / sizeof(size_t);
    while (table_size / 2 < (size_t)capacity) {
        if (table_size > largest / 2) {
            return MA_OVERFLOW;
        }
        table_size *= 2;
    }
    RootQueue queue = {rank, (size_t)capacity, 0, table_size, out_roots, NULL};
    queue.table = calloc(table_size, sizeof(*queue.table));
    int *reflected = malloc((size_t)rank * sizeof(*reflected));
    if (!queue.table || !reflected) {
        free(queue.table);
        free(reflected);
        return MA_NO_MEMORY;
    }

    int status = populate_roots(&queue, cartan, reflected);
    free(reflected);
    free(queue.table);
    if (status == MA_OK) {
        *out_count = (int)queue.count;
    }
    return status;
}

static int validate_weyl_input(int rank, int count, const int *roots,
                               const int *d_scaled, const int64_t *labels)
{
    if (rank < 1 || count < 0 || (count && !roots) || !d_scaled || !labels) {
        return MA_INVALID_ARGUMENT;
    }
    if (!matrix_fits(count, rank) || (size_t)rank > SIZE_MAX / sizeof(*labels) ||
        (size_t)count > SIZE_MAX / sizeof(int64_t)) {
        return MA_OVERFLOW;
    }
    for (int i = 0; i < rank; ++i) {
        if (d_scaled[i] < 1 || labels[i] < 0) {
            return MA_INVALID_ARGUMENT;
        }
    }
    return MA_OK;
}

static int weyl_factor(int rank, const int *root, const int *d_scaled,
                       const int64_t *labels, int64_t *numerator,
                       int64_t *denominator)
{
    int64_t top = 0;
    int64_t bottom = 0;
    for (int i = 0; i < rank; ++i) {
        if (root[i] < 0) {
            return MA_INVALID_ARGUMENT;
        }
        if (!root[i]) {
            continue;
        }
        int64_t scaled = (int64_t)root[i] * d_scaled[i];
        if (labels[i] >= INT64_MAX / scaled || bottom > INT64_MAX - scaled) {
            return MA_OVERFLOW;
        }
        int64_t shifted = (labels[i] + 1) * scaled;
        if (top > INT64_MAX - shifted) {
            return MA_OVERFLOW;
        }
        bottom += scaled;
        top += shifted;
    }
    if (!bottom) {
        return MA_INVALID_ARGUMENT;
    }
    *numerator = top;
    *denominator = bottom;
    return MA_OK;
}

int ma_weyl_factors(int rank, int count, const int *positive_roots,
                    const int *d_scaled, const int64_t *labels,
                    int64_t *numerators, int64_t *denominators)
{
    if (count > 0 && (!numerators || !denominators || numerators == denominators)) {
        return MA_INVALID_ARGUMENT;
    }
    int status = validate_weyl_input(rank, count, positive_roots, d_scaled, labels);
    if (status != MA_OK) {
        return status;
    }
    for (int i = 0; i < count; ++i) {
        const int *root = positive_roots + (size_t)i * (size_t)rank;
        status = weyl_factor(rank, root, d_scaled, labels, &numerators[i], &denominators[i]);
        if (status != MA_OK) {
            return status;
        }
    }
    return MA_OK;
}

static void cancel(uint64_t *a, uint64_t *b)
{
    uint64_t remainder = *b;
    uint64_t divisor = *a;
    while (remainder != 0) {
        uint64_t next = divisor % remainder;
        divisor = remainder;
        remainder = next;
    }
    *a /= divisor;
    *b /= divisor;
}

int ma_dimension_u64(int rank, int count, const int *positive_roots,
                     const int *d_scaled, const int64_t *labels,
                     uint64_t *out_dimension)
{
    if (!out_dimension) {
        return MA_INVALID_ARGUMENT;
    }
    int status = validate_weyl_input(rank, count, positive_roots, d_scaled, labels);
    if (status != MA_OK) {
        return status;
    }
    uint64_t numerator = 1;
    uint64_t denominator = 1;
    for (int i = 0; i < count; ++i) {
        const int *root = positive_roots + (size_t)i * (size_t)rank;
        int64_t top;
        int64_t bottom;
        status = weyl_factor(rank, root, d_scaled, labels, &top, &bottom);
        if (status != MA_OK) {
            return status;
        }
        uint64_t factor_numerator = (uint64_t)top;
        uint64_t factor_denominator = (uint64_t)bottom;
        cancel(&factor_numerator, &factor_denominator);
        cancel(&numerator, &factor_denominator);
        cancel(&factor_numerator, &denominator);
        if (numerator > UINT64_MAX / factor_numerator ||
            denominator > UINT64_MAX / factor_denominator) {
            return MA_OVERFLOW;
        }
        numerator *= factor_numerator;
        denominator *= factor_denominator;
    }
    if (denominator != 1) {
        return MA_NONINTEGRAL;
    }
    *out_dimension = numerator;
    return MA_OK;
}
