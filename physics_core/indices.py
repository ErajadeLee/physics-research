# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact quadratic group data with the longest roots of squared length two."""
from fractions import Fraction


def quadratic_casimir(group, labels):
    """C2(R) = (lambda, lambda + 2 rho)/2 for a simple LieGroup."""
    highest = group._labels(labels)
    if not any(highest):
        return Fraction(0)
    rho = (1,) * group.rank
    shifted = tuple(v + 1 for v in highest)
    _, denominator = group._metric
    return Fraction(group._norm(shifted) - group._norm(rho),
                    2 * denominator * max(group.d_scaled))


def quadratic_index(group, labels, dimension=None):
    """T(R) = dim(R) C2(R)/dim(g). Optional dimension is caller-cached."""
    highest = group._labels(labels)
    if dimension is None:
        dimension = group.dimension(highest)
    if type(dimension) is not int or dimension < 1:
        raise ValueError("A cached representation dimension must be a positive integer.")
    return dimension * quadratic_casimir(group, highest) / (group.rank + 2 * group.positive_root_count)


def adjoint_casimir(group):
    """C2(adjoint) = 1 + (theta, rho), with theta the highest (long) root."""
    # Core's positive roots are ordered by height, in simple-root coordinates.
    lengths = group.d_scaled
    highest = group.positive_roots[-1]
    return 1 + Fraction(sum(n*d for n, d in zip(highest, lengths)), max(lengths))
