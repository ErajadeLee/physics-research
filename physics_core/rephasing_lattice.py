# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact Abelian rephasings of an integer interaction matrix, modulo known phases."""

from __future__ import annotations

from fractions import Fraction
from math import gcd, lcm, prod

from .discrete_stabilizer import _smith_kernel
from .lie import ResourceLimit


def _dot(left, right):
    return sum(a*b for a, b in zip(left, right))


def _identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def _vector(row, dimension):
    if (not isinstance(row, (tuple, list)) or len(row) != dimension
            or any(type(x) is not int for x in row)):
        raise ValueError(f'Each rephasing row must have exactly {dimension} integer entries.')
    return tuple(row)


def _characters(dimension, continuous, finite, limit):
    """Basis B of all integer characters trivial on the known subgroup K."""
    if not continuous and not finite:
        return _identity(dimension)
    # q.x = 0 mod m  iff  q.x - m*y = 0 for a unique integer y.
    # Thus the auxiliary-coordinate projection is an isomorphism of lattices,
    # including when some known generators are dependent or nonfaithful.
    width = dimension + len(finite)
    if width*(width + len(continuous) + len(finite)) > limit:
        raise ResourceLimit('Known rephasing lattice exceeds max_operations.')
    equations = [list(c) + [0]*len(finite) for c in continuous]
    for i, (order, charges) in enumerate(finite):
        row = list(charges) + [0]*len(finite)
        row[dimension+i] = -order
        equations.append(row)
    diagonal, basis = _smith_kernel(equations, width, limit)
    return [list(col[:dimension]) for col in basis[len(diagonal):]]


def _section(characters, dimension):
    """Return columns of a rational right inverse to the full-row-rank B."""
    rank = len(characters)
    rows = [list(map(Fraction, row + unit)) for row, unit in zip(characters, _identity(rank))]
    pivots = []
    for j in range(dimension):
        i = len(pivots)
        if i == rank:
            break
        k = next((k for k in range(i, rank) if rows[k][j]), None)
        if k is None:
            continue
        rows[i], rows[k] = rows[k], rows[i]
        divisor = rows[i][j]
        rows[i] = [x/divisor for x in rows[i]]
        for k, row in enumerate(rows):
            if k != i and row[j]:
                rows[k] = [x-row[j]*y for x, y in zip(row, rows[i])]
        pivots.append(j)
    if len(pivots) != rank:
        raise ArithmeticError('The known-symmetry character basis is not independent.')
    columns = [[0]*dimension for _ in range(rank)]
    for index, row in zip(pivots, rows):
        for j, value in enumerate(row[dimension:]):
            columns[j][index] = value
    if any(_dot(row, col) != (i == j) for i, row in enumerate(characters)
           for j, col in enumerate(columns)):
        raise ArithmeticError('Invalid rational section of the rephasing quotient.')
    return columns


def solve_rephasings(rows, dimension, *, known_continuous=(), known_finite=(),
                     max_operations=2_000_000):
    """Solve D theta = 0 mod 1 on T^n, modulo supplied rephasings K.

    All input vectors are integer lists in field order. Known continuous
    vectors generate circles. Each known finite pair (m, q) acts by q/m
    turns. Redundant generators are allowed but all must preserve D.

    The quotient torus is coordinatized by K-invariant characters B. Write
    D = D' B over the integers, reduce D' by Smith normal form, and lift
    generators back into the original field coordinates. Continuous vectors
    are primitive integral lifts and may wind multiple times in the quotient.
    For a finite generator, charges / denominator gives the actual field
    phases in turns, while order is its order *modulo K*. The two numbers
    need not agree. max_operations bounds each Smith reduction and the dense
    projection/lifting work, as well as the size of the input matrices.
    """
    if type(dimension) is not int or dimension < 0:
        raise ValueError('Rephasing dimension must be a nonnegative integer.')
    if type(max_operations) is not int or max_operations < 1:
        raise ValueError('max_operations must be a positive integer.')
    if dimension**2 > max_operations:
        raise ResourceLimit('Rephasing basis exceeds max_operations.')
    constraints, continuous, finite = {}, {}, {}
    entries = 0
    for data, destination in ((rows, constraints), (known_continuous, continuous), (known_finite, finite)):
        if not isinstance(data, (list, tuple)):
            raise ValueError('Rephasing matrices and generator sets must be lists or tuples.')
        entries += len(data)*max(1, dimension)
        if entries > max_operations:
            raise ResourceLimit('Rephasing input exceeds max_operations.')
        for item in data:
            if destination is finite:
                if (not isinstance(item, (list, tuple)) or len(item) != 2
                        or type(item[0]) is not int or item[0] < 1):
                    raise ValueError('Known finite generators require (positive order, integer charges).')
                order, charges = item
                vector = tuple(x % order for x in _vector(charges, dimension))
                if any(vector):
                    finite[order, vector] = None
            else:
                vector = _vector(item, dimension)
                if any(vector):
                    destination[vector] = None

    characters = _characters(dimension, continuous, finite, max_operations)
    width = len(characters)
    if continuous or finite:
        if dimension*width*(4*width + 2*len(constraints)) > max_operations:
            raise ResourceLimit('Rephasing character projection exceeds max_operations.')
        section = _section(characters, dimension)
        reduced = []
        for row in constraints:
            values = [_dot(row, col) for col in section]
            # This tests both membership in the rational span and integrality
            # in the possibly unsaturated character lattice of finite K.
            if (any(x != int(x) for x in values)
                    or any(sum(x*b[j] for x, b in zip(values, characters)) != value
                           for j, value in enumerate(row))):
                raise ValueError('The known rephasings do not preserve all interaction constraints.')
            reduced.append(list(map(int, values)))
    else:
        section = None
        reduced = list(constraints)

    diagonal, basis = _smith_kernel(reduced, width, max_operations)
    circles, cyclic = [], []
    for i, direction in enumerate(basis):
        order = diagonal[i] if i < len(diagonal) else None
        if order == 1:
            continue
        lift = ([_dot(direction, row) for row in zip(*section)] if section is not None
                else list(direction))
        scale = lcm(*(x.denominator for x in lift))
        charges = [int(x*scale) for x in lift]
        if order is None:
            divisor = gcd(*charges)
            if not divisor:
                raise ArithmeticError('Zero continuous rephasing generator.')
            circles.append([x//divisor for x in charges])
        else:
            denominator = scale*order
            divisor = gcd(denominator, *charges)
            denominator //= divisor
            cyclic.append({'order': order, 'denominator': denominator,
                           'charges': [(x//divisor) % denominator for x in charges]})
    return {'continuous': circles, 'finite': cyclic, 'rank': len(circles),
            'smith_diagonal': diagonal, 'quotient_torus_dimension': width,
            'component_group_order': prod(x['order'] for x in cyclic),
            'character_basis': characters}
