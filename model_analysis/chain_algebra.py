# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Identify regular compact stabilizers by their exact embedded root systems.

Classification requires an actual root-space decomposition in the parent's
Cartan basis, closure, and a Cartan-matrix isomorphism. Dimensions alone never
determine a reported Lie-algebra type. A conjugated or nonregular subalgebra
is left unclassified by this deliberately limited helper.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import combinations

from physics_core.lie import LieGroup, ResourceLimit, cartan
from .stabilizer import _LinearSpan
from physics_core.tensors import decode_exact


def _inner(algebra, left, right):
    return sum(Fraction(left[i]*right[j]*algebra.cartan[i][j]*algebra.d_scaled[j])
               for i in range(algebra.rank) for j in range(algebra.rank))


def _rank(rows, max_entries):
    span = _LinearSpan(max_entries)
    for row in rows:
        span.add({i: Fraction(value) for i, value in enumerate(row) if value})
    return len(span.pivots)


def _isomorphism(source, target, budget):
    """Find a permutation proving equality of the two directed Cartan matrices."""
    n = len(source)
    signatures = lambda matrix: [tuple(sorted((matrix[i][j], matrix[j][i])
                                              for j in range(n) if j != i)) for i in range(n)]
    first, second = signatures(source), signatures(target)
    domains = [[j for j in range(n) if first[i] == second[j]] for i in range(n)]
    if any(not row for row in domains):
        return None
    assigned, used = {}, set()

    def search():
        if len(assigned) == n:
            return [assigned[i] for i in range(n)]
        remaining = [i for i in range(n) if i not in assigned]
        vertex = min(remaining, key=lambda i: (sum(j not in used for j in domains[i]),
                                               -sum(source[i][k] != 0 for k in assigned), i))
        for candidate in domains[vertex]:
            budget[0] -= 1
            if budget[0] < 0:
                raise ResourceLimit('Stabilizer Cartan isomorphism exceeds the classification budget.')
            if candidate in used or any(source[vertex][i] != target[candidate][j]
                                         or source[i][vertex] != target[j][candidate]
                                         for i, j in assigned.items()):
                continue
            assigned[vertex] = candidate
            used.add(candidate)
            result = search()
            if result is not None:
                return result
            used.remove(candidate)
            del assigned[vertex]
        return None

    return search()


def _families(rank, positive_count):
    if positive_count == rank*(rank+1)//2:
        yield 'A'
    if rank >= 2 and positive_count == rank*rank:
        yield 'B'
        yield 'C'
    if rank >= 4 and positive_count == rank*(rank-1):
        yield 'D'
    if (rank, positive_count) in {(6, 36), (7, 63), (8, 120)}:
        yield 'E'
    if (rank, positive_count) == (4, 24):
        yield 'F'
    if (rank, positive_count) == (2, 6):
        yield 'G'


def _display(family, rank):
    if family == 'A': return f'su({rank+1})'
    if family == 'B': return f'so({2*rank+1})'
    if family == 'C': return f'sp({2*rank})'
    if family == 'D': return f'so({2*rank})'
    return f'{family.lower()}{rank}'


def identify_regular_stabilizer(parent, basis, *, max_entries=2_000_000):
    """Return verified simple factors and the central abelian dimension.

    ``parent`` is a :class:`stabilizer.ContinuousParent`; each basis vector
    is a sparse map from parent compact-generator index to an exact real
    coefficient. The input must be linearly independent. Unsupported relative
    Cartan orientations return ``status='unclassified'``, never a guessed type.
    """
    if type(max_entries) is not int or max_entries < 1:
        raise ValueError('max_entries must be a positive integer.')
    basis = [{index: decode_exact(value) for index, value in row.items()} for row in basis]
    dimension = len(basis)
    base = {'dimension': dimension, 'regular_basis_verified': False,
            'simple_factors': [], 'abelian_dimension': None,
            'scope': 'Compact Lie algebra in an explicitly verified regular parent Cartan orientation; global group quotients are not determined.'}

    def unclassified(reason):
        return dict(base, status='unclassified', label=f'unclassified algebra (dimension {dimension})',
                    diagnostics=[reason])

    if parent.omitted_factors:
        return unclassified('The parent continuous algebra is incomplete.')
    span = _LinearSpan(max_entries)
    count = len(parent.generators)
    for row in basis:
        if any(type(index) is not int or not 0 <= index < count for index in row):
            raise ValueError('A stabilizer vector contains an invalid parent-generator index.')
        if any(value != value.conjugate() for value in row.values()):
            raise ValueError('Compact stabilizer coefficients must be real.')
        if not span.add(row):
            raise ValueError('The stabilizer basis must be linearly independent.')
    positions = {(row['factor'], row['name']): i for i, row in enumerate(parent.generators)}
    cartan_positions = {i for i, row in enumerate(parent.generators)
                        if row['name'] == 'Q' or row['name'].startswith('K')}
    reconstructed = _LinearSpan(max_entries)
    for row in basis:
        projected = {i: value for i, value in row.items() if i in cartan_positions}
        if span.reduce(projected)[0]:
            return unclassified('Cartan and root components cannot be separated inside the stabilizer span.')
        reconstructed.add(projected)
    cartan_dimension = len(reconstructed.pivots)
    selected_by_parent = []
    for identifier, (_, group, indices) in parent.factors.items():
        if group['kind'] != 'lie':
            continue
        algebra = LieGroup(group['family'], group['rank'])
        selected = []
        root_order = parent._bases[identifier].positive_roots
        for index, root in enumerate(root_order):
            real = positions[identifier, f'R{index}']
            imaginary = positions[identifier, f'I{index}']
            first, second = {real: Fraction(1)}, {imaginary: Fraction(1)}
            included = not span.reduce(first)[0], not span.reduce(second)[0]
            if included[0] != included[1]:
                return unclassified('A parent root pair is not present as a complete two-dimensional root plane.')
            if included[0]:
                if span.reduce(parent.bracket(first, second))[0]:
                    return unclassified('An included root plane lacks its bracket-generated coroot.')
                reconstructed.add(first)
                reconstructed.add(second)
                selected.append(tuple(root))
        if selected:
            selected_by_parent.append((identifier, group, algebra, selected))
    if len(reconstructed.pivots) != dimension:
        return unclassified('The stabilizer contains mixed root directions not spanned by complete parent root planes and Cartan vectors.')

    factors, semisimple_rank = [], 0
    budget = [max_entries]
    for identifier, group, algebra, selected in selected_by_parent:
        selected_set = set(selected)
        signed = selected_set | {tuple(-x for x in root) for root in selected_set}
        ambient = set(algebra.positive_roots)
        ambient |= {tuple(-x for x in root) for root in ambient}
        for left, right in combinations(selected, 2):
            for sign in (-1, 1):
                budget[0] -= 1
                if budget[0] < 0:
                    raise ResourceLimit('Stabilizer root closure exceeds the classification budget.')
                combination = tuple(a+sign*b for a, b in zip(left, right))
                if combination in ambient and combination not in signed:
                    return unclassified('The selected parent root planes are not a closed root subsystem.')
        remaining = set(selected)
        components = []
        while remaining:
            connected = {min(remaining)}
            pending = list(connected)
            remaining -= connected
            while pending:
                root = pending.pop()
                linked = {other for other in remaining if _inner(algebra, root, other)}
                remaining -= linked
                connected |= linked
                pending.extend(sorted(linked))
            components.append(sorted(connected))
        for component in components:
            subset = set(component)
            simple = [root for root in component if not any(
                tuple(a-b for a, b in zip(root, first)) in subset for first in component if first != root)]
            rank = _rank(component, max_entries)
            if len(simple) != rank:
                return unclassified('The positive root subsystem does not yield an independent simple-root system.')
            matrix = []
            for left in simple:
                row = []
                for right in simple:
                    value = 2*_inner(algebra, left, right)/_inner(algebra, right, right)
                    if value.denominator != 1:
                        return unclassified('The restricted root system is not crystallographic in the claimed Cartan basis.')
                    row.append(value.numerator)
                matrix.append(row)
            identified = None
            for family in _families(rank, len(component)):
                canonical = cartan(family, rank)
                permutation = _isomorphism(matrix, canonical, budget)
                if permutation is not None:
                    identified = family, permutation
                    break
            if identified is None:
                return unclassified('The exact simple-root Cartan matrix has no supported irreducible type.')
            family, permutation = identified
            semisimple_rank += rank
            record = {'parent_factor': identifier, 'role': group['role'], 'family': family, 'rank': rank,
                      'dimension': rank+2*len(component), 'positive_root_count': len(component),
                      'simple_roots': [list(root) for root in simple], 'cartan_matrix': matrix,
                      'canonical_node_permutation': permutation, 'display_name': _display(family, rank)}
            if family == 'B' and rank == 2:
                record['isomorphic_aliases'] = ['C2', 'sp(4)']
            factors.append(record)
    abelian = cartan_dimension-semisimple_rank
    if abelian < 0 or sum(row['dimension'] for row in factors)+abelian != dimension:
        return unclassified('Root and Cartan dimensions do not reconstruct the stabilizer algebra.')
    factors.sort(key=lambda row: (row['parent_factor'], row['family'], row['rank']))
    pieces = [row['display_name'] for row in factors]
    if abelian:
        pieces.append('u(1)' if abelian == 1 else f'u(1)^{abelian}')
    return dict(base, status='complete', regular_basis_verified=True, simple_factors=factors,
                abelian_dimension=abelian, cartan_dimension=cartan_dimension,
                label=' + '.join(pieces) if pieces else 'trivial Lie algebra', diagnostics=[])
