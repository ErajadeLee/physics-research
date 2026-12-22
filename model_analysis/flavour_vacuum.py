# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact flavour stabilizers of specified scalar backgrounds, modulo gauge motion."""

from collections import defaultdict
from itertools import product
from math import prod

import sympy as sp

from .breaking import _scalar_slot
from .flavour_input import exact_scalar
from physics_core.lie import ResourceLimit
from .mass_common import exact, zero
from physics_core.schema import check_keys


def _check_reality(vector, basis, charge):
    # A real irrep can have complex component coordinates.  Apply the compiler's
    # conjugation map to the full direction, not separately to each coordinate.
    factors = basis['reality_factors']
    if factors is None:
        return
    transformed = defaultdict(lambda: sp.S.Zero)
    for indices, value in vector.items():
        columns = [tuple((i, c) for i, row in enumerate(matrix) if (c := exact(row[j])) != 0)
                   for j, matrix in zip(indices, factors)]
        charge(prod(map(len, columns)))
        for entries in product(*columns):
            target = tuple(index for index, _ in entries)
            transformed[target] += value * prod(c for _, c in entries)
    for key in vector.keys() | transformed.keys():
        if not zero(transformed[key] - sp.conjugate(vector.get(key, 0))):
            raise ValueError(f"VEV violates the reality constraint of {basis['field']}.")


def _read_background(lagrangian, vevs, charge):
    if not isinstance(vevs, list):
        raise ValueError('vevs must be a list of scalar components.')
    fields = {f['id']: f for f in lagrangian['structured_input']['fields']}
    bases = {b['field']: b for b in lagrangian['field_basis']}
    directions = defaultdict(dict)
    records = []
    charge(len(vevs))
    for row in vevs:
        check_keys(row, {'field', 'flavour', 'indices', 'value'}, 'Flavour VEV')
        name = row.get('field')
        if not isinstance(name, str) or name not in fields:
            raise ValueError(f'Unknown VEV field {name!r}.')
        flavour = row.get('flavour', 0)
        dims = _scalar_slot(fields[name], bases.get(name), flavour)
        indices = row.get('indices', [0] * len(dims) if all(n == 1 for n in dims) else None)
        if (not isinstance(indices, list) or len(indices) != len(dims) or
                any(type(i) is not int or not 0 <= i < n for i, n in zip(indices, dims))):
            raise ValueError(f'VEV of {name} requires zero-based indices for internal dimensions {dims}.')
        if 'value' not in row:
            raise ValueError(f'VEV of {name} needs an exact value.')
        vector = directions[name, flavour]
        key = tuple(indices)
        if key in vector:
            raise ValueError(f'Duplicate VEV component of {name} flavour {flavour} at {indices}.')
        value = exact_scalar(row['value'])
        vector[key] = value
        records.append({'field': name, 'flavour': flavour, 'indices': indices, 'value': str(value)})
    for (name, _), vector in directions.items():
        _check_reality(vector, bases[name], charge)
    return directions, records


def _constraints(lagrangian, order, generators, directions, charge):
    """Columns are real parameters in compact gauge and then flavour bases."""
    kinetic = {k['field']: k['covariant_derivative'] for k in lagrangian['matter_kinetic']}
    gauge = [{'factor': field['factor'], 'generator': name}
             for field in lagrangian['gauge']['gauge_fields'] for name in field['basis']]
    columns = {(g['factor'], g['generator']): i for i, g in enumerate(gauge)}
    positions = {tuple(key): i for i, key in enumerate(order)}
    width = len(gauge) + len(generators)
    rows = defaultdict(lambda: defaultdict(lambda: sp.S.Zero))
    for (name, flavour), vector in directions.items():
        source = positions[name, flavour]
        for indices, value in vector.items():
            if zero(value):
                continue
            charge(len(order) * len(generators))
            for j, generator in enumerate(generators, start=len(gauge)):
                for dest in range(len(order)):
                    if generator[dest, source] != 0:
                        rows[dest, indices][j] += generator[dest, source] * value
            # These are compact anti-Hermitian generators, with no gauge coupling
            # factors. The same compensator must serve every VEV simultaneously.
            for term in kinetic[name]:
                slot = term['internal_slot']
                for label, matrix in term['actions'].items():
                    j = columns[term['factor'], label]
                    charge(len(matrix))
                    for i, row in enumerate(matrix):
                        c = exact(row[indices[slot]])
                        if c != 0:
                            target = (*indices[:slot], i, *indices[slot+1:])
                            rows[source, target][j] += c * value
    charge(2 * len(rows) * width)
    entries = {}
    for i, key in enumerate(sorted(rows)):
        for j, value in rows[key].items():
            for part, coefficient in enumerate(value.as_real_imag()):
                if not zero(coefficient):
                    entries[2*i + part, j] = sp.simplify(coefficient)
    return sp.SparseMatrix(2 * len(rows), width, entries), gauge


def _dependencies(matrix, skip=0):
    """Solve for each free column, ignoring pure gauge kernel parameters."""
    reduced, pivots = matrix.rref(iszerofunc=zero, simplify=sp.simplify)
    vectors = []
    for free in range(skip, matrix.cols):
        if free not in pivots:
            coeffs = [sp.S.Zero] * matrix.cols
            coeffs[free] = sp.S.One
            for i, pivot in enumerate(pivots):
                coeffs[pivot] = -reduced[i, free]
            vectors.append(coeffs)
    return pivots, vectors


def vacuum_generators(lagrangian, order, generators, vevs, *, max_entries=2_000_000):
    """Return surviving flavour representatives and explicit gauge compensators.

    Generators are already quotiented by shared gauge directions. The projected
    kernel of [G v | X v] is the desired subalgebra in that quotient. Separating
    ker(X v) first gives a basis with the directly invariant directions first.
    """
    if type(max_entries) is not int or max_entries < 1:
        raise ValueError('max_entries must be a positive integer.')
    if lagrangian.get('status') != 'complete':
        raise ResourceLimit('Flavour vacuum analysis requires the complete compiled action.')
    remaining = max_entries

    def charge(count):
        nonlocal remaining
        remaining -= count
        if remaining < 0:
            raise ResourceLimit(f'Flavour vacuum analysis exceeds max_entries={max_entries}.')

    directions, records = _read_background(lagrangian, vevs, charge)
    system, gauge = _constraints(lagrangian, order, generators, directions, charge)
    ng, nf = len(gauge), len(generators)
    charge(nf * (nf + ng + len(order)**2))
    independent, direct = _dependencies(system[:, ng:])
    # An independent flavour image basis removes all purely flavour kernel
    # combinations. Gauge columns pivot first, fixing redundant gauge freedom.
    joint = system.extract(range(system.rows), [*range(ng), *(ng+i for i in independent)])
    pivots, compensated = _dependencies(joint, skip=ng)
    coordinates = [([sp.S.Zero]*ng, vector) for vector in direct]
    for vector in compensated:
        coeffs = [sp.S.Zero]*nf
        for i, value in zip(independent, vector[ng:]):
            coeffs[i] = value
        coordinates.append((vector[:ng], coeffs))
    survivors, witnesses = [], []
    for gauge_coords, action_coords in coordinates:
        residual = system * sp.Matrix(gauge_coords + action_coords)
        if not all(zero(x) for x in residual):
            raise ArithmeticError('Failed to verify a compensated flavour generator.')
        generator = sum((c*g for c, g in zip(action_coords, generators) if c != 0), sp.zeros(len(order)))
        survivors.append(generator)
        witnesses.append({'action_coordinates': list(map(str, action_coords)),
                          'gauge_coordinates': list(map(str, gauge_coords)),
                          'needs_compensation': any(not zero(x) for x in gauge_coords)})
    return survivors, {
        'convention': 'X v + T v = 0 for one common real gauge combination T. Direct invariance refers '
                      'to the chosen flavour representatives. All unspecified components vanish. '
                      'The supplied background is not tested for stationarity or minimality.',
        'vevs': records, 'gauge_basis': gauge, 'gauge_dimension': ng,
        'unbroken_gauge_dimension': ng - sum(p < ng for p in pivots),
        'direct_dimension': len(direct), 'compensated_dimension': len(compensated),
        'witnesses': witnesses,
    }
