# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Search exact scalar directions for an embedded continuous residual algebra."""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import prod
from random import Random

from physics_core.finite import Cyclotomic
from physics_core.lie import ResourceLimit
from physics_core.tensors import TensorResourceLimit, _eliminate, _rref, decode_exact, encode_exact


def _add(row, index, value):
    total = row.get(index, 0) + value
    if total:
        row[index] = total
    else:
        row.pop(index, None)


def _target_basis(parent, target, max_entries):
    ambient = {(entry['factor'], entry['name']): i for i, entry in enumerate(parent.generators)}
    selected = set(target.get('preserve_factors', ()))
    unknown = selected - {factor for factor, _ in ambient}
    if unknown:
        raise ValueError(f"Target preserves unknown or noncontinuous factors: {', '.join(sorted(unknown))}.")
    rows = [{index: Fraction(1)} for (factor, _), index in ambient.items() if factor in selected]
    for generator in target['generators']:
        row = {}
        for term in generator['coefficients']:
            key = (term['factor'], term['generator'])
            if key not in ambient:
                raise ValueError(f"Unknown parent generator {key[0]}.{key[1]} in the target embedding.")
            index = ambient[key]
            if index in row:
                raise ValueError(f"Duplicate coefficient for target generator {key[0]}.{key[1]}.")
            coefficient = decode_exact(term['coefficient'])
            if coefficient != coefficient.conjugate():
                raise ValueError("Compact target generators require real embedding coefficients.")
            row[index] = coefficient
        row = {index: value for index, value in row.items() if value}
        if not row:
            raise ValueError("Target generators must be nonzero.")
        rows.append(row)
    pivots = _rref(rows, max_entries)
    basis = list(pivots.values())
    for right, second in enumerate(basis):
        for first in basis[:right]:
            bracket = parent.bracket(first, second)
            for pivot, row in pivots.items():
                if pivot in bracket:
                    _eliminate(bracket, row, bracket[pivot])
            if bracket:
                raise ValueError("Supplied target span is not closed under the compact Lie bracket.")
    return basis


def _insert_complex_rows(equations, rows, real_equations, entry_count, max_entries):
    for row in rows:
        for real_row in real_equations(row):
            entry_count += len(real_row)
            if entry_count > max_entries:
                raise ResourceLimit(f"Target fixed-direction equations exceed {max_entries} exact entries.")
            equations.append(real_row)
    return entry_count


def _fixed_vectors(parent, field, basis, dimensions, reality, max_entries):
    from .stabilizer import real_equations, real_nullspace

    size = prod(dimensions)
    if 2 * size > max_entries:
        raise ResourceLimit(f"Target fixed space for {field} has {2*size} real coordinates, above {max_entries}.")
    imaginary = Cyclotomic.root(4, 1)
    strides = tuple(prod(dimensions[i+1:]) for i in range(len(dimensions)))
    actions = parent.field_actions(field)
    equations, entry_count = [], 0
    active = {index for generator in basis for index in generator} & actions.keys()
    action_entries = {index: tuple((output, source, value) for output, row in enumerate(actions[index][1])
                                   for source, value in enumerate(row) if value)
                      for index in active}
    for generator in basis:
        rows = defaultdict(dict)
        work = 0
        for index, coefficient in generator.items():
            if index not in actions:
                continue
            slot, _ = actions[index]
            dimension, stride = dimensions[slot], strides[slot]
            work += 2 * len(action_entries[index]) * (size // dimension)
            if work > max_entries:
                raise ResourceLimit(f"Target generator action on {field} exceeds {max_entries} entries.")
            for output, source, entry in action_entries[index]:
                value = coefficient * entry
                for outer in range(size // (dimension*stride)):
                    base = outer * dimension * stride
                    for inner in range(stride):
                        row = rows[base + output*stride + inner]
                        column = base + source*stride + inner
                        _add(row, column, value)
                        _add(row, size + column, imaginary*value)
        entry_count = _insert_complex_rows(equations, rows.values(), real_equations, entry_count, max_entries)
    if reality is not None:
        actions_by_slot = [[(i, j, exact) for i, row in enumerate(matrix) for j, value in enumerate(row)
                            if (exact := decode_exact(value))] for matrix in reality]
        estimate = 4*size + 4*prod(map(len, actions_by_slot))
        if estimate > max_entries:
            raise ResourceLimit(f"Exact reality equations for {field} need up to {estimate} entries, above {max_entries}.")
        rows = [{i: Fraction(1), size + i: -imaginary} for i in range(size)]
        for entries in product(*actions_by_slot):
            output = sum(i * stride for (i, _, _), stride in zip(entries, strides))
            source = sum(j * stride for (_, j, _), stride in zip(entries, strides))
            value = prod(entry for _, _, entry in entries)
            _add(rows[output], source, -value)
            _add(rows[output], size + source, -imaginary*value)
        _insert_complex_rows(equations, rows, real_equations, entry_count, max_entries)
    real_basis = real_nullspace(equations, 2*size, max_entries=max_entries)
    vectors = []
    for vector in real_basis:
        direction = {}
        for position, value in vector.items():
            _add(direction, position % size, value if position < size else imaginary*value)
        vectors.append(direction)
    return vectors, strides


def _sample_vevs(blocks, attempt, rng, max_entries):
    vevs, work = {}, 0
    for name, flavours, dimensions, strides, vectors in blocks:
        if flavours > max_entries:
            raise ResourceLimit(f"Candidate VEVs exceed {max_entries} allowed flavour entries.")
        for flavour in range(flavours):
            if attempt == 0:
                direction = vectors[flavour % len(vectors)]
                work += len(direction)
            else:
                weights = [1]*len(vectors) if attempt == 1 else [rng.randint(-3, 3) for _ in vectors]
                if not any(weights):
                    weights[0] = 1
                direction = {}
                for weight, vector in zip(weights, vectors):
                    if weight:
                        work += len(vector)
                        if work > max_entries:
                            raise ResourceLimit(f"Candidate VEV assembly exceeds {max_entries} exact entries.")
                        for index, value in vector.items():
                            _add(direction, index, weight * value)
            if work > max_entries:
                raise ResourceLimit(f"Candidate VEV assembly exceeds {max_entries} exact entries.")
            for index, value in direction.items():
                indices = tuple((index // stride) % dim for stride, dim in zip(strides, dimensions))
                vevs[(name, flavour, 0, 0, *indices)] = {(f'v_{name}_{flavour}',): value}
    return vevs


def search_target_vev(report, target, *, max_entries=2_000_000, max_rep_dimension=128,
                      max_gauge_generators=128, max_candidates=32):
    """Find and verify one exact VEV attaining the supplied continuous span.

    The returned VEV lies in a real fixed subspace for every target generator.
    Candidate verification requires equality with the actual stabilizer dimension.
    Failure of the bounded direction search is recorded as inconclusive.
    """
    from .stabilizer import ContinuousParent, _vev_equations, real_nullspace

    if type(max_candidates) is not int or max_candidates < 1:
        raise ValueError("max_candidates must be a positive integer.")
    if type(max_entries) is not int or max_entries < 1:
        raise ValueError("max_entries must be a positive integer.")
    options = dict(max_rep_dimension=max_rep_dimension, max_gauge_generators=max_gauge_generators)
    try:
        parent = ContinuousParent(report, **options)
        if parent.omitted_factors:
            return {'status': 'partial', 'diagnostics': parent.omitted_factors,
                    'reason': 'Exact target verification requires all parent continuous factors.'}
        basis = _target_basis(parent, target, max_entries)
        compiled = {entry['field']: entry for entry in report['field_basis']}
        model_fields = {entry['id']: entry for entry in report['structured_input']['fields']}
        blocks, fixed_spaces = [], []
        for name in target['fields']:
            source = model_fields.get(name)
            if source is None or list(source['lorentz']) != ['0', '0']:
                raise ValueError(f"Target VEV field {name} must be a declared Lorentz scalar.")
            if name not in compiled:
                raise ResourceLimit(f"Target VEV field {name} lacks a compiled component basis.")
            field = compiled[name]
            dimensions = tuple(factor['dimension'] for factor in field['internal_factors'])
            vectors, strides = _fixed_vectors(parent, name, basis, dimensions, field['reality_factors'], max_entries)
            fixed_spaces.append({'field': name, 'real_dimension_per_flavour': len(vectors)})
            if vectors:
                blocks.append((name, field['flavours'], dimensions, strides, vectors))
    except (ResourceLimit, TensorResourceLimit) as error:
        return {'status': 'partial', 'reason': str(error)}
    embedding = [{'coefficients': [{'factor': parent.generators[index]['factor'],
                                    'generator': parent.generators[index]['name'],
                                    'coefficient': encode_exact(value)}
                                   for index, value in sorted(vector.items())]} for vector in basis]
    metadata = {'dimension': len(basis), 'fixed_spaces': fixed_spaces, 'embedding': embedding}
    if not blocks:
        return dict(metadata, status='no_fixed_direction', candidates_tested=0,
                    reason='No allowed scalar has a nonzero direction fixed by the target.')
    rng = Random(0)
    best = None
    seen = set()
    for attempt in range(max_candidates):
        try:
            vevs = _sample_vevs(blocks, attempt, rng, max_entries)
        except ResourceLimit as error:
            return dict(metadata, status='partial', candidates_tested=len(seen), reason=str(error))
        signature = tuple((key, next(iter(value.values()))) for key, value in sorted(vevs.items()))
        if signature in seen:
            continue
        seen.add(signature)
        try:
            equations = _vev_equations(parent, vevs, max_entries)
            residual = real_nullspace(equations, len(parent.generators), max_entries=max_entries)
        except (ResourceLimit, TensorResourceLimit) as error:
            return dict(metadata, status='partial', candidates_tested=len(seen),
                        reason='The candidate stabilizer calculation reached a resource limit.',
                        diagnostics=[str(error)])
        dimension = len(residual)
        if any(sum(value * vector.get(index, 0) for index, value in row.items())
               for row in equations for vector in basis) or dimension < len(basis):
            raise ArithmeticError("The candidate stabilizer lost a prescribed fixed generator.")
        if dimension == len(basis):
            return dict(metadata, status='found', candidates_tested=len(seen), vevs=vevs)
        best = dimension if best is None else min(best, dimension)
    return dict(metadata, status='inconclusive', candidates_tested=len(seen), best_dimension=best,
                reason='All tested directions had a larger continuous stabilizer than the target.')
