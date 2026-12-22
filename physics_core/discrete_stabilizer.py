# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact finite stabilizer of scalar backgrounds in the original group basis."""

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import lcm, prod

from .finite import Cyclotomic, FiniteGroup
from .lie import ResourceLimit
from .tensors import decode_exact, encode_exact


def _finite_words(group):
    finite = FiniteGroup(group['order'], group['catalog_id'], data_path=group.get('data_file'))
    payload = finite.record.get('Matrices')
    if not payload or len(payload) < 4:
        raise ValueError(f"Finite factor {group['id']} needs its catalogue generator words.")
    words = tuple(tuple(word) for word in payload[3])
    if len(words) != group['order'] or len(set(words)) != len(words) or () not in words:
        raise ValueError(f"Invalid catalogue generator words for finite factor {group['id']}.")
    return words


def _generator_columns(matrices):
    return tuple(tuple(tuple((row, decode_exact(value)) for row, value in enumerate(column)
                             if value != 0)
                       for column in zip(*matrix))
                 for matrix in matrices)


def _conductor(values):
    return lcm(*(value.order for value in values if isinstance(value, Cyclotomic)))


def _apply_axis(vector, axis, columns, spend):
    result = {}
    for component, coefficient in vector.items():
        entries = columns[component[axis]]
        spend(len(entries))
        for index, entry in entries:
            target = (*component[:axis], index, *component[axis + 1:])
            value = result.get(target, 0) + entry * coefficient
            if value:
                result[target] = value
            else:
                result.pop(target, None)
    return result


def discrete_stabilizer(compiled, vevs, *, max_elements=4096, max_operations=1_000_000,
                        max_conductor=2048, continuous_fixes_vevs=False):
    """Intersect the vacuum stabilizer with the declared finite product.

    A component key is ``(field, flavour, left, right, *internal_slots)``.
    Its VEV is a mapping from independent amplitude monomials to exact
    coefficients. Testing each coefficient vector preserves the background
    for generic independent amplitudes. Catalogue elements are specified by
    their words in the compiled ordered generators.
    """
    for name, value in (('max_elements', max_elements), ('max_operations', max_operations),
                        ('max_conductor', max_conductor)):
        if type(value) is not int or value < 1:
            raise ValueError(f'{name} must be a positive integer.')

    model = compiled['structured_input']
    finite_factors = [(slot, group) for slot, group in enumerate(model['groups'])
                      if group['kind'] in ('finite', 'cyclic')]
    parent_order = prod(group['order'] for _, group in finite_factors)
    if parent_order > max_elements:
        raise ResourceLimit(f'The finite product has {parent_order} elements, above max_elements={max_elements}.')

    words = [_finite_words(group) if group['kind'] == 'finite' else None
             for _, group in finite_factors]
    identity = tuple(word_list.index(()) if word_list is not None else 0 for word_list in words)
    group_ids = [group['id'] for _, group in finite_factors]
    basis = {record['field']: record for record in compiled['field_basis']}
    fields = {field['id']: field for field in model['fields']}
    vectors = defaultdict(dict)
    for component, polynomial in vevs.items():
        for amplitudes, coefficient in polynomial.items():
            if coefficient:
                vectors[component[0], amplitudes][component[1:]] = decode_exact(coefficient)

    operations = 0

    def spend(count):
        nonlocal operations
        operations += count
        if operations > max_operations:
            raise ResourceLimit(f'Finite stabilizer exceeded max_operations={max_operations}.')

    # A finite action changes only its internal index. Flavour, Lorentz and
    # the remaining group indices are spectators, so no Kronecker matrix is needed.
    plans = {}
    for field, _ in vectors:
        if field in plans:
            continue
        plan = []
        for index, (slot, group) in enumerate(finite_factors):
            representation = fields[field]['representations'][group['id']]
            if group['kind'] == 'cyclic':
                if representation:
                    plan.append((index, slot + 3, Fraction(representation, group['order']), 1))
                continue
            matrices = basis[field]['internal_factors'][slot]['generators']
            columns = _generator_columns(matrices)
            if any(type(generator) is not int or not 1 <= generator <= len(columns)
                   for word in words[index] for generator in word):
                raise ValueError(f"Unrecognized generator in catalogue words for {group['id']}.")
            conductor = _conductor(value for matrix in columns for column in matrix for _, value in column)
            plan.append((index, slot + 3, columns, conductor))
        plans[field] = plan

    def preserves(element, field, initial):
        spend(1)
        phase_turns = Fraction(0)
        matrix_steps = []
        conductor = _conductor(initial.values())
        for index, axis, action, matrix_conductor in plans[field]:
            if element[index] == identity[index]:
                continue
            if isinstance(action, Fraction):
                phase_turns += element[index] * action
            else:
                conductor = lcm(conductor, matrix_conductor)
                # A word [a,b] denotes R(a)R(b), acting on vectors right to left.
                matrix_steps.extend((axis, action[generator - 1])
                                    for generator in reversed(words[index][element[index]]))
        phase_turns %= 1
        if not matrix_steps:
            return not phase_turns
        conductor = lcm(conductor, phase_turns.denominator)
        if conductor > max_conductor:
            raise ResourceLimit(f'Finite stabilizer needs cyclotomic conductor {conductor}, above {max_conductor}.')
        vector = initial
        for axis, columns in matrix_steps:
            vector = _apply_axis(vector, axis, columns, spend)
        if phase_turns:
            phase = Cyclotomic.root(phase_turns.denominator, -phase_turns.numerator)
            spend(len(initial))
            return vector == {component: phase * value for component, value in initial.items()}
        return vector == initial

    elements = []
    for element in product(*(range(group['order']) for _, group in finite_factors)):
        if all(preserves(element, field, vector) for (field, _), vector in vectors.items()):
            elements.append(element)
    order = len(elements)
    if not order or parent_order % order:
        raise ArithmeticError('Finite stabilizer order is inconsistent with the parent product.')

    factor_records = []
    for pos, (_, group) in enumerate(finite_factors):
        projections = sorted({element[pos] for element in elements})
        intersection = sorted({element[pos] for element in elements
                               if all(other == identity[i] for i, other in enumerate(element) if i != pos)})
        record = {'id': group['id'], 'kind': group['kind'], 'role': group['role'],
                  'parent_order': group['order'], 'projection_elements': projections,
                  'intersection_elements': intersection, 'intersection_order': len(intersection),
                  'identity': identity[pos]}
        if words[pos] is not None:
            record.update(catalog_id=group['catalog_id'],
                          generator_words={str(index): list(words[pos][index]) for index in projections})
        else:
            record['intersection_generator_power'] = group['order'] // len(intersection)
        factor_records.append(record)

    continuous = any(group['kind'] in ('lie', 'u1') for group in model['groups'])
    if not continuous or not finite_factors:
        mixed = 'not_applicable'
    elif continuous_fixes_vevs or order == parent_order:
        mixed = 'direct_product'
    else:
        mixed = 'not_determined'
    return {
        'status': 'complete', 'order': order, 'parent_order': parent_order,
        'is_full_parent': order == parent_order,
        'scope': 'The subgroup fixing the VEV within the specified finite and cyclic factors.',
        'mixed_compensations': mixed,
        'embedding': {'factor_order': group_ids, 'identity': list(identity),
                      'elements': [list(element) for element in elements],
                      'indexing': 'Cyclic entries are powers of the generator. Finite entries are zero-based catalogue positions. Generator words use one-based generator labels.'},
        'factors': factor_records,
    }


def _smith_kernel(rows, dimension, max_operations):
    """Return the nonzero Smith diagonal and the column change of basis."""
    operations = len(rows) * dimension + dimension ** 2
    if operations > max_operations:
        raise ResourceLimit('Abelian lattice input and basis exceed max_operations.')
    matrix = [list(row) for row in rows]
    basis = [[int(i == j) for j in range(dimension)] for i in range(dimension)]
    row_count = len(rows)
    diagonal = []

    def spend(count):
        nonlocal operations
        operations += count
        if operations > max_operations:
            raise ResourceLimit(f'Abelian Smith reduction exceeded max_operations={max_operations}.')

    def row_add(target, source, coefficient):
        spend(dimension)
        matrix[target] = [a + coefficient * b for a, b in zip(matrix[target], matrix[source])]

    def col_add(target, source, coefficient):
        spend(row_count + dimension)
        for row in matrix + basis:
            row[target] += coefficient * row[source]

    def swap_columns(left, right):
        if left != right:
            spend(row_count + dimension)
            for row in matrix + basis:
                row[left], row[right] = row[right], row[left]

    for pivot in range(min(row_count, dimension)):
        spend((row_count - pivot) * (dimension - pivot))
        location = next(((i, j) for i in range(pivot, row_count) for j in range(pivot, dimension)
                         if matrix[i][j]), None)
        if location is None:
            break
        i, j = location
        matrix[pivot], matrix[i] = matrix[i], matrix[pivot]
        swap_columns(pivot, j)
        while True:
            spend(row_count + dimension)
            value = matrix[pivot][pivot]
            i = next((i for i in range(pivot + 1, row_count) if matrix[i][pivot]), None)
            if i is not None:
                row_add(i, pivot, -(matrix[i][pivot] // value))
                if matrix[i][pivot]:
                    matrix[pivot], matrix[i] = matrix[i], matrix[pivot]
                continue
            j = next((j for j in range(pivot + 1, dimension) if matrix[pivot][j]), None)
            if j is not None:
                col_add(j, pivot, -(matrix[pivot][j] // value))
                if matrix[pivot][j]:
                    swap_columns(pivot, j)
                continue
            # Once the pivot row and column are cleared, divisibility of the
            # trailing block makes this the next Smith invariant.
            spend((row_count - pivot - 1) * (dimension - pivot - 1))
            offending_row = next((i for i in range(pivot + 1, row_count)
                                  if any(entry % value for entry in matrix[i][pivot + 1:])), None)
            if offending_row is None:
                diagonal.append(abs(value))
                break
            row_add(pivot, offending_row, 1)
    return diagonal, list(zip(*basis))


def torus_stabilizer(compiled, vevs, *, max_operations=100_000):
    """Compute the exact pure-U(1) stabilizer, including finite remnants.

    Angles are measured in turns, with integer charges obtained by dividing
    by each factor's declared (or model-inferred) charge unit. Column basis
    transformations retain the embedding into the original angle coordinates.
    """
    if type(max_operations) is not int or max_operations < 1:
        raise ValueError('max_operations must be a positive integer.')
    model = compiled['structured_input']
    factors = [group for group in model['groups'] if group['kind'] == 'u1']
    units = [Fraction(group['charge_unit']) for group in factors]
    active_fields = {component[0] for component, coefficients in vevs.items() if any(coefficients.values())}
    constraints = []
    integer_rows = []
    for field in model['fields']:
        if field['id'] not in active_fields:
            continue
        charges = [Fraction(field['representations'][group['id']]) / unit
                   for group, unit in zip(factors, units)]
        if any(charge.denominator != 1 for charge in charges):
            raise ValueError(f"VEV field {field['id']} has a charge outside the U(1) lattice.")
        if any(charges):
            integer_charges = [charge.numerator for charge in charges]
            constraints.append({'field': field['id'], 'integer_charges': integer_charges})
            integer_rows.append(tuple(integer_charges))
    diagonal, basis = _smith_kernel(list(dict.fromkeys(integer_rows)), len(factors), max_operations)
    rank = len(diagonal)
    cyclic = [{'order': invariant, 'parent_turns': tuple(Fraction(entry, invariant) for entry in direction)}
              for invariant, direction in zip(diagonal, basis) if invariant > 1]
    return encode_exact({
        'status': 'complete',
        'scope': 'The stabilizer within the parent U(1) factors alone. Transformations involving other factors are outside this subgroup.',
        'parent_factors': [{'id': group['id'], 'role': group['role'], 'charge_unit': group['charge_unit']}
                           for group in factors],
        'constraints': constraints, 'smith_diagonal': diagonal,
        'connected_rank': len(factors) - rank,
        'component_group_order': prod(factor['order'] for factor in cyclic),
        'embedding': {
            'connected_generators': basis[rank:], 'cyclic_generators': cyclic,
            'coordinates': 'Parent angles in turns, ordered as parent_factors; each angle is periodic modulo 1.',
        },
    })
