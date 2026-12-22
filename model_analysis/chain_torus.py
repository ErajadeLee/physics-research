# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Certify pure-U(1) remnants inside the connected target Cartan torus.

The test uses exact integer column-lattice indices, not the projection of a
non-Cartan generator. Coroot periods are valid for every compact global form;
an unsuccessful test can remain unresolved for a nontrivial central quotient.
"""

from __future__ import annotations

from fractions import Fraction
from math import lcm, prod

from physics_core.discrete_stabilizer import _smith_kernel
from physics_core.lie import ResourceLimit
from .stabilizer import real_nullspace, _LinearSpan
from physics_core.tensors import decode_rational, encode_exact


def _is_cartan(row, groups):
    group = groups[row['factor']]
    name = row['name']
    return ((group['kind'] == 'u1' and name == 'Q') or
            (group['kind'] == 'lie' and name.startswith('K') and name[1:].isdigit()
             and 0 <= int(name[1:]) < group['rank']))


def _known_coroot_lattice(groups):
    """When true, the stated forms have exactly the usual coroot periods."""
    for group in groups.values():
        if group['kind'] != 'lie':
            continue
        if group.get('center_quotient_order', 1) != 1:
            return False
        form = group.get('global_form')
        if form is None:
            return False
        if form != 'simply_connected' and not form.startswith(('SU(', 'Spin(', 'Sp(')):
            return False
    return True


def check_torus_remnants(parent, target_basis, torus, *, max_entries=2_000_000):
    """Return ``(certified, details)`` for every known pure-torus cyclic remnant.

    Parent K_j coordinates have period 1 in turns; parent Q has period
    1/charge_unit. For a representative e and the target Cartan span W, the
    question is e in W + L. An annihilator A of W reduces this to A e in the
    column lattice A L. After exact row scaling, equality of the Smith-index
    products of B and [B|b] proves membership, because the latter contains the
    former and both have full row rank.

    A successful result is a sufficient certificate even if larger parent
    quotient lattices have not been classified. Failure is not a proof about
    arbitrary disconnected components or an arbitrary conjugated embedding.
    """
    if type(max_entries) is not int or max_entries < 1:
        raise ValueError('max_entries must be a positive integer.')
    if not isinstance(torus, dict) or torus.get('status') != 'complete':
        return False, {'status': 'unresolved', 'reason': 'The pure-torus stabilizer was not completely computed.'}
    groups = {name: group for name, (_, group, _) in parent.factors.items()}
    parent_u1 = [group for group in groups.values() if group['kind'] == 'u1']
    described = torus.get('parent_factors')
    if not isinstance(described, list) or [row.get('id') for row in described] != [group['id'] for group in parent_u1]:
        raise ValueError('Torus remnant coordinates do not match the parent U(1) factors.')
    for source, group in zip(described, parent_u1):
        if decode_rational(source.get('charge_unit')) != Fraction(group['charge_unit']):
            raise ValueError('Torus remnant charge units disagree with the parent model.')
    cyclic = torus.get('embedding', {}).get('cyclic_generators', [])
    if not isinstance(cyclic, list) or any(not isinstance(row, dict) for row in cyclic):
        raise ValueError('Pure-torus cyclic generators must be a list.')
    if torus.get('component_group_order') != prod(row.get('order', 0) for row in cyclic):
        raise ValueError('Pure-torus component order disagrees with its cyclic generators.')
    if not cyclic:
        return True, {'status': 'verified', 'generators': [], 'reason': 'No disconnected pure-U(1) remnant.'}
    if parent.omitted_factors:
        return False, {'status': 'unresolved', 'reason': 'Some parent continuous factors were not compiled.'}
    cartan_indices = [i for i, row in enumerate(parent.generators) if _is_cartan(row, groups)]
    cartan_position = {i: j for j, i in enumerate(cartan_indices)}
    rank = len(cartan_indices)
    if rank*max(rank, len(target_basis)) > max_entries:
        raise ResourceLimit('Torus intersection matrices exceed max_entries.')
    rows = []
    noncartan_constraints = {}
    for column, vector in enumerate(target_basis):
        if not isinstance(vector, dict):
            raise ValueError('Target Lie generators must be sparse parent-coordinate rows.')
        row = {}
        for index, value in vector.items():
            if type(index) is not int or not 0 <= index < len(parent.generators):
                raise ValueError('Target Lie generator index is outside the parent basis.')
            try:
                coefficient = decode_rational(value)
            except ValueError:
                return False, {'status': 'unresolved', 'reason': 'Torus membership needs a rational compact-generator embedding.'}
            if not coefficient:
                continue
            row[index] = coefficient
            if index not in cartan_position:
                noncartan_constraints.setdefault(index, {})[column] = coefficient
        rows.append(row)
    # Intersect the full target span with the parent Cartan. A projection would
    # incorrectly retain the Q component of, for example, Q+R0.
    combinations = real_nullspace(list(noncartan_constraints.values()), len(rows), max_entries=max_entries)
    cartan_span = _LinearSpan(max_entries)
    for combination in combinations:
        vector = {j: sum(coefficient*rows[i].get(index, 0) for i, coefficient in combination.items())
                  for index, j in cartan_position.items()}
        cartan_span.add({j: value for j, value in vector.items() if value})
    basis = [row for _, row, _ in cartan_span.pivots]
    annihilator = real_nullspace(basis, rank, max_entries=max_entries)
    axes = [parent.generators[index] for index in cartan_indices]
    periods = [Fraction(1, 1) if groups[row['factor']]['kind'] == 'lie'
               else 1/Fraction(groups[row['factor']]['charge_unit']) for row in axes]
    u1_positions = {row['factor']: j for j, row in enumerate(axes) if groups[row['factor']]['kind'] == 'u1'}
    checks = []
    for entry in cyclic:
        order, turns = entry.get('order'), entry.get('parent_turns')
        if type(order) is not int or order < 2 or not isinstance(turns, (list, tuple)) or len(turns) != len(parent_u1):
            raise ValueError('A cyclic pure-torus remnant needs its order and one exact turn per parent U(1).')
        turns = [decode_rational(value) % 1 for value in turns]
        if lcm(*(value.denominator for value in turns)) != order:
            raise ValueError('A cyclic pure-torus remnant has an inconsistent declared order.')
        representative = [Fraction(0)]*rank
        for group, value in zip(parent_u1, turns):
            representative[u1_positions[group['id']]] = value/Fraction(group['charge_unit'])
        lattice, augmented = [], []
        for relation in annihilator:
            row = [relation.get(j, 0)*periods[j] for j in range(rank)]
            rhs = sum(relation.get(j, 0)*representative[j] for j in range(rank))
            denominator = lcm(*(Fraction(value).denominator for value in (*row, rhs)))
            integers = [int(value*denominator) for value in row]
            lattice.append(integers)
            augmented.append([*integers, int(rhs*denominator)])
        if not annihilator:
            diagonal, enlarged = [], []
            contained = True
        else:
            diagonal, _ = _smith_kernel(lattice, rank, max_entries)
            enlarged, _ = _smith_kernel(augmented, rank+1, max_entries)
            if len(diagonal) != len(annihilator) or len(enlarged) != len(annihilator):
                raise ArithmeticError('Torus annihilator lattice unexpectedly lost full row rank.')
            contained = prod(diagonal) == prod(enlarged)
        checks.append({'order': order, 'parent_turns': encode_exact(turns),
                       'in_connected_target_cartan': contained,
                       'lattice_full_row_rank': True,
                       'lattice_index': prod(diagonal), 'augmented_lattice_index': prod(enlarged)})
    verified = all(row['in_connected_target_cartan'] for row in checks)
    exact_lattice = _known_coroot_lattice(groups)
    return verified, {'status': 'verified' if verified else 'additional_remnant' if exact_lattice else 'unresolved',
                      'reason': ('Every pure-torus cyclic generator lies in the connected target Cartan torus.' if verified else
                                 'At least one pure-torus generator is not certified inside the connected target; larger global-quotient lattices may require a separate check.'),
                      'generators': checks, 'ambient_cartan_rank': rank, 'target_cartan_rank': len(basis),
                      'annihilator_rank': len(annihilator), 'lattice_full_row_rank': True,
                      'parent_coroot_lattice_is_full': exact_lattice,
                      'scope': 'Sufficient exact connected-torus membership using parent coroot periods and the declared U(1) charge lattice; no classification of other disconnected remnants.'}
