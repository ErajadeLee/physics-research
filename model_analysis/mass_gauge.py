# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Gauge-boson mass and kinetic matrices at an explicitly shifted background.

The matrices retain the compiler's compact, generally non-orthonormal gauge
basis.  The physical squared masses are generalized eigenvalues of (M2, K),
not eigenvalues of M2 alone.
"""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction

from physics_core.lie import ResourceLimit
from physics_core.tensors import decode_exact


def gauge_mass_data(report, *, symbols=None, max_entries=2_000_000):
    """Return exact SymPy kinetic and mass matrices from a ``break`` report.

    ``basis`` orders the real parent connection components.  ``kinetic_matrix``
    is K in -F K F/4 and ``mass_squared_matrix`` is M2 in +A M2 A/2.
    A partial scalar potential does not invalidate a fully compiled gauge
    bilinear.  Missing kinetic sectors are reported independently.
    """
    import sympy as sp
    from .mass_common import exact, parameter_symbols

    if type(max_entries) is not int or max_entries < 1:
        raise ValueError('max_entries must be a positive integer.')
    resolved_symbols = parameter_symbols(report)
    if symbols is not None:
        resolved_symbols.update(symbols)
    symbols = resolved_symbols
    diagnostics = []
    action = report.get('broken_lagrangian', {})
    if 'gauge' not in action or 'matter_kinetic' not in action:
        return {'status': 'partial', 'basis': [], 'kinetic_matrix': None,
                'mass_squared_matrix': None,
                'diagnostics': ['The shifted gauge and matter kinetic sectors are unavailable.']}
    gauge = action['gauge']
    basis = []
    positions = {}
    strength_positions = {}
    for connection in gauge['gauge_fields']:
        start = len(basis)
        strength_positions[connection['field_strength']] = start
        for generator in connection['basis']:
            positions[connection['id'], generator] = len(basis)
            basis.append({'connection': connection['id'], 'factor': connection['factor'],
                          'generator': generator, 'coupling': connection['coupling']})
    count = len(basis)
    if 2 * count * count > max_entries:
        raise ResourceLimit(f'Gauge mass and kinetic matrices exceed max_entries={max_entries}.')
    kinetic = sp.zeros(count)
    mass = sp.zeros(count)
    offset = 0
    for connection in gauge['gauge_fields']:
        metric = connection['kinetic_metric']
        size = len(connection['basis'])
        if len(metric) != size or any(len(row) != size for row in metric):
            raise ValueError('The gauge kinetic metric has an inconsistent dimension.')
        for i, row in enumerate(metric):
            for j, value in enumerate(row):
                kinetic[offset + i, offset + j] = exact(value)
        offset += size
    for mixing in gauge.get('abelian_mixing', []):
        i = strength_positions[mixing['left']]
        j = strength_positions[mixing['right']]
        # The compiler records -kappa F_left F_right/2, hence K_ij=kappa.
        value = -2 * exact(mixing['prefactor']) * symbols[mixing['coupling']]
        kinetic[i, j] += value
        kinetic[j, i] += value
    bases = {row['field']: row for row in action.get('field_basis', [])}
    represented_scalars = set()
    work = 2 * count * count
    polynomials = defaultdict(dict)
    for scalar in action['matter_kinetic']:
        if scalar['kind'] != 'scalar':
            continue
        represented_scalars.add(scalar['field'])
        backgrounds = scalar.get('background', [])
        if not backgrounds:
            continue
        field_basis = bases.get(scalar['field'])
        if field_basis is None:
            diagnostics.append(f"The invariant metric of VEV field {scalar['field']} is unavailable.")
            continue
        metrics = [tuple(tuple(decode_exact(value) for value in row)
                         for row in factor['metric'])
                   for factor in field_basis['internal_factors']]
        vectors = defaultdict(list)
        for row in backgrounds:
            position = positions.get((row['connection'], row['generator']))
            if position is None:
                diagnostics.append(f"The background uses an unavailable gauge connection {row['connection']}.")
                continue
            powers = (row['coupling'],) + tuple(name for name, power in row['vev_powers'].items()
                                                for _ in range(power))
            vectors[position].append((row['component'], decode_exact(row['coefficient']), powers))
        prefactor = decode_exact(scalar['prefactor'])
        for i, left in sorted(vectors.items()):
            for j, right in sorted(vectors.items()):
                if j < i:
                    continue
                polynomial = polynomials[i, j]
                for a_component, a_coefficient, a_powers in left:
                    for b_component, b_coefficient, b_powers in right:
                        work += 1
                        if work > max_entries:
                            raise ResourceLimit(f'Gauge mass contraction exceeds max_entries={max_entries}.')
                        if a_component[1:4] != b_component[1:4]:
                            continue
                        value = a_coefficient.conjugate() * b_coefficient
                        for metric, a_index, b_index in zip(metrics, a_component[4:], b_component[4:]):
                            value *= metric[a_index][b_index]
                            if not value:
                                break
                        if not value:
                            continue
                        # M2_ab=2*p*Re[(g_a T_a v)^dagger G (g_b T_b v)].
                        value = prefactor * (value + value.conjugate())
                        if value:
                            key = tuple(sorted(a_powers + b_powers))
                            polynomial[key] = polynomial.get(key, Fraction(0)) + value
    for (i, j), polynomial in polynomials.items():
        value = sum((exact(coefficient) * sp.prod(symbols[name] for name in powers)
                     for powers, coefficient in polynomial.items() if coefficient), sp.S.Zero)
        mass[i, j] = mass[j, i] = sp.expand(value)
    for row in report.get('vevs', []):
        if row['field'] not in represented_scalars:
            diagnostics.append(f"The kinetic term of VEV field {row['field']} is unavailable.")
    if gauge.get('unresolved'):
        diagnostics.append('One or more parent gauge factors were not compiled.')
    return {
        'status': 'partial' if diagnostics else 'complete', 'basis': basis,
        'kinetic_matrix': kinetic, 'mass_squared_matrix': mass,
        'parent_action_status': report.get('parent_status', report.get('status')),
        'diagnostics': list(dict.fromkeys(diagnostics)),
        'conventions': {
            'quadratic_lagrangian': '-F_a K_ab F_b/4 + A_a M2_ab A_b/2',
            'mass_problem': 'M2 u = m_squared K u; normalize u_i^T K u_j = delta_ij.',
            'compact_basis': 'Use the parent anti-Hermitian generator basis and its invariant kinetic metric.',
            'couplings': 'Gauge couplings have the parent trace-metric normalization; do not identify them with conventional couplings before canonicalizing K.',
            'reality': 'Every gauge coordinate is real; complex scalar backgrounds are contracted with the Hermitian matter metric.',
            'scope': 'Tree-level vector bilinears before gauge fixing; scalar-vector derivative mixing remains in the shifted kinetic action.',
        },
    }


def gauge_mass_matrices(report, *, symbols=None, max_entries=2_000_000):
    """JSON-safe version of :func:`gauge_mass_data`."""
    from .mass_common import matrix_strings

    result = gauge_mass_data(report, symbols=symbols, max_entries=max_entries)
    for name in ('kinetic_matrix', 'mass_squared_matrix'):
        if result[name] is not None:
            result[name] = matrix_strings(result[name])
    return result
