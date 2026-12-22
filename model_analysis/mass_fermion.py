# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Read the Weyl mass tensor directly from the shifted Grassmann action.

The independent spinors in this module are all left handed.  A declared
right-handed spinor is represented by its entrywise conjugate, in precisely
the component convention already used by :mod:`operator_basis`.  No coupling
normalization is changed: the matrix is reconstructed from the *displayed*
component polynomials, not from a guessed list of mass/Yukawa operators.
"""

from __future__ import annotations

from itertools import product
from math import prod

import sympy as sp

from physics_core.lie import ResourceLimit
from .mass_common import exact, matrix_strings, parameter_symbols, vev_factor


def _zero(value):
    value = sp.expand(value)
    return value == 0 or sp.simplify(value) == 0


def _add(polynomial, pair, value):
    """Canonicalize a degree-two Grassmann monomial, preserving its sign."""
    if pair[0] == pair[1]:
        return
    if pair[0] > pair[1]:
        pair = (pair[1], pair[0])
        value = -value
    polynomial[pair] = polynomial.get(pair, sp.S.Zero) + value


def _clean(polynomial):
    return {key: sp.expand(value) for key, value in polynomial.items() if not _zero(value)}


def _same_polynomial(left, right):
    return all(_zero(left.get(key, 0) - right.get(key, 0)) for key in left.keys() | right.keys())


def _metric(basis):
    result = sp.ones(1, 1)
    for factor in basis['internal_factors']:
        result = sp.kronecker_product(result, sp.Matrix([
            [exact(value) for value in row] for row in factor['metric']
        ]))
    return result


def _diagnostics(report, fields, missing):
    """Propagate incomplete fermion coverage without blaming scalar budgets."""
    diagnostics = [f'No component/kinetic basis was compiled for fermion {name}.' for name in missing]
    coverage = report.get('parent_coverage', report.get('coverage', {}))
    if fields and coverage.get('interaction_count', {}).get('complete') is False:
        diagnostics.append('The parent operator inventory is incomplete; additional fermion masses may be missing.')
    for row in coverage.get('unresolved_tensors', []):
        if any(name.removeprefix('~') in fields for name in row.get('factors', [])):
            diagnostics.append(f"Unresolved parent fermion tensor {row.get('factors')}: {row.get('reason', 'resource limit')}.")
    return diagnostics


def build_fermion_sector(report, *, symbols=None, max_coordinates=512):
    """Return exact matrices and source-component maps for the Weyl sector.

    ``report`` is the JSON-compatible result of ``break_model``.  The return
    value is an internal object containing SymPy matrices, suitable for
    subsequent canonical normalization and Takagi factorization.  Use
    :func:`fermion_mass_sector` for a JSON-compatible report.

    ``component_map`` maps each source component tuple to a sparse dictionary
    ``{(coordinate_index, spin_index, conjugated): coefficient}``.  The two
    Lorentz components are kept out of the mass-matrix index.  In this source
    convention every map consists of one coefficient equal to one; exposing
    it explicitly makes later rotations of every interaction unambiguous.

    The mass convention is epsilon[0,1] = +1 and
    L_mass = -1/2 M_ij (chi_i0 chi_j1 - chi_i1 chi_j0) + h.c.
    The full original quadratic action, including its conjugate, is checked
    against this expression before a matrix is returned.
    """
    if type(max_coordinates) is not int or max_coordinates < 1:
        raise ValueError('max_coordinates must be a positive integer.')
    if symbols is None:
        symbols = parameter_symbols(report)
    action = report.get('broken_lagrangian', report)
    fields = [row for row in report['structured_input']['fields'] if row['statistics'] == 'fermion']
    if (any(row['lorentz'] == ['0', '1/2'] for row in fields) and
            action.get('conventions', {}).get('right_weyl_index_basis') != 'lower_dotted_dual'):
        raise ValueError('This report predates the explicit right-Weyl kinetic/index convention. '
                         'Regenerate the broken model with the current compiler before computing its spectrum.')
    field_names = {row['id'] for row in fields}
    bases = {row['field']: row for row in action.get('field_basis', [])}
    kinetic_records = {row['field']: row for row in action.get('matter_kinetic', [])}
    missing = [row['id'] for row in fields if row['id'] not in bases or row['id'] not in kinetic_records]
    diagnostics = _diagnostics(report, field_names, missing)
    if fields and 'local_terms' not in action:
        diagnostics.append('The shifted local action is unavailable; the fermion mass tensor cannot be complete.')

    coordinates, maps, blocks = [], {}, []
    for field in fields:
        name = field['id']
        if name in missing:
            continue
        if field['lorentz'] not in (['1/2', '0'], ['0', '1/2']):
            raise ValueError(f'Fermion {name} is not a two-component Weyl spinor.')
        right_handed = field['lorentz'] == ['0', '1/2']
        source_species = '~' + name if right_handed else name
        basis = bases[name]
        dimensions = [factor['dimension'] for factor in basis['internal_factors']]
        count = field['flavours'] * prod(dimensions)
        if len(coordinates) + count > max_coordinates:
            raise ResourceLimit(f'The Weyl mass basis exceeds max_coordinates={max_coordinates}.')
        metric = _metric(basis)
        if right_handed:
            metric = metric.T
        prefactor = exact(kinetic_records[name]['prefactor'])
        metric *= prefactor
        if not all(_zero(value) for value in metric - metric.H):
            raise ArithmeticError(f'The kinetic metric of fermion {name} is not Hermitian.')
        for flavour in range(field['flavours']):
            blocks.append(metric)
            for indices in product(*(range(size) for size in dimensions)):
                index = len(coordinates)
                coordinates.append({
                    'index': index, 'id': f'chi_{index}', 'field': name,
                    'species': source_species, 'flavour': flavour,
                    'internal_indices': list(indices),
                    'source_chirality': 'right' if right_handed else 'left',
                    'source_conjugated': right_handed,
                })
                for spin in range(2):
                    original = (name, flavour, 0, spin, *indices) if right_handed else (
                        name, flavour, spin, 0, *indices)
                    opposite = ('~' + name, flavour, original[3], original[2], *indices)
                    maps[original] = {(index, spin, right_handed): sp.S.One}
                    maps[opposite] = {(index, spin, not right_handed): sp.S.One}

    size = len(coordinates)
    kinetic = sp.diag(*blocks) if blocks else sp.zeros(0, 0)
    if kinetic.shape != (size, size):
        raise ArithmeticError('Fermion coordinate and kinetic dimensions disagree.')
    polynomials = {False: {}, True: {}}
    source_summands = 0
    for term in action.get('local_terms', []):
        if term['kind'] not in ('fermion_mass', 'yukawa'):
            continue
        parameter = symbols[term['coefficient']]
        for label in ('polynomial', 'conjugate_polynomial'):
            coupling = sp.conjugate(parameter) if label == 'conjugate_polynomial' else parameter
            for row in term.get(label, []):
                components = row['components']
                if len(components) != 2:
                    continue
                if any(component[0].removeprefix('~') not in field_names for component in components):
                    raise ArithmeticError('A shifted fermion bilinear contains a non-fermion component.')
                if any(tuple(component) not in maps for component in components):
                    diagnostics.append('A fermion bilinear refers to an unavailable component basis.')
                    continue
                mapped = [next(iter(maps[tuple(component)])) for component in components]
                if mapped[0][2] != mapped[1][2]:
                    raise ArithmeticError('A derivative-free fermion bilinear has mixed Lorentz chiralities.')
                coefficient = (exact(term['lagrangian_sign']) * coupling * exact(row['coefficient'])
                               * vev_factor(row, symbols))
                _add(polynomials[mapped[0][2]], tuple((i, spin) for i, spin, _ in mapped), coefficient)
                source_summands += 1

    left, right = (_clean(polynomials[conjugate]) for conjugate in (False, True))
    mass = sp.zeros(size, size)
    for ((i, a), (j, b)), coefficient in left.items():
        if i == j:
            # Canonical order implies the only nonzero diagonal monomial is 01.
            if (a, b) == (0, 1):
                mass[i, i] -= coefficient
        else:
            epsilon = 1 if (a, b) == (0, 1) else -1 if (a, b) == (1, 0) else 0
            mass[i, j] -= epsilon * coefficient / 2
            mass[j, i] -= epsilon * coefficient / 2
    mass = mass.applyfunc(sp.expand)
    reconstructed = {}
    for i in range(size):
        if mass[i, i] != 0:
            _add(reconstructed, ((i, 0), (i, 1)), -mass[i, i])
        for j in range(i + 1, size):
            if mass[i, j] != 0:
                _add(reconstructed, ((i, 0), (j, 1)), -mass[i, j])
                _add(reconstructed, ((i, 1), (j, 0)), mass[i, j])
    reconstructed = _clean(reconstructed)
    if not _same_polynomial(left, reconstructed):
        raise ArithmeticError('The fermion bilinear is not a symmetric Weyl mass tensor in the stated Lorentz convention.')
    conjugate = {pair: -sp.conjugate(coefficient) for pair, coefficient in reconstructed.items()}
    if not _same_polynomial(right, conjugate):
        raise ArithmeticError('The fermion mass action fails Hermitian-conjugate reconstruction.')

    return {
        'status': 'partial' if diagnostics else 'complete',
        'coordinates': coordinates, 'kinetic_matrix': kinetic, 'mass_matrix': mass,
        'component_map': maps, 'diagnostics': list(dict.fromkeys(diagnostics)),
        'quadratic_reconstruction': 'verified_for_available_terms',
        'source_quadratic_summands': source_summands,
        'conventions': {
            'chirality': 'All chi are left Weyl fields: chi=X for a left source and chi=~X for a right source, using the compiler entrywise-conjugation convention.',
            'mass_term': 'L_mass = -1/2 sum_ij M_ij (chi_i0 chi_j1 - chi_i1 chi_j0) + h.c.; epsilon_01=+1.',
            'kinetic': 'L_kinetic=i chi^dagger K bar_sigma^mu D_mu chi. A lower-dotted right-source conjugate has the transposed internal metric; sigma_dual=bar_sigma.T gives the same left kinetic term after conjugation and integration by parts.',
            'normalization': 'Generated operator coefficients are retained as displayed; they are not assumed to equal conventional mass or Yukawa entries.',
            'diagonalization': 'Find S with S^dagger K S=I, then U^T(S^T M S)U=diag(m>=0); chi=S U eta. Ordinary eigenvalues of M do not define physical masses.',
            'scope': 'Bare and VEV-induced masses are extracted from all available quadratic fermion monomials. No declared mass blocks are required.',
        },
    }


def fermion_mass_sector(report, *, symbols=None, max_coordinates=512):
    """Return the automatically extracted Weyl mass tensor as JSON data."""
    result = build_fermion_sector(report, symbols=symbols, max_coordinates=max_coordinates)
    result['mass_matrix'] = matrix_strings(result['mass_matrix'])
    result['kinetic_matrix'] = matrix_strings(result['kinetic_matrix'])
    result['component_map'] = [
        {'source_component': list(source), 'terms': [
            {'coordinate': index, 'spin': spin, 'conjugated': conjugated, 'coefficient': str(coefficient)}
            for (index, spin, conjugated), coefficient in entries.items()
        ]}
        for source, entries in sorted(result['component_map'].items())
    ]
    return result
