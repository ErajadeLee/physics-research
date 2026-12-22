# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Tadpoles and scalar curvature on independent real field coordinates."""

from __future__ import annotations

from itertools import product
from math import prod

import sympy as sp

from physics_core.lie import ResourceLimit
from .mass_common import exact, matrix_strings, parameter_symbols, tensor_matrix, vev_factor, zero


def build_scalar_sector(report, *, symbols=None, max_coordinates=512, max_entries=2_000_000):
    """Return raw SymPy data. The Hessian is paired with its kinetic metric."""
    symbols = parameter_symbols(report) if symbols is None else symbols
    action = report.get('broken_lagrangian', {})
    bases = {row['field']: row for row in action.get('field_basis', [])}
    fields = report['structured_input']['fields']
    coordinates, blocks, component_map, diagnostics = [], [], {}, []
    reserved = set(symbols)
    for field in fields:
        if field['statistics'] != 'boson' or field['lorentz'] != ['0', '0']:
            continue
        name = field['id']
        if name not in bases:
            diagnostics.append(f'Missing scalar component basis for {name}.')
            continue
        basis = bases[name]
        dims = [row['dimension'] for row in basis['internal_factors']]
        n = prod(dims)
        real = field['reality'] == 'real'
        number = n if real else 2*n
        if len(coordinates) + number*field['flavours'] > max_coordinates:
            raise ResourceLimit(f'Scalar real coordinates exceed max_coordinates={max_coordinates}.')
        if (2*n)**2 > max_entries:
            raise ResourceLimit('Scalar reality matrix exceeds the spectrum entry budget.')
        metric = tensor_matrix(basis['internal_factors'])
        if real:
            conjugation = tensor_matrix(basis['reality_factors'])
            a, b = conjugation.applyfunc(sp.re), conjugation.applyfunc(sp.im)
            constraints = (a-sp.eye(n)).row_join(-b).col_join(b.row_join(a+sp.eye(n)))
            kernel = constraints.nullspace()
            if len(kernel) != n:
                raise ArithmeticError(f'Reality condition for {name} does not have {n} real coordinates.')
            embedding = sp.Matrix.hstack(*(column[:n, :] + sp.I*column[n:, :] for column in kernel))
            prefactor = sp.Rational(1, 2)
        else:
            embedding = sp.eye(n).row_join(sp.I*sp.eye(n))/sp.sqrt(2)
            prefactor = sp.Integer(1)
        kinetic = (2*prefactor*sp.re(embedding.conjugate().T*metric*embedding)).applyfunc(sp.simplify)
        indices = list(product(*(range(dim) for dim in dims)))
        for flavour in range(field['flavours']):
            start = len(coordinates)
            q = []
            for j in range(number):
                identifier = f's_{name}_{flavour}_{j}'
                while identifier in reserved:
                    identifier += '_coordinate'
                reserved.add(identifier)
                q.append(sp.Symbol(identifier, real=True))
                coordinates.append({'id': identifier, 'field': name, 'flavour': flavour,
                                    'real_coordinate': j})
            for j, internal in enumerate(indices):
                expression = sum(embedding[j, k]*q[k] for k in range(number))
                component = (name, flavour, 0, 0, *internal)
                component_map[component] = expression
                component_map[('~'+name, *component[1:])] = sp.conjugate(expression)
            blocks.append({'field': name, 'flavour': flavour, 'start': start, 'size': number,
                           'embedding': embedding, 'metric': metric, 'kinetic': kinetic,
                           'indices': indices, 'symbols': q})
    q = [symbol for block in blocks for symbol in block['symbols']]
    kinetic = sp.diag(*(block['kinetic'] for block in blocks)) if blocks else sp.zeros(0)
    low_potential = symbols.get('c_vacuum', sp.Integer(0))
    work = 0
    for term in action.get('local_terms', []):
        if term['kind'] != 'scalar_potential':
            continue
        for key, coupling in [('polynomial', symbols[term['coefficient']]),
                              ('conjugate_polynomial', sp.conjugate(symbols[term['coefficient']]))]:
            for row in term.get(key, []):
                if len(row['components']) > 2:
                    continue
                pieces = [component_map.get(tuple(entry)) for entry in row['components']]
                if any(piece is None for piece in pieces):
                    diagnostics.append('An unresolved scalar basis prevents full differentiation.')
                    continue
                work += prod(max(1, len(sp.Add.make_args(piece))) for piece in pieces)
                if work > max_entries:
                    raise ResourceLimit('Scalar differentiation exceeds the spectrum entry budget.')
                low_potential -= term['lagrangian_sign'] * coupling * exact(row['coefficient']) * vev_factor(row, symbols) * prod(pieces)
    low_potential = sp.expand(low_potential)
    origin = dict.fromkeys(q, sp.Integer(0))
    background = sp.expand(low_potential.subs(origin))
    tadpoles = sp.Matrix([sp.diff(low_potential, x).subs(origin).expand() for x in q]) if q else sp.zeros(0, 1)
    hessian = sp.hessian(low_potential, q).applyfunc(sp.expand) if q else sp.zeros(0)
    if any(not zero(sp.im(x)) for x in (*tadpoles, *hessian)):
        raise ArithmeticError('The differentiated scalar potential is not real in independent coordinates.')
    coverage = report.get('parent_coverage', {})
    if coverage.get('unresolved_tensors') or not coverage.get('interaction_count', {}).get('complete', True):
        diagnostics.append('Parent invariant enumeration/tensors are incomplete: these derivatives describe only the available potential.')
    if 'local_terms' not in action:
        diagnostics.append('The VEV-shifted action is unavailable.')
    return {'status': 'partial' if diagnostics else 'complete', 'coordinates': coordinates,
            'coordinate_symbols': q, 'kinetic_matrix': kinetic, 'mass_squared_matrix': hessian,
            'tadpoles': tadpoles, 'background_potential': background,
            'component_map': component_map, 'blocks': blocks, 'diagnostics': sorted(set(diagnostics))}


def scalar_mass_sector(report, **options):
    data = build_scalar_sector(report, **options)
    return {key: data[key] for key in ('status', 'coordinates', 'diagnostics')} | {
        'kinetic_matrix': matrix_strings(data['kinetic_matrix']),
        'mass_squared_matrix': matrix_strings(data['mass_squared_matrix']),
        'tadpoles': [{'coordinate': row['id'], 'expression': str(t), 'equals': '0'}
                     for row, t in zip(data['coordinates'], data['tadpoles'])],
        'background_potential': str(data['background_potential']),
        'convention': 'L_quadratic = 1/2 d(s)^T K d(s) - 1/2 s^T H s; H u = m^2 K u. All scalar directions, including those without a VEV, are differentiated.'}
