# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Tree-level tadpoles, canonical mass matrices and the full rotated action."""

from __future__ import annotations

import math
from collections.abc import Mapping

import sympy as sp
from sympy.solvers.solveset import NonlinearError

from . import __version__
from .analysis import source_digest
from physics_core.lie import ResourceLimit
from .mass_common import exact, matrix_strings, parameter_symbols, parse_expression, vev_factor, zero
from .mass_scalar import build_scalar_sector
from .mass_gauge import gauge_mass_data
from .mass_fermion import build_fermion_sector
from .mass_diagonalize import diagonalize_bosons, diagonalize_fermions, validate_exact_basis
from physics_core.schema import check_keys


def _configuration(configuration, symbols, vevs):
    configuration = {} if configuration is None else configuration
    check_keys(configuration, {'parameters', 'solve_tadpoles', 'basis', 'tolerance'}, 'Spectrum configuration')
    supplied = configuration.get('parameters', {})
    if not isinstance(supplied, Mapping) or any(name not in symbols for name in supplied):
        raise ValueError('Spectrum parameters must be a mapping of known parameter IDs to values.')
    pending = {symbols[name]: parse_expression(value, symbols) for name, value in supplied.items()}
    resolved, visiting = {}, set()

    def resolve(name):
        if name in resolved:
            return resolved[name]
        if name in visiting:
            raise ValueError(f'Cyclic spectrum parameter definition involving {name}.')
        visiting.add(name)
        result = pending[name]
        result = sp.simplify(result.xreplace({dep: resolve(dep) for dep in result.free_symbols if dep in pending}))
        visiting.remove(name)
        if name.is_real and not zero(sp.im(result)):
            raise ValueError(f'Real parameter {name} requires a provably real value.')
        if result.has(sp.zoo, sp.nan, sp.oo, -sp.oo):
            raise ValueError(f'Parameter {name} becomes nonfinite after substitution.')
        resolved[name] = result
        return result

    for name in pending:
        resolve(name)
    for name in vevs:
        if symbols[name] in resolved and zero(resolved[symbols[name]]):
            raise ValueError(f'VEV amplitude {name} must remain nonzero; regenerate the broken model for a different background.')
    selected = configuration.get('solve_tadpoles', [])
    if (not isinstance(selected, list) or any(not isinstance(name, str) or name not in symbols for name in selected)
            or len(selected) != len(set(selected))):
        raise ValueError('solve_tadpoles must list distinct known real potential parameter IDs.')
    for name in selected:
        if not symbols[name].is_real or name in supplied or name in vevs:
            raise ValueError('Tadpole unknowns must be real, unassigned potential parameters, not VEV amplitudes.')
    tolerance = configuration.get('tolerance', 1e-9)
    if type(tolerance) not in (int, float) or not math.isfinite(tolerance) or not 0 < tolerance < .01:
        raise ValueError('Spectrum tolerance must be finite, positive, and less than 0.01.')
    bases = configuration.get('basis', {})
    if not isinstance(bases, dict) or set(bases) - {'scalar', 'gauge', 'fermion'}:
        raise ValueError('basis may contain scalar, gauge, and fermion rotation matrices.')
    return configuration, resolved, selected, tolerance, bases


def _substitute(expression, substitutions):
    return sp.expand(expression.subs(substitutions, simultaneous=True))


def _solve_tadpoles(scalar, symbols, substitutions, selected, report):
    if not selected:
        return {}, {'status': 'not_requested', 'solutions': {}, 'conditions': []}
    allowed = {row['id'] for row in report.get('parameters', []) if row.get('sector') == 'scalar_potential'}
    if set(selected) - allowed:
        raise ValueError('solve_tadpoles may only eliminate scalar-potential parameters.')
    if scalar['status'] != 'complete':
        return {}, {'status': 'unavailable', 'solutions': {}, 'conditions': [],
                    'diagnostics': ['Cannot solve stationarity of an incomplete scalar potential.']}
    equations = [_substitute(t, substitutions) for t in scalar['tadpoles']]
    unknowns = [symbols[name] for name in selected]
    try:
        matrix, right = sp.linear_eq_to_matrix(equations, unknowns)
    except NonlinearError as error:
        raise ValueError('Requested tadpole elimination must be linear in the selected parameters.') from error
    result = sp.linsolve((matrix, right), unknowns)
    if result is sp.EmptySet or not result:
        return {}, {'status': 'no_generic_solution', 'solutions': {}, 'conditions': [],
                    'diagnostics': ['These selected parameters cannot generically satisfy every tadpole. Inspect the remaining equations; additional parameter relations may define special solutions.']}
    values, = result
    solution = {name: sp.factor(value) for name, value in zip(unknowns, values) if name != value}
    conditions = sorted({str(sp.denom(value)) + ' != 0' for value in solution.values()
                         if sp.denom(value).free_symbols and sp.denom(value).is_nonzero is not True})
    return solution, {'status': 'solved' if len(solution) == len(unknowns) else 'underdetermined',
                      'solutions': {str(name): str(value) for name, value in solution.items()},
                      'conditions': conditions}


def _stationarity(scalar, tolerance):
    equations, nonzero, unknown, approximate = [], False, False, False
    for coordinate, value in zip(scalar['coordinates'], scalar['tadpoles']):
        value = sp.simplify(value)
        status = 'zero' if zero(value) else 'conditional'
        if status != 'zero' and not value.free_symbols:
            numeric = complex(value.evalf(17))
            scale = max(1., sum(abs(complex(x.evalf(17))) for x in sp.Add.make_args(value)))
            status = 'zero_within_tolerance' if value.has(sp.Float) and abs(numeric) <= tolerance*scale else 'nonzero'
        nonzero |= status == 'nonzero'
        unknown |= status == 'conditional'
        approximate |= status == 'zero_within_tolerance'
        equations.append({'coordinate': coordinate['id'], 'expression': str(value), 'equals': '0', 'status': status})
    available_status = ('not_satisfied' if nonzero else 'conditional' if unknown else
                        'satisfied_within_tolerance' if approximate else 'satisfied')
    return {'status': available_status if scalar['status'] == 'complete' else 'partial',
            'available_potential_status': available_status, 'equations': equations,
            'scope': 'Every independent real scalar direction at zero fluctuation, including fields with zero VEV.',
            'tolerance': tolerance}


def _rotation_from_json(matrix, symbols):
    if not matrix:
        return sp.zeros(0)
    return sp.Matrix([[sp.Float(value['re']) + sp.I*sp.Float(value['im']) if isinstance(value, dict)
                       and set(value) == {'re', 'im'} else parse_expression(value, symbols)
                       for value in row] for row in matrix])


def _diagonalize(data, sector, supplied, symbols, tolerance, max_coordinates, substitutions):
    fermion = sector == 'fermion'
    key = 'mass_matrix' if fermion else 'mass_squared_matrix'
    matrix, kinetic = data.get(key), data.get('kinetic_matrix')
    if matrix is None or kinetic is None:
        return {'status': 'unavailable', 'diagnostics': data.get('diagnostics', [])}, None
    n = matrix.rows
    if sector in supplied:
        raw = supplied[sector]
        if (not isinstance(raw, list) or len(raw) != n or any(not isinstance(row, list) or len(row) != n for row in raw)):
            raise ValueError(f'The supplied {sector} basis must be a square {n} by {n} matrix.')
        rotation = sp.Matrix([[parse_expression(x, symbols) for x in row] for row in raw]) if n else sp.zeros(0)
        rotation = rotation.applyfunc(lambda x: _substitute(x, substitutions))
        result = validate_exact_basis(matrix, kinetic, rotation, kind='fermion' if fermion else 'boson',
                                      max_dimension=max_coordinates)
        result['method'] = 'user-supplied exact congruence, independently verified'
    else:
        diagonalize = diagonalize_fermions if fermion else diagonalize_bosons
        result = diagonalize(matrix, kinetic, tolerance=tolerance, max_dimension=max_coordinates)
        if result['status'] == 'requires_parameters':
            prefix = {'scalar': 'R_s', 'gauge': 'R_v', 'fermion': 'U_f'}[sector]
            def entry(i, j):
                name = f'{prefix}_{i}_{j}'
                while name in symbols:
                    name += '_basis'
                return sp.Symbol(name) if fermion else sp.Symbol(name, real=True)
            rotation = sp.Matrix(n, n, entry)
            result.update(rotation=matrix_strings(rotation), representation='implicit_symbolic_basis',
                          defining_equations=['U.H K U = I', 'U.T M U = diag(m_i), m_i >= 0'] if fermion else
                                             ['R.T K R = I', 'R.T H R = diag(m_i_squared)'],
                          conditions=['K must be positive definite; the rotation is to be determined.'])
        else:
            rotation = _rotation_from_json(result['rotation'], symbols)
    if data.get('status') != 'complete':
        result['computed_from'] = 'partial_sector'
        result['status'] = 'partial'
    return result, rotation


def _goldstones(report, scalar, gauge, substitutions, stationarity, tolerance):
    """Gauge tangents in independent real coordinates; do not remove fields."""
    n = len(scalar['coordinates'])
    gauge_rows = gauge.get('basis', [])
    positions = {(row['connection'], row['generator']): i for i, row in enumerate(gauge_rows)}
    directions = sp.zeros(n, len(gauge_rows))
    symbols = parameter_symbols(report)
    kinetic = report.get('broken_lagrangian', {}).get('matter_kinetic', [])
    for block in scalar['blocks']:
        embedding = block['embedding']
        real_embedding = embedding.applyfunc(sp.re).col_join(embedding.applyfunc(sp.im))
        left_inverse = (real_embedding.T*real_embedding).inv()*real_embedding.T
        background = sp.zeros(len(block['indices']), len(gauge_rows))
        index = {row: i for i, row in enumerate(block['indices'])}
        source = next((row for row in kinetic if row['field'] == block['field']), {})
        for row in source.get('background', []):
            if row['component'][1] != block['flavour']:
                continue
            column = positions.get((row['connection'], row['generator']))
            if column is not None:
                background[index[tuple(row['component'][4:])], column] += exact(row['coefficient'])*vev_factor(row, symbols)
        independent = left_inverse*background.applyfunc(sp.re).col_join(background.applyfunc(sp.im))
        directions[block['start']:block['start']+block['size'], :] = independent
    directions = directions.applyfunc(lambda x: _substitute(x, substitutions))
    result = {'directions': matrix_strings(directions), 'coordinate_order': [x['id'] for x in scalar['coordinates']],
              'gauge_order': [dict(x) for x in gauge_rows], 'removed_from_lagrangian': False,
              'convention': 'Gauge tangent of the supplied VEV; Goldstone coordinates are retained before gauge fixing.'}
    if not directions.free_symbols and any(x.has(sp.Float) for x in directions):
        import numpy as np
        array = np.array(directions.tolist(), dtype=complex).reshape(directions.shape)
        singular = np.linalg.svd(array, compute_uv=False) if array.size else np.array([])
        threshold = tolerance*float(singular[0]) if singular.size else 0.
        result['rank'] = int(np.count_nonzero(singular > threshold))
        result['rank_threshold'] = threshold
    else:
        result['rank'] = int(directions.rank())
    if stationarity['status'] in ('satisfied', 'satisfied_within_tolerance'):
        residual = scalar['mass_squared_matrix']*directions
        result['ward_identity'] = 'verified' if all(zero(x) for x in residual) else 'not_verified'
        if result['ward_identity'] != 'verified' and not residual.free_symbols and any(x.has(sp.Float) for x in residual):
            magnitude = max((abs(complex(x.evalf())) for x in residual), default=0.)
            scale = (max((abs(complex(x.evalf())) for x in scalar['mass_squared_matrix']), default=0.) *
                     max((abs(complex(x.evalf())) for x in directions), default=0.) * max(1, n))
            result['ward_identity'] = 'verified_within_tolerance' if magnitude <= tolerance*scale else 'not_verified'
    else:
        result['ward_identity'] = 'requires_stationarity'
    return result


def analyze_spectrum(broken_report, configuration=None, *, max_coordinates=512, max_expansion_entries=2_000_000):
    """Analyze a break report without recompiling its group-theory tensors.

    Symbolic matrices and every tadpole are always returned when available.
    Numerical masses/rotations require only the parameters occurring in their
    mass and kinetic matrices. Unassigned parameters give an explicit, conditional
    symbolic definition of the mass basis, never invented numerical values.
    """
    if broken_report.get('task') != 'break' or 'broken_lagrangian' not in broken_report:
        raise ValueError('Spectrum analysis needs a break report containing a VEV-shifted action.')
    for key, value in [('max_coordinates', max_coordinates), ('max_expansion_entries', max_expansion_entries)]:
        if type(value) is not int or value < 1:
            raise ValueError(f'{key} must be a positive integer.')
    symbols = parameter_symbols(broken_report)
    vevs = {row['id'] for row in broken_report.get('vev_parameters', [])}
    config, substitutions, selected, tolerance, supplied_basis = _configuration(configuration, symbols, vevs)
    data = {}
    calls = [('scalar', build_scalar_sector, {'symbols': symbols, 'max_coordinates': max_coordinates, 'max_entries': max_expansion_entries}),
             ('gauge', gauge_mass_data, {'symbols': symbols, 'max_entries': max_expansion_entries}),
             ('fermion', build_fermion_sector, {'symbols': symbols, 'max_coordinates': max_coordinates})]
    for name, function, options in calls:
        try:
            data[name] = function(broken_report, **options)
        except ResourceLimit as error:
            data[name] = {'status': 'partial', 'diagnostics': [str(error)]}
    scalar = data['scalar']
    original_tadpoles = [{'coordinate': coordinate['id'], 'expression': str(value), 'equals': '0'}
                         for coordinate, value in zip(scalar.get('coordinates', []), scalar.get('tadpoles', []))]
    symbolic_matrices = {name: {key: matrix_strings(sector[key])
                               for key in ('kinetic_matrix', 'mass_squared_matrix', 'mass_matrix') if sector.get(key) is not None}
                         for name, sector in data.items()}
    if 'tadpoles' in scalar:
        solution, eliminated = _solve_tadpoles(scalar, symbols, substitutions, selected, broken_report)
        substitutions.update(solution)
        # Solving may introduce values of user-defined dependent parameters.
        substitutions = {key: _substitute(value, substitutions) for key, value in substitutions.items()}
        for name in vevs:
            value = substitutions.get(symbols[name], symbols[name])
            if zero(value) or value.has(sp.zoo, sp.oo, -sp.oo, sp.nan):
                raise ValueError(f'VEV amplitude {name} becomes zero or nonfinite after tadpole elimination; regenerate the broken model.')
        for key in ('tadpoles', 'background_potential'):
            scalar[key] = _substitute(scalar[key], substitutions)
    else:
        eliminated = {'status': 'unavailable', 'solutions': {}, 'conditions': []}
    for sector in data.values():
        for key in ('kinetic_matrix', 'mass_squared_matrix', 'mass_matrix'):
            if sector.get(key) is not None:
                sector[key] = sector[key].applyfunc(lambda x: sp.simplify(_substitute(x, substitutions)))
    stationarity = _stationarity(scalar, tolerance) if 'tadpoles' in scalar else {'status': 'partial', 'equations': []}
    stationarity['original_equations'] = original_tadpoles
    mass_basis, rotations = {}, {}
    for name, sector in data.items():
        try:
            mass_basis[name], rotations[name] = _diagonalize(sector, name, supplied_basis, symbols, tolerance, max_coordinates, substitutions)
        except ResourceLimit as error:
            mass_basis[name], rotations[name] = {'status': 'partial', 'diagnostics': [str(error)]}, None
    if 'blocks' in scalar and 'basis' in data['gauge']:
        goldstones = _goldstones(broken_report, scalar, data['gauge'], substitutions, stationarity, tolerance)
    else:
        goldstones = {'status': 'unavailable'}
    from .mass_lagrangian import rotate_lagrangian
    if all(rotation is not None for rotation in rotations.values()):
        try:
            lagrangian = rotate_lagrangian(broken_report, scalar, data['fermion'], data['gauge'], rotations,
                                          substitutions=substitutions, max_entries=max_expansion_entries)
            if any(row.get('representation') == 'implicit_symbolic_basis' for row in mass_basis.values()):
                lagrangian['basis_status'] = 'implicit_conditional'
                lagrangian['status'] = 'conditional' if lagrangian['status'] == 'complete' else lagrangian['status']
            elif any(row['status'] == 'conditional' or row.get('nonnegative_conditions') or row.get('domain_conditions')
                     for row in mass_basis.values()):
                lagrangian['basis_status'] = 'verified_subject_to_conditions'
                lagrangian['status'] = 'conditional' if lagrangian['status'] == 'complete' else lagrangian['status']
            else:
                lagrangian['basis_status'] = 'verified'
        except ResourceLimit as error:
            lagrangian = {'status': 'partial', 'diagnostics': [str(error)]}
    else:
        lagrangian = {'status': 'partial', 'diagnostics': ['Not all field bases are available.']}
    status = 'complete'
    if (broken_report.get('parent_status') != 'complete' or any(row['status'] != 'complete' for row in data.values())
            or lagrangian['status'] == 'partial'):
        status = 'partial'
    elif any(row['status'] in ('requires_parameters', 'conditional') for row in mass_basis.values()):
        status = 'symbolic'
    curvature = mass_basis.get('scalar', {}).get('curvature', 'undetermined')
    vacuum = ('not_stationary' if stationarity['status'] == 'not_satisfied' else
              'undetermined' if stationarity['status'] != 'satisfied' else
              'unstable_stationary_point' if curvature == 'negative_directions' else
              'strict_local_minimum' if curvature == 'positive_definite' else
              'nonnegative_quadratic_curvature' if curvature == 'positive_semidefinite' else 'undetermined')
    public = {}
    for name, sector in data.items():
        keys = ('status', 'coordinates', 'basis', 'diagnostics', 'conventions', 'quadratic_reconstruction', 'parent_action_status')
        row = {key: sector[key] for key in keys if key in sector}
        for key in ('kinetic_matrix', 'mass_squared_matrix', 'mass_matrix'):
            if sector.get(key) is not None:
                row[key] = matrix_strings(sector[key])
        public[name] = row
        row['symbolic'] = symbolic_matrices[name]
    public['scalar'].update(tadpoles=stationarity['equations'], background_potential=str(scalar.get('background_potential', 'unavailable')))
    return {'version': __version__, 'task': 'spectrum', 'status': status,
            'model_id': broken_report.get('model_id'),
            'source_model_sha256': broken_report['source_model_sha256'],
            'breaking_input_sha256': broken_report['breaking_input_sha256'],
            'spectrum_input_sha256': source_digest(config), 'spectrum_configuration': config,
            'backend': broken_report['backend'], 'parent_action_status': broken_report['parent_status'],
            'residual_symmetry': broken_report.get('residual_symmetry', {}),
            'parameter_values': {str(key): str(value) for key, value in substitutions.items()},
            'parameters': broken_report['parameters'] + broken_report.get('vev_parameters', []),
            'tadpole_solution': eliminated, 'stationarity': stationarity,
            **public, 'mass_basis': mass_basis, 'goldstones': goldstones, 'mass_lagrangian': lagrangian,
            'vacuum_assessment': {'status': vacuum, 'scope': 'Local tree-level curvature only; no global minimum or tunnelling claim.',
                                  'flat_directions': 'Zero modes beyond gauge tangents require higher-order analysis.'},
            'conventions': {'scalar': 'Independent real coordinates with L=1/2 ds.T K ds - V; H=Hessian(V).',
                            'fermion': 'All independent fermions expressed as left Weyl species; U.T M U=diag(nonnegative masses).',
                            'basis': 'old coordinates = rotation @ mass coordinates; numerical rotations have verified residuals.',
                            'scope': 'Classical tree-level action. Goldstone fields and scalar-vector derivative mixing are retained. No gauge fixing, ghosts, loop corrections or pole masses.'}}


def spectrum_model(document, breaking, configuration=None, *, max_coordinates=512,
                   max_expansion_entries=2_000_000, **compile_options):
    from .breaking import break_model
    broken = break_model(document, breaking, max_expansion_entries=max_expansion_entries, **compile_options)
    return analyze_spectrum(broken, configuration, max_coordinates=max_coordinates,
                            max_expansion_entries=max_expansion_entries)
