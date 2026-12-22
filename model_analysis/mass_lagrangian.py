# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""A factorized, executable classical action in rotated mass coordinates.

The output is a small expression DAG. All products of fermionic linear forms
remain ordered. Connections are replaced inside the original Yang--Mills
curvature, including its nonlinear term; a linear rotation of field strengths
would not describe a general vector basis change.
"""

from __future__ import annotations

from collections import defaultdict
from itertools import product

import sympy as sp

from physics_core.lie import ResourceLimit
from .mass_common import exact, parameter_symbols, parse_expression, tensor_matrix, vev_factor


class _Budget:
    def __init__(self, maximum):
        if type(maximum) is not int or maximum < 1:
            raise ValueError('max_entries must be a positive integer.')
        self.remaining = maximum
        self.maximum = maximum

    def charge(self, number=1):
        self.remaining -= number
        if self.remaining < 0:
            raise ResourceLimit(f'Mass-coordinate action exceeds max_entries={self.maximum}.')


def rotate_lagrangian(report, scalar_data, fermion_data, gauge_data, rotations, *,
                      substitutions=None, max_entries=2_000_000):
    """Replace every matter and gauge component by an explicit linear form.

    ``rotations`` contains SymPy matrices with old = rotation * new, with keys
    scalar, fermion and gauge. Their kinetic/diagonalization checks belong to
    the spectrum orchestrator. Exact or symbolic conditional rotations work.
    No Goldstones, derivative mixing, gauge fixing or ghosts are discarded.
    """
    budget = _Budget(max_entries)
    symbols = parameter_symbols(report)
    substitutions = substitutions or {}
    substitutions = {symbols.get(key, key) if isinstance(key, str) else key: value
                     for key, value in substitutions.items()}
    action = report.get('broken_lagrangian', {})
    if (any(row.get('kind') == 'right_weyl' for row in action.get('matter_kinetic', []))
            and action.get('conventions', {}).get('right_weyl_index_basis') != 'lower_dotted_dual'):
        raise ValueError('The right-Weyl source uses an older spinor convention; regenerate the broken model.')
    diagnostics = []
    seen_symbols = set()

    def expression(value):
        value = sp.sympify(value) if not isinstance(value, sp.Basic) else value
        value = sp.expand(value.subs(substitutions, simultaneous=True))
        seen_symbols.update(value.free_symbols)
        return str(value)

    sizes = {'scalar': len(scalar_data.get('coordinates', [])),
             'fermion': len(fermion_data.get('coordinates', [])),
             'gauge': len(gauge_data.get('basis', []))}
    for sector, size in sizes.items():
        rotation = rotations.get(sector)
        if rotation is None:
            if size:
                raise ValueError(f'A {sector} rotation is required for the mass-coordinate action.')
            rotations = {**rotations, sector: sp.zeros(0)}
        elif rotation.shape != (size, size):
            raise ValueError(f'The {sector} rotation must be {size} by {size}.')
    fields = {'scalar': [{'id': f'h_{i}', 'reality': 'real'} for i in range(sizes['scalar'])],
              'fermion': [{'id': f'n_{i}', 'chirality': 'left', 'spin_components': 2}
                          for i in range(sizes['fermion'])],
              'gauge': [{'id': f'V_{i}', 'reality': 'real'} for i in range(sizes['gauge'])]}
    forms, source_forms, gauge_forms = [], {}, {}

    def form(source, terms, statistics, *, gauge=False):
        identifier = f'linear_{len(forms)}'
        clean = []
        for field, spin, conjugated, coefficient in terms:
            coefficient = sp.expand(coefficient)
            if coefficient == 0:
                continue
            budget.charge()
            clean.append({'field': field, 'spin': spin, 'conjugated': conjugated,
                          'coefficient': expression(coefficient)})
        forms.append({'id': identifier, 'source': list(source), 'statistics': statistics,
                      'terms': clean})
        (gauge_forms if gauge else source_forms)[tuple(source)] = identifier
        return identifier

    q = scalar_data.get('coordinate_symbols', [])
    q_indices = {symbol: i for i, symbol in enumerate(q)}
    scalar_rotation = rotations['scalar']
    for source, polynomial in sorted(scalar_data.get('component_map', {}).items()):
        old_coefficients = {q_indices[symbol]: sp.diff(polynomial, symbol)
                            for symbol in polynomial.free_symbols if symbol in q_indices}
        if sp.expand(polynomial-sum(q[i]*coefficient for i, coefficient in old_coefficients.items())) != 0:
            raise ArithmeticError('The scalar component map is not homogeneous linear.')
        form(source, ((f'h_{j}', None, False,
                       sum(coefficient*scalar_rotation[i, j] for i, coefficient in old_coefficients.items()))
                      for j in range(sizes['scalar'])), 'boson')
    fermion_rotation = rotations['fermion']
    for source, mapping in sorted(fermion_data.get('component_map', {}).items()):
        terms = defaultdict(lambda: sp.S.Zero)
        for (i, spin, conjugated), coefficient in mapping.items():
            for j in range(sizes['fermion']):
                entry = fermion_rotation[i, j]
                terms[f'n_{j}', spin, conjugated] += coefficient * (sp.conjugate(entry) if conjugated else entry)
        form(source, ((*key, value) for key, value in terms.items()), 'fermion')
    for i, row in enumerate(gauge_data.get('basis', [])):
        form((row['connection'], row['generator']),
             ((f'V_{j}', None, False, rotations['gauge'][i, j]) for j in range(sizes['gauge'])),
             'boson', gauge=True)

    local_terms = []
    for term in action.get('local_terms', []):
        summands = []
        for part in ('polynomial', 'conjugate_polynomial'):
            coupling = symbols[term['coefficient']]
            if part == 'conjugate_polynomial':
                coupling = sp.conjugate(coupling)
            for row in term.get(part, []):
                references = [source_forms.get(tuple(component)) for component in row['components']]
                if any(reference is None for reference in references):
                    diagnostics.append('Some local monomials have unresolved component maps.')
                    continue
                coefficient = term['lagrangian_sign']*coupling*exact(row['coefficient'])*vev_factor(row, symbols)
                budget.charge(1+len(references))
                summands.append({'coefficient': expression(coefficient), 'ordered_factors': references,
                                 'source_part': part})
        local_terms.append({'kind': term['kind'], 'source_parameter': term['coefficient'], 'summands': summands})

    # D_mu eta = d_mu eta + g A_mu T eta + B_mu in the source tensor slots,
    # after replacing eta and A by the displayed mass-coordinate linear forms.
    derivatives, derivative_ids = [], {}
    bases = {basis['field']: basis for basis in action.get('field_basis', [])}
    for record in action.get('matter_kinetic', []):
        name = record['field']
        for source in sorted(component for component in source_forms if component[0] == name):
            identifier = f'D_{len(derivatives)}'
            derivative_ids[source] = identifier
            terms = []
            for connection in record['covariant_derivative']:
                slot = 4+connection['internal_slot']
                for generator, matrix in connection['actions'].items():
                    gauge_ref = gauge_forms.get((connection['connection'], generator))
                    if gauge_ref is None:
                        diagnostics.append('A covariant derivative uses an unresolved gauge component.')
                        continue
                    for target, value in enumerate(matrix[source[slot]]):
                        coefficient = exact(value)
                        if coefficient == 0:
                            continue
                        incoming = source[:slot]+(target,)+source[slot+1:]
                        matter_ref = source_forms.get(incoming)
                        if matter_ref is None:
                            diagnostics.append('A covariant derivative uses an unresolved matter component.')
                            continue
                        budget.charge()
                        terms.append({'coefficient': expression(symbols[connection['coupling']]*coefficient),
                                      'gauge_linear_form': gauge_ref, 'matter_linear_form': matter_ref})
            backgrounds = []
            for background in record.get('background', []):
                if tuple(background['component']) != source:
                    continue
                gauge_ref = gauge_forms.get((background['connection'], background['generator']))
                if gauge_ref is None:
                    diagnostics.append('A VEV background uses an unresolved gauge component.')
                    continue
                budget.charge()
                backgrounds.append({'coefficient': expression(exact(background['coefficient']) *
                                    symbols[background['coupling']] * vev_factor(background, symbols)),
                                    'gauge_linear_form': gauge_ref})
            derivatives.append({'id': identifier, 'source_component': list(source),
                                'partial_derivative_of': source_forms[source], 'lorentz_index': 'mu',
                                'connection_terms': terms, 'background_terms': backgrounds})

    # Expand only the finite metric/sigma contractions. The covariant factors
    # themselves remain shared nodes, so every gauge vertex is represented.
    kinetic = []
    identity = sp.eye(2)
    pauli = [sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1)]
    for record in action.get('matter_kinetic', []):
        name = record['field']
        if name not in bases:
            diagnostics.append(f'Missing kinetic metric of {name}.')
            continue
        basis = bases[name]
        dims = [factor['dimension'] for factor in basis['internal_factors']]
        internals = list(product(*(range(size) for size in dims)))
        metric = tensor_matrix(basis['internal_factors'])
        kind = record['kind']
        prefactor = exact(record['prefactor'])
        for flavour in range(basis['flavours']):
            for i, left in enumerate(internals):
                for j, right in enumerate(internals):
                    if metric[i, j] == 0:
                        continue
                    if kind == 'scalar':
                        left_ref = derivative_ids.get((name, flavour, 0, 0, *left))
                        right_ref = derivative_ids.get((name, flavour, 0, 0, *right))
                        if left_ref is None or right_ref is None:
                            diagnostics.append('A scalar kinetic contraction is unresolved.')
                            continue
                        budget.charge()
                        kinetic.append({'kind': 'scalar', 'coefficient': expression(prefactor*metric[i, j]),
                                        'left_covariant_derivative': left_ref, 'left_conjugated': True,
                                        'right_covariant_derivative': right_ref,
                                        'lorentz_contraction': 'eta_mu_nu'})
                    else:
                        matrices = [identity]+[(-m if kind == 'left_weyl' else -m.T) for m in pauli]
                        for mu, sigma in enumerate(matrices):
                            for a in range(2):
                                for b in range(2):
                                    if sigma[a, b] == 0:
                                        continue
                                    if kind == 'left_weyl':
                                        left_key = ('~'+name, flavour, 0, a, *left)
                                        right_key = (name, flavour, b, 0, *right)
                                    else:
                                        left_key = ('~'+name, flavour, a, 0, *left)
                                        right_key = (name, flavour, 0, b, *right)
                                    left_ref, right_ref = source_forms.get(left_key), derivative_ids.get(right_key)
                                    if left_ref is None or right_ref is None:
                                        diagnostics.append('A fermion kinetic contraction is unresolved.')
                                        continue
                                    budget.charge()
                                    kinetic.append({'kind': kind,
                                                    'coefficient': expression(sp.I*prefactor*metric[i, j]*sigma[a, b]),
                                                    'left_linear_form': left_ref,
                                                    'right_covariant_derivative': right_ref,
                                                    'derivative_lorentz_index': mu,
                                                    'factor_order': ['left_linear_form', 'right_covariant_derivative']})

    curvatures, curvature_ids = [], {}
    gauge = action.get('gauge', {})
    for connection in gauge.get('gauge_fields', []):
        for c, generator in enumerate(connection['basis']):
            source = connection['id'], generator
            linear = gauge_forms.get(source)
            if linear is None:
                diagnostics.append('A curvature uses an unresolved gauge component.')
                continue
            identifier = f'curvature_{len(curvatures)}'
            curvature_ids[connection['field_strength'], c] = identifier
            nonlinear = []
            for bracket in connection['structure_constants']:
                if bracket['c'] != c:
                    continue
                a, b = bracket['a'], bracket['b']
                refs = [gauge_forms[(connection['id'], connection['basis'][index])] for index in (a, b)]
                coefficient = symbols[connection['coupling']]*exact(bracket['coefficient'])
                budget.charge(2)
                nonlinear.extend([
                    {'coefficient': expression(coefficient), 'mu_linear_form': refs[0], 'nu_linear_form': refs[1]},
                    {'coefficient': expression(-coefficient), 'mu_linear_form': refs[1], 'nu_linear_form': refs[0]},
                ])
            curvatures.append({'id': identifier, 'source': [connection['field_strength'], c],
                               'antisymmetrized_derivative_of': linear,
                               'derivative_convention': 'd_mu A_nu - d_nu A_mu',
                               'nonlinear_terms': nonlinear})
    gauge_terms = []
    connections = {row['id']: row for row in gauge.get('gauge_fields', [])}
    for collection in ('gauge_kinetic_terms', 'abelian_mixing', 'topological_terms'):
        for term in gauge.get(collection, []):
            coefficient = exact(term['prefactor']) * (symbols[term['coupling']] if 'coupling' in term else 1)
            if 'metric_from' in term:
                metric = connections[term['metric_from']]['kinetic_metric']
                entries = ((i, j, exact(value)) for i, row in enumerate(metric) for j, value in enumerate(row))
            else:
                entries = [(0, 0, sp.S.One)]
            for i, j, value in entries:
                if value == 0:
                    continue
                left = curvature_ids.get((term['left'], i))
                right = curvature_ids.get((term['right'], j))
                if left is None or right is None:
                    diagnostics.append('A gauge kinetic contraction is unresolved.')
                    continue
                budget.charge()
                gauge_terms.append({'coefficient': expression(coefficient*value),
                                    'left_curvature': left, 'right_curvature': right,
                                    'right_dual': bool(term.get('right_dual')), 'source_sector': collection})

    if report.get('parent_status') != 'complete':
        diagnostics.append('The parent action is incomplete; the transformed action contains only compiled sectors.')
    for name, data in [('scalar', scalar_data), ('fermion', fermion_data), ('gauge', gauge_data)]:
        if data.get('status') != 'complete':
            diagnostics.append(f'The {name} component sector is incomplete.')
    if 'local_terms' not in action or 'matter_kinetic' not in action or 'gauge' not in action:
        diagnostics.append('The VEV-shifted action is unavailable or incomplete.')
    vacuum = action.get('vacuum_energy', {})
    vacuum_energy = expression(vacuum.get('lagrangian_sign', -1)*symbols.get(vacuum.get('parameter'), sp.S.Zero))
    return {
        'status': 'partial' if diagnostics else 'complete', 'representation': 'factorized_expression_dag_v1',
        'fields': fields, 'linear_forms': forms, 'local_terms': local_terms,
        'covariant_derivatives': derivatives, 'matter_kinetic': kinetic,
        'curvatures': curvatures, 'gauge_kinetic': gauge_terms, 'vacuum_energy': vacuum_energy,
        'symbols': [{'id': symbol.name, 'type': 'real' if symbol.is_real is True else 'complex'}
                    for symbol in sorted(seen_symbols, key=str)],
        'diagnostics': list(dict.fromkeys(diagnostics)),
        'conventions': {
            'basis': 'Old independent matter coordinates and parent connections equal the supplied rotation times the displayed new fields.',
            'linear_forms': 'Each node is the sum of coefficient times field; spin labels distinguish the two Weyl components. conjugated=true means entrywise conjugation.',
            'local_terms': 'L_local is the sum of every listed coefficient times its ordered product of linear-form nodes. The sign, coupling, VEV powers and h.c. are already included.',
            'derivatives': 'D_mu equals the partial derivative of the named form, plus every connection term g*A_mu*matter, plus every background term B_mu.',
            'scalar_kinetic': 'Each row is coefficient times conjugate(D_left,mu) times D_right,nu contracted with eta^(mu,nu)=diag(1,-1,-1,-1).',
            'fermion_kinetic': 'Each row is coefficient times the left form times D_mu(right), in this order; i and sigma/bar_sigma matrix entries are included.',
            'curvatures': 'Every parent curvature is recomputed from rotated connections: d_mu A_nu-d_nu A_mu plus all displayed ordered Lorentz products. No linear-only field-strength substitution is used.',
            'gauge_kinetic': 'Each row contracts the two curvature tensors with the Minkowski metric, or with the right Hodge dual when right_dual=true. epsilon^(0123)=+1.',
            'total_action': 'L = vacuum_energy + local_terms + matter_kinetic + gauge_kinetic.',
            'scope': 'Tree-level gauge-invariant action with all scalar fluctuations, including gauge Goldstones and scalar-vector derivative mixing. No gauge fixing, ghost terms or integration-out is performed.',
        },
    }


def expand_local_polynomial(action, *, max_entries=2_000_000, include_vacuum=True):
    """Expand the factored local action using an exact graded-commutative algebra.

    Keys are tuples of (field ID, spin index or None, conjugated). Scalar
    variables sort first and commute. Weyl variables anticommute; repeated
    identical Weyl components vanish. Values are SymPy expressions. This
    optional bounded expansion also provides a reconstruction check on the IR.
    """
    budget = _Budget(max_entries)
    symbols = {row['id']: sp.Symbol(row['id'], real=True) if row['type'] == 'real'
               else sp.Symbol(row['id']) for row in action['symbols']}
    fermions = {row['id'] for row in action['fields']['fermion']}
    forms = {}
    for form in action['linear_forms']:
        forms[form['id']] = [((term['field'], term['spin'], term['conjugated']),
                             parse_expression(term['coefficient'], symbols)) for term in form['terms']]
    result = defaultdict(lambda: sp.S.Zero)
    if include_vacuum:
        result[()] = parse_expression(action['vacuum_energy'], symbols)
    for term in action['local_terms']:
        for summand in term['summands']:
            coefficient = parse_expression(summand['coefficient'], symbols)
            choices = [forms[reference] for reference in summand['ordered_factors']]
            for selected in product(*choices):
                budget.charge()
                bosons, grassmann = [], []
                value = coefficient
                for variable, factor in selected:
                    (grassmann if variable[0] in fermions else bosons).append(variable)
                    value *= factor
                if len(set(grassmann)) != len(grassmann):
                    continue
                inversions = sum(grassmann[i] > grassmann[j] for i in range(len(grassmann))
                                 for j in range(i+1, len(grassmann)))
                key = tuple(sorted(bosons)+sorted(grassmann))
                result[key] += (-1 if inversions % 2 else 1)*value
    return {key: sp.expand(value) for key, value in result.items() if sp.expand(value) != 0}
