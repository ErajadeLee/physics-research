# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Reconstruction tests for the full mass-coordinate classical action."""

import unittest

import sympy as sp

from model_analysis.breaking import break_model
from model_analysis.mass_common import parameter_symbols, parse_expression, exact
from model_analysis.mass_fermion import build_fermion_sector
from model_analysis.mass_gauge import gauge_mass_data
from model_analysis.mass_scalar import build_scalar_sector
from model_analysis.mass_lagrangian import rotate_lagrangian, expand_local_polynomial
from model_analysis.lie import ResourceLimit


def _sectors(model, breaking):
    report = break_model(model, breaking)
    scalar, fermion, gauge = build_scalar_sector(report), build_fermion_sector(report), gauge_mass_data(report)
    rotations = {'scalar': sp.eye(len(scalar['coordinates'])),
                 'fermion': sp.eye(len(fermion['coordinates'])), 'gauge': sp.eye(len(gauge['basis']))}
    return report, scalar, fermion, gauge, rotations


class MassLagrangianTests(unittest.TestCase):
    def test_full_shifted_singlet_potential_with_stationary_parameter(self):
        model = {'groups': [{'id': 'P', 'kind': 'cyclic', 'order': 2}],
                 'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real', 'representations': {'P': 1}}]}
        breaking = {'vevs': [{'field': 'S', 'amplitude': 'v',
                              'components': [{'indices': [0], 'coefficient': 1}]}]}
        report, scalar, fermion, gauge, rotations = _sectors(model, breaking)
        symbols = parameter_symbols(report)
        action = rotate_lagrangian(report, scalar, fermion, gauge, rotations,
                                   substitutions={symbols['v']: 2, symbols['c_V_1']: -2,
                                                  symbols['c_V_2']: sp.Rational(1, 4), symbols['c_vacuum']: 0})
        self.assertEqual(action['status'], 'complete')
        polynomial = expand_local_polynomial(action)
        h = ('h_0', None, False)
        self.assertEqual(polynomial, {(): 4, (h, h): -4, (h, h, h): -2, (h, h, h, h): -sp.Rational(1, 4)})
        self.assertEqual(len(action['matter_kinetic']), 1)
        self.assertEqual(action['matter_kinetic'][0]['coefficient'], '1/2')

    def test_ordered_fermion_rotation_keeps_antisymmetric_signs(self):
        model = {'groups': [{'id': 'P', 'kind': 'cyclic', 'order': 2}],
                 'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real', 'representations': {'P': 1}},
                            {'id': 'N', 'spin': 'weyl', 'flavours': 2, 'representations': {'P': 0}}]}
        breaking = {'vevs': [{'field': 'S', 'amplitude': 'v',
                              'components': [{'indices': [0], 'coefficient': 1}]}]}
        report, scalar, fermion, gauge, rotations = _sectors(model, breaking)
        rotations['fermion'] = sp.Matrix([[sp.I/sp.sqrt(2), 1/sp.sqrt(2)], [sp.I/sp.sqrt(2), -1/sp.sqrt(2)]])
        action = rotate_lagrangian(report, scalar, fermion, gauge, rotations)
        polynomial = expand_local_polynomial(action)
        transformed = sp.simplify(rotations['fermion'].T*fermion['mass_matrix']*rotations['fermion'])
        for i in range(2):
            for j in range(2):
                left, right = (f'n_{i}', 0, False), (f'n_{j}', 1, False)
                key = tuple(sorted((left, right)))
                sign = 1 if left < right else -1
                self.assertEqual(sp.simplify(polynomial.get(key, 0)+sign*transformed[i, j]), 0)
        self.assertTrue(any(row['kind'] == 'left_weyl' for row in action['matter_kinetic']))
        # A duplicate Grassmann factor must vanish, not become a commuting square.
        fermion_form = next(form for form in action['linear_forms'] if form['statistics'] == 'fermion')
        synthetic = dict(action, local_terms=[{'summands': [{'coefficient': '1',
                           'ordered_factors': [fermion_form['id'], fermion_form['id']]}]}])
        self.assertEqual(expand_local_polynomial(synthetic, include_vacuum=False), {})

    def test_rotated_nonabelian_curvature_and_vev_derivative_mixing(self):
        model = {'groups': [{'id': 'W', 'kind': 'lie', 'family': 'A', 'rank': 1}],
                 'fields': [{'id': 'H', 'spin': 'scalar', 'representations': {'W': [1]}}]}
        breaking = {'vevs': [{'field': 'H', 'amplitude': 'v',
                              'components': [{'indices': [1], 'coefficient': 1}]}]}
        report, scalar, fermion, gauge, rotations = _sectors(model, breaking)
        rotations['gauge'] = sp.Matrix([[0, -1, 0], [1, 0, 0], [0, 0, 1]])
        action = rotate_lagrangian(report, scalar, fermion, gauge, rotations)
        self.assertEqual(action['status'], 'complete')
        self.assertTrue(any(row['background_terms'] and row['connection_terms'] for row in action['covariant_derivatives']))
        self.assertTrue(any(row['nonlinear_terms'] for row in action['curvatures']))
        params = parameter_symbols(report)
        forms = {row['id']: row for row in action['linear_forms']}
        values_mu, values_nu = sp.Matrix([1, 2, 3]), sp.Matrix([3, 1, 2])

        def evaluate_form(reference, values):
            return sum(parse_expression(term['coefficient'], params)*values[int(term['field'].split('_')[1])]
                       for term in forms[reference]['terms'])

        nonlinear = sp.Matrix([sum(parse_expression(term['coefficient'], params)
                                  *evaluate_form(term['mu_linear_form'], values_mu)
                                  *evaluate_form(term['nu_linear_form'], values_nu)
                                  for term in row['nonlinear_terms']) for row in action['curvatures']])
        old_mu, old_nu = rotations['gauge']*values_mu, rotations['gauge']*values_nu
        expected = sp.zeros(3, 1)
        for bracket in report['broken_lagrangian']['gauge']['gauge_fields'][0]['structure_constants']:
            a, b, c = bracket['a'], bracket['b'], bracket['c']
            expected[c] += params['g_W']*exact(bracket['coefficient'])*(old_mu[a]*old_nu[b]-old_mu[b]*old_nu[a])
        self.assertEqual(nonlinear, expected)
        self.assertTrue(any(row['source_sector'] == 'topological_terms' for row in action['gauge_kinetic']))

    def test_right_and_left_weyl_kinetic_terms_have_same_canonical_sigma(self):
        model = {'groups': [{'id': 'P', 'kind': 'cyclic', 'order': 2}],
                 'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real', 'representations': {'P': 1}},
                            {'id': 'L', 'spin': 'left_weyl', 'representations': {'P': 0}},
                            {'id': 'R', 'spin': 'right_weyl', 'representations': {'P': 0}}]}
        breaking = {'vevs': [{'field': 'S', 'components': [{'indices': [0], 'coefficient': 1}]}]}
        report, scalar, fermion, gauge, rotations = _sectors(model, breaking)
        rotations['fermion'] = sp.Matrix([[sp.I, 1], [sp.I, -1]])/sp.sqrt(2)
        action = rotate_lagrangian(report, scalar, fermion, gauge, rotations)
        forms = {row['id']: row['terms'] for row in action['linear_forms']}
        derivatives = {row['id']: row for row in action['covariant_derivatives']}
        symbols = parameter_symbols(report)
        matrices = [sp.zeros(4) for _ in range(4)]
        for term in action['matter_kinetic']:
            if term['kind'] == 'scalar':
                continue
            left = forms[term['left_linear_form']]
            right = forms[derivatives[term['right_covariant_derivative']]['partial_derivative_of']]
            for a in left:
                for b in right:
                    # Move d(bar n) to the unbarred factor by integration by
                    # parts, then use Grassmann anticommutation: two minus signs.
                    canonical_left, canonical_right = (a, b) if a['conjugated'] else (b, a)
                    self.assertTrue(canonical_left['conjugated'])
                    self.assertFalse(canonical_right['conjugated'])
                    i = 2*int(canonical_left['field'].split('_')[1])+canonical_left['spin']
                    j = 2*int(canonical_right['field'].split('_')[1])+canonical_right['spin']
                    coefficient = parse_expression(term['coefficient'], symbols)
                    coefficient *= parse_expression(a['coefficient'], symbols)*parse_expression(b['coefficient'], symbols)
                    matrices[term['derivative_lorentz_index']][i, j] += coefficient
        bar_sigma = [sp.eye(2), sp.Matrix([[0, -1], [-1, 0]]),
                     sp.Matrix([[0, sp.I], [-sp.I, 0]]), sp.diag(-1, 1)]
        for actual, sigma in zip(matrices, bar_sigma):
            self.assertEqual(actual.applyfunc(sp.simplify), sp.I*sp.kronecker_product(sp.eye(2), sigma))
        report['broken_lagrangian']['conventions'].pop('right_weyl_index_basis')
        with self.assertRaisesRegex(ValueError, 'regenerate'):
            rotate_lagrangian(report, scalar, fermion, gauge, rotations)

    def test_incomplete_parent_is_not_reported_as_full_action_and_budget_is_explicit(self):
        model = {'groups': [], 'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real'}]}
        breaking = {'vevs': [{'field': 'S', 'components': [{'indices': [], 'coefficient': 1}]}]}
        report, scalar, fermion, gauge, rotations = _sectors(model, breaking)
        report['parent_status'] = 'partial'
        action = rotate_lagrangian(report, scalar, fermion, gauge, rotations)
        self.assertEqual(action['status'], 'partial')
        with self.assertRaises(ResourceLimit):
            rotate_lagrangian(report, scalar, fermion, gauge, rotations, max_entries=1)


if __name__ == '__main__':
    unittest.main()
