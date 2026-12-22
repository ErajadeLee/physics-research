# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""End-to-end checks of fermion masses and Yukawas in the returned action."""

from collections import defaultdict
from copy import deepcopy
import unittest

import numpy as np
import sympy as sp

from model_analysis.breaking import break_model
from model_analysis.mass_common import parse_expression
from model_analysis.mass_lagrangian import expand_local_polynomial
from model_analysis.spectrum import analyze_spectrum, spectrum_model


MODEL = {'groups': [], 'fields': [
    {'id': 'S', 'spin': 'scalar', 'reality': 'real'},
    {'id': 'N', 'spin': 'weyl', 'flavours': 2},
]}
BACKGROUND = {'vevs': [{'field': 'S', 'amplitude': 'v', 'components': [
    {'indices': [], 'coefficient': 1},
]}]}


def _rotation(matrix):
    return np.array([[complex(entry['re'], entry['im']) if isinstance(entry, dict)
                      else complex(parse_expression(entry)) for entry in row] for row in matrix])


def _weyl_polynomial(matrix, scalar=None):
    """Independent canonical expansion of -1/2 chi.T epsilon M chi+h.c."""
    result = {}
    prefix = () if scalar is None else ((scalar, None, False),)
    for i in range(matrix.rows):
        for j in range(i, matrix.cols):
            value = matrix[i, j]
            if value == 0:
                continue
            for conjugated in (False, True):
                coefficient = sp.conjugate(value) if conjugated else -value
                result[prefix+((f'n_{i}', 0, conjugated), (f'n_{j}', 1, conjugated))] = coefficient
                if i != j:
                    result[prefix+((f'n_{i}', 1, conjugated), (f'n_{j}', 0, conjugated))] = -coefficient
    return result


def _kinetic_coefficients(action):
    """Read derivative coefficients, applying Grassmann IBP for right sources."""
    symbols = {row['id']: sp.Symbol(row['id'], real=True) if row['type'] == 'real'
               else sp.Symbol(row['id']) for row in action['symbols']}
    forms = {row['id']: row['terms'] for row in action['linear_forms']}
    derivatives = {row['id']: row for row in action['covariant_derivatives']}
    result = defaultdict(lambda: sp.S.Zero)
    for term in action['matter_kinetic']:
        if term['kind'] == 'scalar':
            continue
        derivative = derivatives[term['right_covariant_derivative']]
        for left in forms[term['left_linear_form']]:
            for right in forms[derivative['partial_derivative_of']]:
                value = (parse_expression(term['coefficient'], symbols)
                         * parse_expression(left['coefficient'], symbols)
                         * parse_expression(right['coefficient'], symbols))
                if left['conjugated'] and not right['conjugated']:
                    dagger, plain = left, right
                elif right['conjugated'] and not left['conjugated']:
                    # Integral chi d(chi*) = -Integral d(chi) chi*
                    #                      = +Integral chi* d(chi).
                    dagger, plain = right, left
                else:
                    raise AssertionError('A kinetic term must have one conjugated Weyl factor.')
                key = (dagger['field'], dagger['spin'], plain['field'], plain['spin'],
                       term['derivative_lorentz_index'])
                result[key] += value
    return result


class FermionSpectrumIntegrationTests(unittest.TestCase):
    def test_complex_numeric_takagi_rotates_every_yukawa_and_quadratic_term(self):
        configuration = {
            'parameters': {'v': 1, 'c_V_2': 2, 'c_V_3': 0, 'c_V_4': 1,
                           'c_M_1': '1+I', 'c_M_2': '2-I', 'c_M_3': '-1+2*I',
                           'c_Y_1': '1/3+I', 'c_Y_2': '1-I/2', 'c_Y_3': '-2/3+I/4'},
            'solve_tadpoles': ['c_V_1'],
        }
        report = spectrum_model(MODEL, BACKGROUND, configuration)
        self.assertEqual(report['status'], 'complete')
        self.assertEqual(report['stationarity']['status'], 'satisfied')
        self.assertEqual(report['tadpole_solution']['solutions'], {'c_V_1': '-8'})
        self.assertEqual(report['mass_lagrangian']['basis_status'], 'verified')
        fermion_basis = report['mass_basis']['fermion']
        unitary = _rotation(fermion_basis['rotation'])
        self.assertTrue(np.all(np.abs(unitary) > .1))
        self.assertTrue(np.all(np.abs(unitary.imag) > .1))
        diagonal = sp.diag(*fermion_basis['masses'])
        yukawa = np.array([[-2*(1/3+1j), -(1-.5j)], [-(1-.5j), -2*(-2/3+.25j)]])
        transformed_yukawa = sp.Matrix(unitary.T @ yukawa @ unitary)
        self.assertGreater(abs(complex(transformed_yukawa[0, 1])), .1)
        expected = {**_weyl_polynomial(diagonal), **_weyl_polynomial(transformed_yukawa, 'h_0')}
        action = expand_local_polynomial(report['mass_lagrangian'])
        actual = {monomial: value for monomial, value in action.items()
                  if any(field.startswith('n_') for field, _, _ in monomial)}
        for monomial in actual.keys() | expected.keys():
            with self.subTest(monomial=monomial):
                error = abs(complex(sp.N(actual.get(monomial, 0)-expected.get(monomial, 0))))
                self.assertLess(error, 1e-11)
        json_mass = np.array([[complex(parse_expression(value)) for value in row]
                             for row in report['fermion']['mass_matrix']])
        np.testing.assert_allclose(unitary.T @ json_mass @ unitary,
                                   np.diag(fermion_basis['masses']), atol=1e-12)

    def test_supplied_exact_complex_basis_preserves_exact_rotated_action(self):
        configuration = {
            'parameters': {'v': 1, 'c_V_2': 2, 'c_V_3': 0, 'c_V_4': 1,
                           'c_M_1': '-1/4-I', 'c_M_2': '-1+11*I/2', 'c_M_3': '-3/4+I',
                           'c_Y_1': '1+I', 'c_Y_2': '1-2*I', 'c_Y_3': '-I'},
            'solve_tadpoles': ['c_V_1'],
            'basis': {'scalar': [['1']],
                      'fermion': [['sqrt(2)/2', 'I*sqrt(2)/2'], ['I*sqrt(2)/2', 'sqrt(2)/2']]},
        }
        broken = break_model(MODEL, BACKGROUND)
        report = analyze_spectrum(broken, configuration)
        self.assertEqual(report['status'], 'complete')
        self.assertEqual(report['mass_basis']['fermion']['masses'], ['2', '5'])
        self.assertEqual(report['mass_basis']['fermion']['verification']['arithmetic'], 'exact')
        unitary = sp.Matrix([[1, sp.I], [sp.I, 1]]) / sp.sqrt(2)
        yukawa = sp.Matrix([[-2-2*sp.I, -1+2*sp.I], [-1+2*sp.I, 2*sp.I]])
        expected = {**_weyl_polynomial(sp.diag(2, 5)),
                    **_weyl_polynomial(sp.simplify(unitary.T*yukawa*unitary), 'h_0')}
        action = expand_local_polynomial(report['mass_lagrangian'])
        actual = {monomial: value for monomial, value in action.items()
                  if any(field.startswith('n_') for field, _, _ in monomial)}
        for monomial in actual.keys() | expected.keys():
            with self.subTest(monomial=monomial):
                self.assertEqual(sp.simplify(actual.get(monomial, 0)-expected.get(monomial, 0)), 0)

    def test_explicit_right_weyl_keeps_full_canonical_lorentz_kinetic_operator(self):
        model = {'groups': [{'id': 'U', 'kind': 'u1', 'role': 'global'}], 'fields': [
            {'id': 'S', 'spin': 'scalar', 'reality': 'real', 'representations': {'U': 0}},
            {'id': 'L', 'spin': 'left_weyl', 'representations': {'U': 1}},
            {'id': 'R', 'spin': 'right_weyl', 'representations': {'U': 1}},
        ]}
        background = {'vevs': [{'field': 'S', 'amplitude': 'v', 'components': [
            {'indices': [0], 'coefficient': 1},
        ]}]}
        configuration = {
            'parameters': {'v': 1, 'c_V_2': 2, 'c_V_3': 0, 'c_V_4': 1,
                           'c_M_1': '1+I', 'c_Y_1': '1/2-I/5'},
            'solve_tadpoles': ['c_V_1'],
        }
        broken = break_model(model, background)
        report = analyze_spectrum(broken, configuration)
        self.assertEqual(report['status'], 'complete')
        np.testing.assert_allclose(report['mass_basis']['fermion']['masses'], [1.7, 1.7], atol=1e-12)
        actual = _kinetic_coefficients(report['mass_lagrangian'])
        barsigma = [sp.eye(2), sp.Matrix([[0, -1], [-1, 0]]),
                    sp.Matrix([[0, sp.I], [-sp.I, 0]]), sp.diag(-1, 1)]
        expected = {(f'n_{i}', a, f'n_{i}', b, mu): sp.I*matrix[a, b]
                    for mu, matrix in enumerate(barsigma) for i in range(2)
                    for a in range(2) for b in range(2)}
        for key in actual.keys() | expected.keys():
            with self.subTest(kinetic=key):
                self.assertLess(abs(complex(sp.N(actual.get(key, 0)-expected.get(key, 0)))), 1e-12)
        local = expand_local_polynomial(report['mass_lagrangian'])
        mass_terms = {key: value for key, value in local.items()
                      if len(key) == 2 and all(field.startswith('n_') for field, _, _ in key)}
        expected_mass = _weyl_polynomial(sp.diag(*report['mass_basis']['fermion']['masses']))
        for key in mass_terms.keys() | expected_mass.keys():
            self.assertLess(abs(complex(sp.N(mass_terms.get(key, 0)-expected_mass.get(key, 0)))), 1e-12)
        legacy = deepcopy(broken)
        del legacy['broken_lagrangian']['conventions']['right_weyl_index_basis']
        with self.assertRaisesRegex(ValueError, 'Regenerate'):
            analyze_spectrum(legacy, configuration)


if __name__ == '__main__':
    unittest.main()
