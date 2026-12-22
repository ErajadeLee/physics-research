# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Mass-basis reconstruction, degeneracy and invalid-input regression checks."""

import json
import unittest

import numpy as np
import sympy as sp

from model_analysis.lie import ResourceLimit
from model_analysis.mass_diagonalize import (
    diagonalize_bosons, diagonalize_fermions,
    numerical_boson_arrays, numerical_fermion_arrays, validate_exact_basis,
)


class MassBasisTests(unittest.TestCase):
    def test_generalized_boson_basis_reconstructs_nontrivial_metric(self):
        metric = np.array([[4., 1.], [1., 2.]])
        hessian = np.array([[12., -2.], [-2., 3.]])
        result = numerical_boson_arrays(hessian, metric)
        rotation = result['rotation']
        np.testing.assert_allclose(rotation.T @ metric @ rotation, np.eye(2), atol=1e-12)
        np.testing.assert_allclose(rotation.T @ hessian @ rotation, np.diag(result['mass_squared']), atol=1e-12)
        np.testing.assert_allclose(np.sort(np.linalg.eigvals(np.linalg.solve(metric, hessian))),
                                   result['mass_squared'], atol=1e-12)
        self.assertEqual(result['curvature'], 'positive_definite')
        self.assertIn('requires_', result['vacuum_stability'])

    def test_negative_curvature_is_not_clipped_into_a_massless_particle(self):
        result = numerical_boson_arrays(np.diag([-4., 0., 9.]))
        self.assertEqual(result['masses'], [None, 0., 3.])
        self.assertEqual(result['curvature'], 'negative_directions')
        np.testing.assert_array_equal(result['mass_squared'], [-4., 0., 9.])

    def test_complex_degenerate_takagi_and_nullspace(self):
        random = np.random.default_rng(456)
        for spectrum in ([0., 0., 2., 2., 2., 10.], [3.] * 7, [0.] * 5, [1e-6, 1., 1., 1e3]):
            n = len(spectrum)
            original, _ = np.linalg.qr(random.normal(size=(n, n)) + 1j * random.normal(size=(n, n)))
            mass = original.conj() @ np.diag(spectrum) @ original.conj().T
            result = numerical_fermion_arrays(mass)
            rotation = result['rotation']
            np.testing.assert_allclose(rotation.conj().T @ rotation, np.eye(n), atol=2e-10)
            np.testing.assert_allclose(rotation.T @ mass @ rotation, np.diag(spectrum), atol=2e-10)
            np.testing.assert_allclose(result['masses'], spectrum, atol=2e-10)

    def test_complex_kinetic_metric_and_takagi_congruence(self):
        metric = np.array([[2., 0.3j], [-0.3j, 1.]])
        mass = np.array([[1. + 2.j, 3. - 1.j], [3. - 1.j, -4. + 0.5j]])
        result = numerical_fermion_arrays(mass, metric)
        rotation = result['rotation']
        np.testing.assert_allclose(rotation.conj().T @ metric @ rotation, np.eye(2), atol=1e-12)
        np.testing.assert_allclose(rotation.T @ mass @ rotation, np.diag(result['masses']), atol=1e-12)
        self.assertTrue(np.all(result['masses'] >= 0))
        # Transforming back checks the transpose/conjugate conventions explicitly.
        inverse = np.linalg.inv(rotation)
        np.testing.assert_allclose(inverse.T @ np.diag(result['masses']) @ inverse, mass, atol=1e-12)

    def test_large_degenerate_takagi_block(self):
        random = np.random.default_rng(94)
        n = 64
        spectrum = np.concatenate((np.zeros(16), np.ones(24), np.full(16, 7.), np.arange(8.) + 10.))
        columns, _ = np.linalg.qr(random.normal(size=(n, n)) + 1j * random.normal(size=(n, n)))
        mass = columns.conj() @ np.diag(spectrum) @ columns.conj().T
        result = numerical_fermion_arrays(mass)
        np.testing.assert_allclose(result['masses'], spectrum, atol=1e-11)
        np.testing.assert_allclose(result['rotation'].T @ mass @ result['rotation'], np.diag(spectrum), atol=1e-11)

    def test_empty_sectors_and_json_serialization(self):
        for call in (diagonalize_bosons, diagonalize_fermions):
            self.assertEqual(call([])['rotation'], [])
            json.dumps(call([]), allow_nan=False)
        result = diagonalize_fermions([[1j]])
        self.assertIsInstance(result['rotation'][0][0], dict)
        json.dumps(result, allow_nan=False)

    def test_symbolic_inputs_require_only_parameters_actually_used(self):
        m = sp.Symbol('m', real=True)
        matrix = sp.diag(m, 2)
        self.assertEqual(diagonalize_bosons(matrix)['missing_parameters'], ['m'])
        result = diagonalize_bosons(matrix, substitutions={'m': 3, 'irrelevant': 99})
        self.assertEqual(result['mass_squared'], [2., 3.])
        self.assertEqual(diagonalize_fermions(sp.Matrix([[m]]), substitutions={m: -3})['masses'], [3.])

    def test_invalid_metrics_symmetries_and_resource_limit(self):
        for kinetic in (np.diag([1., -1.]), np.diag([1., 0.]), np.diag([1., 1e-16])):
            with self.assertRaises(ValueError):
                numerical_boson_arrays(np.eye(2), kinetic)
        with self.assertRaisesRegex(ValueError, 'symmetric'):
            numerical_fermion_arrays([[1., 2.], [0., 1.]])
        with self.assertRaisesRegex(ValueError, 'real'):
            numerical_boson_arrays([[1j]])
        with self.assertRaisesRegex(ValueError, 'nonfinite'):
            numerical_boson_arrays([[float('nan')]])
        with self.assertRaises(ResourceLimit):
            numerical_fermion_arrays(np.eye(3), max_dimension=2)
        with self.assertRaises(ValueError):
            numerical_boson_arrays([[1]], tolerance=float('nan'))
        with self.assertRaisesRegex(ArithmeticError, 'overflowed'):
            numerical_fermion_arrays([[1e200]])
        x = sp.Symbol('x')
        with self.assertRaises(ResourceLimit):
            diagonalize_bosons(sp.diag(x, x, x), max_dimension=2)
        with self.assertRaises(ValueError):
            diagonalize_bosons(sp.Matrix([[x]]), substitutions={'x': '2'})

    def test_exact_boson_basis_checks_normalization_and_diagonal(self):
        a, b = sp.symbols('a b', real=True)
        metric = sp.diag(4, 9)
        hessian = sp.diag(4*a, 9*b)
        rotation = sp.diag(sp.Rational(1, 2), sp.Rational(1, 3))
        result = validate_exact_basis(hessian, metric, rotation)
        self.assertEqual(result['status'], 'complete')
        self.assertEqual(result['mass_squared'], ['a', 'b'])
        with self.assertRaisesRegex(ValueError, 'canonically'):
            validate_exact_basis(hessian, metric, sp.eye(2))
        with self.assertRaisesRegex(ValueError, 'diagonalize'):
            validate_exact_basis(sp.Matrix([[2, 1], [1, 2]]), sp.eye(2), sp.eye(2))

    def test_exact_takagi_signs_and_phases(self):
        mass = sp.Matrix([[-3]])
        result = validate_exact_basis(mass, sp.eye(1), sp.Matrix([[sp.I]]), kind='fermion')
        self.assertEqual(result['masses'], ['3'])
        with self.assertRaisesRegex(ValueError, 'nonnegative'):
            validate_exact_basis(mass, sp.eye(1), sp.eye(1), kind='fermion')
        symbolic = sp.Symbol('m', real=True)
        conditional = validate_exact_basis(sp.Matrix([[symbolic]]), sp.eye(1), sp.eye(1), kind='fermion')
        self.assertEqual(conditional['status'], 'conditional')
        self.assertEqual(conditional['nonnegative_conditions'], ['m >= 0'])
        positive = sp.Symbol('m', nonnegative=True)
        self.assertEqual(validate_exact_basis(sp.Matrix([[positive]]), sp.eye(1), sp.eye(1),
                                             kind='fermion')['status'], 'complete')

    def test_exact_basis_preserves_required_nonsingular_domain(self):
        scale = sp.Symbol('a', real=True)
        result = validate_exact_basis(sp.Matrix([[scale**2]]), sp.Matrix([[scale**2]]),
                                      sp.Matrix([[1 / scale]]))
        self.assertEqual(result['status'], 'conditional')
        self.assertEqual(result['domain_conditions'], ['Ne(a, 0)'])
        with self.assertRaisesRegex(ValueError, 'expression strings'):
            validate_exact_basis([['1']], [[1]], [[1]])


if __name__ == '__main__':
    unittest.main()
