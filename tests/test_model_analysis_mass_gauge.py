# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Independent normalization checks for vector bilinears after symmetry breaking."""

import json
from pathlib import Path
import unittest

import sympy as sp

from model_analysis.breaking import break_model
from model_analysis.lie import ResourceLimit
from model_analysis.mass_gauge import gauge_mass_data, gauge_mass_matrices


EXAMPLES = Path(__file__).resolve().parents[1] / 'model_analysis' / 'examples'


def _read(name):
    return json.loads((EXAMPLES / name).read_text(encoding='utf-8'))


def _vev(field, indices, coefficient=1):
    return {'vevs': [{'field': field, 'amplitude': 'v',
                     'components': [{'indices': indices, 'coefficient': coefficient}]}]}


class GaugeMassTests(unittest.TestCase):
    def test_sm_generalized_masses_and_photon_direction(self):
        broken = break_model(_read('sm_fields.json'), _read('sm_ewsb.json'))
        data = gauge_mass_data(broken)
        self.assertEqual(data['status'], 'complete')
        positions = {(row['factor'], row['generator']): index for index, row in enumerate(data['basis'])}
        weak = [positions['weak', name] for name in ('K0', 'R0', 'I0')]
        hypercharge = positions['Y', 'Q']
        g, gp, v = sp.symbols('g_weak g_Y v', real=True)
        mass, kinetic = data['mass_squared_matrix'], data['kinetic_matrix']
        self.assertEqual(mass.extract(weak, weak), sp.eye(3) * g**2 * v**2)
        self.assertEqual(kinetic.extract(weak, weak), 2 * sp.eye(3))
        self.assertEqual(mass[weak[0], hypercharge], -g * gp * v**2 / 2)
        self.assertEqual(mass[hypercharge, hypercharge], gp**2 * v**2 / 4)
        neutral = [weak[0], hypercharge]
        block = kinetic.extract(neutral, neutral).inv() * mass.extract(neutral, neutral)
        self.assertEqual(sp.factor(block.det()), 0)
        self.assertEqual(sp.expand(block.trace() - (2 * g**2 + gp**2) * v**2 / 4), 0)
        # Q_em = H/2 + Y, and the background enters through g*A*T.
        photon = sp.Matrix([gp, 2*g])
        self.assertEqual(mass.extract(neutral, neutral) * photon, sp.zeros(2, 1))
        self.assertEqual(mass.rank(), 3)

    def test_u1_mixing_is_part_of_generalized_mass_problem(self):
        model = {'groups': [{'id': name, 'kind': 'u1'} for name in ('X', 'Y')],
                 'fields': [{'id': 'S', 'spin': 'scalar', 'representations': {'X': 1, 'Y': 2}}]}
        data = gauge_mass_data(break_model(model, _vev('S', [0, 0])))
        g, h, v, kappa = sp.symbols('g_X g_Y v kappa_1_X_Y', real=True)
        self.assertEqual(data['kinetic_matrix'], sp.Matrix([[1, kappa], [kappa, 1]]))
        expected = 2 * v**2 * sp.Matrix([[g*g, 2*g*h], [2*g*h, 4*h*h]])
        self.assertEqual(data['mass_squared_matrix'], expected)
        generalized = data['kinetic_matrix'].inv() * expected
        self.assertEqual(sp.factor(generalized.det()), 0)
        self.assertEqual(sp.factor(generalized.trace() -
                                   2*v*v*(g*g + 4*h*h - 4*kappa*g*h)/(1-kappa*kappa)), 0)

    def test_real_triplet_prefactor_and_complex_background(self):
        model = {'groups': [{'id': 'G', 'kind': 'lie', 'family': 'A', 'rank': 1}],
                 'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real',
                             'representations': {'G': [2]}}]}
        background = _vev('S', [1], {'root_of_unity': [4, 1]})
        real = gauge_mass_data(break_model(model, background))
        model['fields'][0]['reality'] = 'complex'
        complex_field = gauge_mass_data(break_model(model, background))
        g, v = sp.symbols('g_G v', real=True)
        self.assertEqual(real['mass_squared_matrix'], sp.diag(0, 8*g*g*v*v, 8*g*g*v*v))
        self.assertEqual(complex_field['mass_squared_matrix'], 2 * real['mass_squared_matrix'])

    def test_partial_potential_still_gives_complete_su5_vector_masses(self):
        broken = break_model(_read('su5_adjoint.json'), _read('su5_sm_vev.json'), max_monomials=1)
        self.assertEqual(broken['parent_status'], 'partial')
        data = gauge_mass_data(broken)
        self.assertEqual(data['status'], 'complete')
        self.assertEqual(data['parent_action_status'], 'partial')
        g, v = sp.symbols('g_gut v_GUT', real=True)
        generalized = data['kinetic_matrix'].inv() * data['mass_squared_matrix']
        normalized = generalized / (g*g*v*v)
        self.assertEqual(normalized.eigenvals(), {sp.Integer(0): 12, sp.Integer(25): 12})

    def test_unbroken_gauge_and_missing_shift_are_distinguished(self):
        model = {'groups': [{'id': 'U', 'kind': 'u1'}],
                 'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real'}]}
        report = break_model(model, _vev('S', [0]))
        data = gauge_mass_matrices(report)
        self.assertEqual(data['mass_squared_matrix'], [['0']])
        self.assertEqual(data['kinetic_matrix'], [['1']])
        self.assertEqual(data['status'], 'complete')
        limited = break_model(model, _vev('S', [0]), max_expansion_entries=1)
        unavailable = gauge_mass_matrices(limited)
        self.assertEqual(unavailable['status'], 'partial')
        self.assertIsNone(unavailable['mass_squared_matrix'])
        with self.assertRaises(ResourceLimit):
            gauge_mass_data(report, max_entries=1)


if __name__ == '__main__':
    unittest.main()
