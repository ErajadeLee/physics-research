"""Independent analytic benchmarks for the broken-model spectrum pipeline.

Expected masses below are derived from the displayed invariant potentials,
not from the implementation's component-derivative helpers.
"""

from copy import deepcopy
import json
from pathlib import Path
import os
import unittest

import numpy as np
import sympy as sp

from model_analysis.breaking import break_model
from model_analysis.mass_lagrangian import expand_local_polynomial
from model_analysis.spectrum import analyze_spectrum, spectrum_model


EXAMPLES = Path(__file__).resolve().parents[1] / 'model_analysis' / 'examples'


def _example(name):
    return json.loads((EXAMPLES / name).read_text(encoding='utf-8'))


def _vev(field, indices, coefficient=1):
    return {'vevs': [{'field': field, 'amplitude': 'v',
                     'components': [{'indices': indices, 'coefficient': coefficient}]}]}


def _z2_model():
    return {'groups': [{'id': 'P', 'kind': 'cyclic', 'order': 2}],
            'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real',
                        'representations': {'P': 1}}]}


def _electroweak_model():
    return {'groups': [{'id': 'W', 'kind': 'lie', 'family': 'A', 'rank': 1},
                       {'id': 'Y', 'kind': 'u1'}],
            'fields': [{'id': 'H', 'spin': 'scalar',
                        'representations': {'W': [1], 'Y': '1/2'}}]}


def _real_matrix(rows):
    return np.array([[float(sp.N(sp.sympify(entry))) for entry in row]
                     for row in rows], dtype=float)


class SpectrumIntegrationTests(unittest.TestCase):
    def assertMassesSquared(self, report, sector, expected):
        actual = report['mass_basis'][sector]['mass_squared']
        np.testing.assert_allclose(sorted(actual), sorted(expected), atol=1e-9, rtol=1e-9)

    def test_z2_singlet_tadpole_and_shifted_potential(self):
        # V = c1 S^2 + c2 S^4, S=v+h.  For c2=1/4,v=2, stationarity
        # sets c1=-2 and V=-4 + 4 h^2 + 2 h^3 + h^4/4.
        report = spectrum_model(_z2_model(), _vev('S', [0]),
                                {'parameters': {'v': 2, 'c_V_2': '1/4', 'c_vacuum': 0},
                                 'solve_tadpoles': ['c_V_1']})
        self.assertEqual(report['stationarity']['status'], 'satisfied')
        self.assertEqual(len(report['scalar']['coordinates']), 1)
        np.testing.assert_allclose(_real_matrix(report['scalar']['kinetic_matrix']), [[1]])
        np.testing.assert_allclose(_real_matrix(report['scalar']['mass_squared_matrix']), [[8]])
        self.assertMassesSquared(report, 'scalar', [8])
        self.assertEqual(report['mass_lagrangian']['status'], 'complete')
        polynomial = expand_local_polynomial(report['mass_lagrangian'])
        expected = {(): 4, (('h_0', None, False),)*2: -4,
                    (('h_0', None, False),)*3: -2,
                    (('h_0', None, False),)*4: sp.Rational(-1, 4)}
        self.assertEqual(set(polynomial), set(expected))
        for key, value in expected.items():
            self.assertAlmostEqual(float(polynomial[key]), float(value))

    def test_electroweak_goldstones_and_gauge_normalization(self):
        # H=(0,v/sqrt(2)), V=c1 H^dag H+c2(H^dag H)^2.
        # Compiler generators have trace metric diag(2,2,2), so its g_W
        # corresponds to textbook g2/sqrt(2).
        inverse_sqrt_two = {'cyclotomic_order': 8,
                            'coefficients': [0, '1/2', 0, '-1/2']}
        report = spectrum_model(_electroweak_model(), _vev('H', [1, 0], inverse_sqrt_two),
                                {'parameters': {'v': 2, 'c_V_2': '1/4',
                                                'g_W': '1/2', 'g_Y': '3/10'},
                                 'solve_tadpoles': ['c_V_1']})
        self.assertEqual(report['stationarity']['status'], 'satisfied')
        self.assertEqual(len(report['scalar']['coordinates']), 4)
        self.assertMassesSquared(report, 'scalar', [0, 0, 0, 2])
        self.assertMassesSquared(report, 'gauge', [0, .5, .5, .59])
        self.assertEqual(report['mass_lagrangian']['status'], 'complete')

    def test_non_cartesian_real_triplet_uses_three_real_coordinates(self):
        # Reality map conjugate(T)=(2*T2,-T1,T0/2); metric diag(1,2,4).
        # V=c1(2*T0*T2-T1^2)+c2(2*T0*T2-T1^2)^2.  At T1=i*v,
        # the canonical radial coordinate is sqrt(2)*v.
        model = {'groups': [{'id': 'W', 'kind': 'lie', 'family': 'A', 'rank': 1}],
                 'fields': [{'id': 'T', 'spin': 'scalar', 'reality': 'real',
                             'representations': {'W': [2]}}]}
        report = spectrum_model(model, _vev('T', [1], {'root_of_unity': [4, 1]}),
                                {'parameters': {'v': 2, 'c_V_2': '1/4', 'g_W': '1/2'},
                                 'solve_tadpoles': ['c_V_1']})
        self.assertEqual(len(report['scalar']['coordinates']), 3)
        self.assertEqual(report['stationarity']['status'], 'satisfied')
        self.assertMassesSquared(report, 'scalar', [0, 0, 4])
        self.assertMassesSquared(report, 'gauge', [0, 4, 4])

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_a4_to_z3_has_a_doublet_but_no_goldstone(self):
        # V=c1 sum(x_i^2)+3*c2*x*y*z+c3 sum(i<j,x_i^2*x_j^2)
        #   +c4 sum(x_i^4).  At x=y=z=1,c2=c3=1,c4=2, c1=-15/2;
        # H has diagonal 13 and off-diagonal 7: eigenvalues 6,6,27.
        report = spectrum_model(_example('a4_triplet.json'), _example('a4_z3.json'),
                                {'parameters': {'v': 1, 'c_V_2': 1,
                                                'c_V_3': 1, 'c_V_4': 2},
                                 'solve_tadpoles': ['c_V_1']})
        self.assertEqual(report['stationarity']['status'], 'satisfied')
        np.testing.assert_allclose(_real_matrix(report['scalar']['mass_squared_matrix']),
                                   [[13, 7, 7], [7, 13, 7], [7, 7, 13]], atol=1e-10)
        self.assertMassesSquared(report, 'scalar', [6, 6, 27])
        self.assertMassesSquared(report, 'gauge', [])

    def test_su5_adjoint_stationary_saddle_keeps_twelve_goldstones(self):
        # This benchmark deliberately uses a stationary saddle.  The adjoint
        # branches into 12 broken directions, an octet, a triplet and a singlet.
        # The supplied VEV is diag(1,1,1,-3/2,-3/2).  Negative curvature must
        # remain negative rather than being replaced by an absolute value.
        report = spectrum_model(_example('su5_adjoint.json'), _example('su5_sm_vev.json'),
                                {'parameters': {'v_GUT': '1/2', 'c_V_2': 1,
                                                'c_V_3': 1, 'c_V_4': 1, 'g_gut': 1},
                                 'solve_tadpoles': ['c_V_1']}, max_components=6000)
        self.assertEqual(report['stationarity']['status'], 'satisfied')
        self.assertEqual(len(report['scalar']['coordinates']), 24)
        self.assertMassesSquared(report, 'scalar', [-322.5] + [0]*12 + [98.4375]*8 + [253.125]*3)
        self.assertMassesSquared(report, 'gauge', [0]*12 + [6.25]*12)
        self.assertEqual(report['goldstones']['rank'], 12)
        self.assertEqual(report['goldstones']['ward_identity'], 'verified')
        self.assertEqual(report['vacuum_assessment']['status'], 'unstable_stationary_point')

    def test_complex_yukawa_generates_majorana_mass_and_rotated_bilinear(self):
        # q(S)=2,q(N)=-1 permits S N N and forbids a bare N N mass.
        # The displayed invariant is -2 S N_0 N_1, hence M=-2*y*v;
        # y=(3+4i)/10 and v=2 give the positive Takagi mass 2.
        model = {'groups': [{'id': 'X', 'kind': 'u1'}],
                 'fields': [{'id': 'S', 'spin': 'scalar', 'representations': {'X': 2}},
                            {'id': 'N', 'spin': 'weyl', 'representations': {'X': -1}}]}
        report = spectrum_model(model, _vev('S', [0]),
                                {'parameters': {'v': 2, 'g_X': '1/2', 'c_V_2': '1/4',
                                                'c_Y_1': '3/10+2*I/5', 'c_vacuum': 0},
                                 'solve_tadpoles': ['c_V_1']})
        self.assertEqual(report['stationarity']['status'], 'satisfied')
        self.assertMassesSquared(report, 'scalar', [0, 4])
        self.assertMassesSquared(report, 'gauge', [8])
        self.assertMassesSquared(report, 'fermion', [4])
        self.assertEqual(report['fermion']['status'], 'complete')
        polynomial = expand_local_polynomial(report['mass_lagrangian'])
        bilinear = (('n_0', 0, False), ('n_0', 1, False))
        self.assertAlmostEqual(complex(polynomial[bilinear]).real, -2)
        self.assertAlmostEqual(complex(polynomial[bilinear]).imag, 0)

    def test_nonstationary_background_is_not_promoted_to_vacuum(self):
        report = spectrum_model(_z2_model(), _vev('S', [0]),
                                {'parameters': {'v': 2, 'c_V_1': 0, 'c_V_2': '1/4'}})
        self.assertEqual(report['stationarity']['status'], 'not_satisfied')

    def test_tadpole_in_a_field_without_vev_is_not_ignored(self):
        # V=S^2*T at (S,T)=(v,0) has t_S=0 but t_T=v^2.  Testing only
        # the declared background directions would accept this false vacuum.
        model = {'groups': [],
                 'fields': [{'id': name, 'spin': 'scalar', 'reality': 'real'}
                            for name in ('S', 'T')]}
        broken = break_model(model, _vev('S', []))
        point = {entry['id']: 0 for entry in broken['parameters']}
        term = next(row for row in broken['broken_lagrangian']['local_terms']
                    if sorted(row['factors']) == ['S', 'S', 'T'])
        point.update({term['coefficient']: 1, 'v': 2})
        report = analyze_spectrum(broken, {'parameters': point})
        self.assertEqual(report['stationarity']['status'], 'not_satisfied')
        tadpoles = {row['coordinate']: sp.sympify(row['expression'])
                    for row in report['scalar']['tadpoles']}
        by_field = {row['field']: tadpoles[row['id']]
                    for row in report['scalar']['coordinates']}
        self.assertEqual(by_field, {'S': 0, 'T': 4})

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_partial_parent_does_not_claim_a_complete_spectrum(self):
        broken = break_model(_example('a4_triplet.json'), _example('a4_z3.json'),
                             max_components=1)
        self.assertEqual(broken['parent_status'], 'partial')
        report = analyze_spectrum(broken, {'parameters': {'v': 1}})
        self.assertNotEqual(report['status'], 'complete')
        self.assertNotEqual(report['scalar']['status'], 'complete')

    def test_parameter_validation_does_not_silently_ignore_mistakes(self):
        broken = break_model(_z2_model(), _vev('S', [0]))
        for config in ({'parameters': {'misspelled_coupling': 1}},
                       {'parameters': {'v': '__import__("os").getcwd()'}},
                       {'solve_tadpoles': ['misspelled_coupling']}):
            with self.subTest(config=config), self.assertRaises((ValueError, TypeError)):
                analyze_spectrum(deepcopy(broken), config)


if __name__ == '__main__':
    unittest.main()
