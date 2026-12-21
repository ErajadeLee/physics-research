"""Independent checks against false vacua, aliasing and overclaimed bases."""

import json
from pathlib import Path
import os
import unittest

import sympy as sp

from model_analysis.breaking import break_model
from model_analysis.mass_scalar import build_scalar_sector
from model_analysis.spectrum import analyze_spectrum, spectrum_model


def _singlet():
    return {'groups': [{'id': 'P', 'kind': 'cyclic', 'order': 2}],
            'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real', 'representations': {'P': 1}}]}


def _vev(amplitude='v', indices=None):
    return {'vevs': [{'field': 'S', 'amplitude': amplitude,
                     'components': [{'indices': [0] if indices is None else indices, 'coefficient': 1}]}]}


def _abelian():
    return {'groups': [{'id': 'Y', 'kind': 'u1'}],
            'fields': [{'id': 'S', 'spin': 'scalar', 'representations': {'Y': 1}}]}


class SpectrumEdgeCases(unittest.TestCase):
    def test_vev_name_cannot_alias_an_internal_fluctuation_coordinate(self):
        # The amplitude is a legal user identifier. It must stay independent of
        # the fluctuation with the same printed name during differentiation.
        data = build_scalar_sector(break_model(_singlet(), _vev('s_S_0_0')))
        v, c1, c2 = sp.symbols('s_S_0_0 c_V_1 c_V_2', real=True)
        self.assertEqual(sp.expand(data['tadpoles'][0] - (2*c1*v + 4*c2*v**3)), 0)
        self.assertEqual(sp.expand(data['mass_squared_matrix'][0, 0] - (2*c1 + 12*c2*v**2)), 0)

    def test_exact_small_nonzero_tadpole_is_not_a_stationary_point(self):
        report = spectrum_model(_singlet(), _vev(),
                                {'parameters': {'v': 1, 'c_V_1': '1/1000000000000', 'c_V_2': 0}})
        self.assertEqual(report['stationarity']['status'], 'not_satisfied')
        self.assertEqual(report['vacuum_assessment']['status'], 'not_stationary')

    def test_post_elimination_zero_vev_rejects_stale_symmetry_report(self):
        model = {'groups': [{'id': name, 'kind': 'cyclic', 'order': 2} for name in ('P', 'Q')],
                 'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real',
                             'representations': {'P': 1, 'Q': 0}},
                            {'id': 'T', 'spin': 'scalar', 'reality': 'real',
                             'representations': {'P': 0, 'Q': 1}}]}
        broken = break_model(model, {'vevs': [
            {'field': name, 'amplitude': 'v_'+name, 'components': [{'indices': [0, 0], 'coefficient': 1}]}
            for name in ('S', 'T')]})
        unknown = next(row['coefficient'] for row in broken['broken_lagrangian']['local_terms']
                       if row['factors'] == ['T', 'T'])
        parameters = {row['id']: 0 for row in broken['parameters'] if row['id'] != unknown}
        parameters.update(v_S=unknown, v_T=1)
        with self.assertRaisesRegex(ValueError, 'VEV'):
            analyze_spectrum(broken, {'parameters': parameters, 'solve_tadpoles': [unknown]})

    def test_supplied_basis_receives_the_same_parameter_substitution(self):
        report = spectrum_model(_singlet(), _vev(),
                                {'parameters': {'v': 1, 'c_V_2': '1/4'},
                                 'solve_tadpoles': ['c_V_1'],
                                 'basis': {'scalar': [['2*sqrt(c_V_2)']]}})
        self.assertEqual(report['mass_basis']['scalar']['status'], 'complete')
        self.assertEqual(report['mass_basis']['scalar']['rotation'], [['1']])
        self.assertEqual(report['mass_basis']['scalar']['mass_squared'], ['2'])

    def test_geometric_goldstone_rank_does_not_vanish_with_gauge_coupling(self):
        report = spectrum_model(_abelian(), _vev(),
                                {'parameters': {'v': 1, 'g_Y': 0, 'c_V_2': 1},
                                 'solve_tadpoles': ['c_V_1']})
        self.assertEqual(report['residual_symmetry']['continuous']['broken_gauge_dimension'], 1)
        self.assertEqual(report['goldstones']['rank'], 1)
        self.assertEqual(report['mass_basis']['gauge']['mass_squared'], [0.])

    def test_goldstone_rank_is_invariant_under_nonzero_vev_rescaling(self):
        report = spectrum_model(_abelian(), _vev(),
                                {'parameters': {'v': '1/1000000000000', 'g_Y': 1, 'c_V_2': 1},
                                 'solve_tadpoles': ['c_V_1']})
        self.assertEqual(report['goldstones']['rank'], 1)

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_partial_symbolic_basis_never_gets_verified_label(self):
        examples = Path(__file__).resolve().parents[1] / 'model_analysis' / 'examples'
        model = json.loads((examples / 'a4_triplet.json').read_text(encoding='utf-8'))
        vevs = json.loads((examples / 'a4_z3.json').read_text(encoding='utf-8'))
        # Keep the quadratic invariant while truncating higher invariants, so
        # the incomplete scalar Hessian still depends on an unresolved coupling.
        broken = break_model(model, vevs, max_components=9)
        report = analyze_spectrum(broken)
        self.assertEqual(report['mass_basis']['scalar'].get('representation'), 'implicit_symbolic_basis')
        self.assertNotEqual(report['mass_lagrangian'].get('basis_status'), 'verified')
        self.assertNotEqual(report['status'], 'complete')

    def test_implicit_rotation_name_cannot_alias_model_parameter(self):
        report = spectrum_model(_singlet(), _vev('R_s_0_0'))
        self.assertEqual(report['mass_basis']['scalar'].get('representation'), 'implicit_symbolic_basis')
        self.assertNotEqual(report['mass_basis']['scalar']['rotation'][0][0], 'R_s_0_0')

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_partial_exact_basis_retains_its_domain_conditions(self):
        examples = Path(__file__).resolve().parents[1] / 'model_analysis' / 'examples'
        model = json.loads((examples / 'a4_triplet.json').read_text(encoding='utf-8'))
        vevs = json.loads((examples / 'a4_z3.json').read_text(encoding='utf-8'))
        broken = break_model(model, vevs, max_components=9)
        # This real orthogonal basis is undefined at c_V_1=0. Incomplete
        # potential coverage must not erase that separate basis-domain condition.
        phase = 'c_V_1/sqrt(c_V_1**2)'
        rotation = [[phase if i == j else 0 for j in range(3)] for i in range(3)]
        report = analyze_spectrum(broken, {'basis': {'scalar': rotation}})
        self.assertTrue(report['mass_basis']['scalar']['domain_conditions'])
        self.assertNotEqual(report['mass_lagrangian'].get('basis_status'), 'verified')


if __name__ == '__main__':
    unittest.main()
