# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""End-to-end checks of exact breaking and the resulting classical action."""

from fractions import Fraction
import json
from pathlib import Path
import unittest

from model_analysis.breaking import break_model
from model_analysis.tensors import decode_exact


EXAMPLES = Path(__file__).resolve().parents[1] / 'model_analysis' / 'examples'


def _fixture(name):
    return json.loads((EXAMPLES / name).read_text(encoding='utf-8'))


def _vev(field, *entries):
    return {'vevs': [{'field': field, 'amplitude': 'v',
                     'components': [{'indices': indices, 'coefficient': value} for indices, value in entries]}]}


def _scalar(name, representations, real=False):
    return {'id': name, 'spin': 'scalar', 'representations': representations,
            'reality': 'real' if real else 'complex'}


def _su2(name):
    return {'id': name, 'kind': 'lie', 'family': 'A', 'rank': 1}


class BreakingTests(unittest.TestCase):
    def test_sm_neutral_vev_and_induced_terms(self):
        report = break_model(_fixture('sm_fields.json'), _fixture('sm_ewsb.json'))
        self.assertEqual(report['status'], 'complete')
        self.assertEqual(report['stationarity'], 'not_tested')
        residual = report['residual_symmetry']['continuous']
        self.assertEqual((residual['gauge_dimension'], residual['broken_gauge_dimension']), (9, 3))
        self.assertEqual(residual['algebra']['unchanged_simple_factors'], [{'factor': 'color', 'family': 'A', 'rank': 2}])
        center, = residual['center']
        self.assertEqual({row['factor']: (row['generator'], decode_exact(row['coefficient']))
                          for row in center['coefficients']}, {'weak': ('K0', Fraction(1, 2)), 'Y': ('Q', 1)})
        charges = residual['component_center_charges']['Phi'][center['id']]
        self.assertEqual([row['charge'] for row in charges], [1, 0])
        action = report['broken_lagrangian']
        yukawas = [term for term in action['local_terms'] if term['kind'] == 'yukawa']
        self.assertEqual(len(yukawas), 27)
        self.assertTrue(all(any(row['fluctuation_degree'] == 2 and row['vev_powers'] == {'v': 1}
                                for row in term['polynomial']) for term in yukawas))
        # The electroweak generator combination annihilates the neutral VEV.
        higgs = next(term for term in action['matter_kinetic'] if term['field'] == 'Phi')
        neutral = {row['connection']: decode_exact(row['coefficient'])
                   for row in higgs['background'] if row['generator'] in ('K0', 'Q')}
        self.assertEqual(neutral['A_weak']/2 + neutral['A_Y'], 0)

    def test_target_search_finds_sm_background(self):
        report = break_model(_fixture('sm_fields.json'), _fixture('sm_ewsb_target.json'))
        self.assertEqual(report['target_search']['status'], 'found')
        self.assertEqual(report['residual_symmetry']['continuous']['gauge_dimension'], 9)
        vev, = report['vevs']
        component, = vev['components']
        self.assertEqual((vev['field'], component['indices']), ('Phi', [0, 1, 0]))
        self.assertTrue(report['vev_parameters'][0]['nonzero'])

    def test_diagonal_nonabelian_stabilizer(self):
        model = {'groups': [_su2('L'), _su2('R')],
                 'fields': [_scalar('S', {'L': [1], 'R': [1]})]}
        residual = break_model(model, _vev('S', ([0, 1], 1), ([1, 0], -1)))['residual_symmetry']['continuous']
        self.assertEqual((residual['gauge_dimension'], residual['center_dimension']), (3, 0))
        self.assertEqual(residual['algebra']['new_simple_factors_identified'], [{'family': 'A', 'rank': 1}])
        for generator in residual['generators']:
            self.assertEqual({row['factor'] for row in generator['coefficients']}, {'L', 'R'})

    def test_diagonal_finite_remnant(self):
        model = {'groups': [{'id': name, 'kind': 'cyclic', 'order': 2} for name in ('P', 'Q')],
                 'fields': [_scalar('S', {'P': 1, 'Q': 1}, real=True)]}
        report = break_model(model, _vev('S', ([0, 0], 1)))
        self.assertEqual(report['status'], 'complete')
        discrete = report['residual_symmetry']['discrete']
        self.assertEqual(discrete['embedding']['elements'], [[0, 0], [1, 1]])
        self.assertEqual([factor['intersection_order'] for factor in discrete['factors']], [1, 1])

    def test_charge_two_leaves_a_finite_subgroup(self):
        model = {'groups': [{'id': 'U', 'kind': 'u1', 'charge_unit': '1'}],
                 'fields': [_scalar('S', {'U': 2})]}
        report = break_model(model, _vev('S', ([0], 1)))
        residual = report['residual_symmetry']
        self.assertEqual(residual['continuous']['gauge_dimension'], 0)
        self.assertEqual(residual['abelian_torus']['component_group_order'], 2)
        self.assertEqual(residual['abelian_torus']['embedding']['cyclic_generators'],
                         [{'order': 2, 'parent_turns': ['1/2']}])

    def test_target_requires_a_fixed_direction(self):
        model = {'groups': [_su2('G')], 'fields': [_scalar('S', {'G': [1]})]}
        result = break_model(model, {'target': {'preserve_factors': ['G'], 'fields': ['S']}})
        self.assertEqual(result['status'], 'no_fixed_direction')
        self.assertNotIn('broken_lagrangian', result)

    def test_mixed_finite_compensation_is_explicitly_unresolved(self):
        model = {'groups': [{'id': 'U', 'kind': 'u1'}, {'id': 'P', 'kind': 'cyclic', 'order': 2}],
                 'fields': [_scalar('S', {'U': 1, 'P': 1})]}
        result = break_model(model, _vev('S', ([0, 0], 1)))
        self.assertEqual(result['status'], 'partial')
        self.assertEqual(result['residual_symmetry']['discrete']['mixed_compensations'], 'not_determined')
        self.assertTrue(result['broken_lagrangian']['local_terms'])

    def test_invalid_vevs_are_rejected_and_bounded_expansion_is_partial(self):
        model = {'groups': [], 'fields': [_scalar('S', {}, real=True), {'id': 'N', 'spin': 'weyl'}]}
        for field, indices, value in [('Missing', [], 1), ('N', [], 1), ('S', [0], 1),
                                      ('S', [], 0), ('S', [], {'root_of_unity': [4, 1]})]:
            with self.subTest(field=field, indices=indices, value=value), self.assertRaises(ValueError):
                break_model(model, _vev(field, (indices, value)))
        result = break_model(model, _vev('S', ([], 1)), max_expansion_entries=1)
        self.assertEqual(result['status'], 'partial')
        self.assertEqual(result['broken_lagrangian']['status'], 'partial')


if __name__ == '__main__':
    unittest.main()
