# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Physics-level checks of the Abelian spurion interface."""

import json
from pathlib import Path
import unittest

from model_analysis.spurions import analyze_spurions


EXAMPLES = Path(__file__).resolve().parents[1] / 'model_analysis' / 'examples'


def sample(name):
    return json.loads((EXAMPLES / (name + '.json')).read_text(encoding='utf8'))


def complex_singlet():
    model = {'groups': [], 'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'complex'}]}
    # Leave the two phase-neutral products unconstrained. All other products
    # disappear at the symmetric point, restoring the full phase of S.
    couplings = {'linear': ['S'], 'mass': ['S']*2, 'triple': ['S']*3, 'four': ['S']*4,
                 'mixed3': ['~S', 'S', 'S'], 'mixed4': ['~S', 'S', 'S', 'S']}
    config = {'couplings': couplings, 'set_to_zero': [k for k in couplings if k != 'linear'],
              'spurions': ['linear'],
              'targets': [{'id': 'square', 'factors': ['S', 'S']},
                          {'id': 'conjugate', 'factors': ['~S']*3}]}
    return model, config


class SpurionTests(unittest.TestCase):
    def check_certificates(self, report):
        """Check every returned power by reconstructing the field-level phase."""
        self.assertEqual(json.loads(json.dumps(report)), report)
        by_name = {b['id']: b for b in report['spurions']}
        for target in report['targets']:
            for stage in ('action', 'vacuum'):
                basis, result = report[stage], target[stage]
                if result['status'] != 'found':
                    continue
                self.assertEqual(result['protected_at_zero'], result['minimum_degree'] > 0)
                self.assertEqual(len(result['solutions']), len(result['monomials']))
                for powers, terms in zip(result['solutions'], result['monomials']):
                    self.assertEqual(sum(terms.values()), result['minimum_degree'])
                    self.assertEqual([terms.get(x, 0) for x in basis['column_order']], powers)
                    net = list(target['row'])
                    for name, n in terms.items():
                        block = by_name[name.removeprefix('~')]
                        sign = 1 if name.startswith('~') else -1
                        net = [v + sign*n*q for v, q in zip(net, block['row'])]
                    for axis in basis['axes']:
                        phase = sum(a*b for a, b in zip(axis['charges'], net))
                        self.assertEqual(phase % axis['modulus'] if axis['modulus'] else phase, 0)

    def test_scalar_sextic_requires_conjugate_of_the_listed_coefficient(self):
        for case in ('ma', 'st'):
            with self.subTest(case=case):
                model, config = sample(case+'_symmetry_fields'), sample(case+'_spurion_config')
                report = analyze_spurions(model, config)
                self.assertEqual(report['status'], 'complete')
                self.check_certificates(report)
                self.assertEqual(report['targets'][0]['id'], 'scalar_sextic')
                self.assertEqual(report['targets'][0]['declared_invariant_count'], 1)
                for stage in ('action', 'vacuum'):
                    result = report['targets'][0][stage]
                    self.assertEqual(result['monomials'], [{'~lambda5': 1}])
                    self.assertTrue(report['spurions'][0][stage]['charged_at_zero'])
                    self.assertEqual(result['witness']['type'], 'continuous')
                q = report['targets'][0]['vacuum']['witness']['charges']
                self.assertTrue(all(q[field] == 0 for field in config['vev_fields']))
                self.assertEqual(report['targets'][0]['vacuum']['witness']['character'], -2*q['eta'])
                self.assertNotEqual(q['eta'], 0)

    def test_reversing_the_alias_reverses_the_conjugation(self):
        config = sample('st_spurion_config')
        config['couplings'] = {'x': ['Phi', '~eta', '~eta', 'Phi']}
        config['spurions'] = ['x']
        report = analyze_spurions(sample('st_symmetry_fields'), config)
        self.assertEqual(report['targets'][0]['action']['monomials'], [{'x': 1}])
        self.check_certificates(report)

    def test_two_independent_continuous_selection_rules(self):
        report = analyze_spurions(sample('mixed_spurion_fields'), sample('mixed_spurion_config'))
        mixed, neutral = report['targets']
        self.assertEqual(mixed['action']['minimum_degree'], 2)
        self.assertEqual(mixed['action']['monomials'], [{'a': 1, '~b': 1}])
        self.assertEqual(neutral['action']['monomials'], [{}])
        self.assertEqual(neutral['action']['minimum_degree'], 0)
        self.assertIsNone(neutral['action']['witness'])
        self.check_certificates(report)

    def test_repeated_power_and_frozen_background(self):
        model, config = complex_singlet()
        report = analyze_spurions(model, {**config, 'vev_fields': ['S']})
        square, conjugate = report['targets']
        self.assertEqual(square['action']['monomials'], [{'linear': 2}])
        self.assertEqual(conjugate['action']['monomials'], [{'~linear': 3}])
        self.assertEqual(square['vacuum']['monomials'], [{}])
        self.assertFalse(report['spurions'][0]['vacuum']['charged_at_zero'])
        self.check_certificates(report)

    def test_even_spurion_cannot_source_odd_product(self):
        model, config = complex_singlet()
        config['spurions'] = ['mass']
        config['set_to_zero'] = [name for name in config['couplings'] if name != 'mass']
        report = analyze_spurions(model, config)
        self.assertEqual(report['status'], 'complete')
        square, conjugate = report['targets']
        self.assertEqual(square['action']['minimum_degree'], 1)
        self.assertEqual(conjugate['action']['status'], 'impossible')
        self.assertIsNone(conjugate['action']['minimum_degree'])
        self.assertTrue(conjugate['action']['protected_at_zero'])

    def test_sign_residue_and_all_equal_minima(self):
        config = {**sample('real_sign_config'), 'spurions': ['linear', 'cubic'], 'vev_fields': ['S']}
        model = sample('real_sign_fields')
        report = analyze_spurions(model, config)
        result = report['targets'][0]
        self.assertEqual(result['action']['witness']['denominator'], 2)
        self.assertCountEqual(result['action']['monomials'], [{'linear': 1}, {'cubic': 1}])
        self.assertEqual(result['vacuum']['minimum_degree'], 0)
        self.check_certificates(report)
        limited = analyze_spurions(model, config, max_solutions=1)
        self.assertEqual(limited['status'], 'partial')
        row = limited['targets'][0]['action']
        self.assertEqual(row['minimum_degree'], 1)
        self.assertFalse(row['solutions_complete'])
        self.assertEqual(len(row['monomials']), 1)

    def test_statuses_distinguish_absent_invariant_and_uncertain_count(self):
        config = sample('mixed_spurion_config')
        config['targets'] = [{'id': 'single', 'factors': ['X']}, {'id': 'big', 'factors': ['X']*9}]
        report = analyze_spurions(sample('mixed_spurion_fields'), config)
        self.assertEqual(report['status'], 'partial')
        first, second = report['targets']
        self.assertEqual(first['action']['status'], 'invalid_target')
        self.assertEqual(second['action']['status'], 'undetermined')
        for target in report['targets']:
            self.assertIsNone(target['action']['protected_at_zero'])
            self.assertIsNone(target['action']['minimum_degree'])

    def test_incomplete_search_does_not_claim_prohibition(self):
        model, config = complex_singlet()
        limited = analyze_spurions(model, config, max_degree=2)
        self.assertEqual(limited['status'], 'partial')
        self.assertEqual(limited['targets'][0]['action']['minimum_degree'], 2)
        self.assertEqual(limited['targets'][1]['action']['status'], 'undetermined')
        self.assertIsNone(limited['targets'][1]['action']['minimum_degree'])
        for limit in ({'max_operations': 1}, {'max_monomials': 1}):
            with self.subTest(limit=limit):
                report = analyze_spurions(model, config, **limit)
                self.assertEqual(report['status'], 'partial')
                self.assertEqual(report['targets'], [])

    def test_invalid_configurations(self):
        model, config = complex_singlet()
        for bad in ({'spurions': []}, {'spurions': ['four']}, {'spurions': ['nonexistent']},
                    {'spurions': ['linear', 'linear']}, {'targets': []}, {'couplings': []},
                    {'unknown': True}, {'set_to_zero': 'missing'}):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                analyze_spurions(model, {**config, **bad})
        for bad in ({'max_degree': False}, {'max_solutions': 0}, {'max_degree': -1}):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                analyze_spurions(model, config, **bad)


if __name__ == '__main__':
    unittest.main()
