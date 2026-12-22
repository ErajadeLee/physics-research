# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Input and coverage checks for the user-facing symmetry workflow."""
import unittest
import json
from pathlib import Path

from model_analysis.symmetries import analyze_symmetries

EX = Path(__file__).resolve().parents[1] / 'model_analysis' / 'examples'


def sample(name):
    return json.loads((EX / (name+'.json')).read_text(encoding='utf-8'))


class UserWorkflowTests(unittest.TestCase):
    def test_baseline_disabled_and_restricted_search(self):
        fields, config = sample('st_symmetry_fields'), sample('st_symmetry_config')
        disabled = analyze_symmetries(fields, {**config, 'set_to_zero': ['lambda5'], 'probe': []})
        self.assertEqual(disabled['vacuum']['additional']['rank'], 2)
        self.assertEqual(disabled['protection'][0]['minimum_size'], 0)
        limited = analyze_symmetries(fields, {**config, 'search_blocks': ['portal']})
        self.assertEqual(limited['protection'][0]['status'], 'not_established')
        self.assertEqual(limited['naturalness'][1]['invariant_count'], 2)
        self.assertFalse(limited['protection'][0]['charged_under_known_phases'])

    def test_one_coefficient_does_not_remove_a_whole_flavour_matrix(self):
        model = {'groups': [], 'fields': [{'id': 'n', 'spin': 'weyl', 'flavours': 2}]}
        report = analyze_symmetries(model, {'couplings': {'mass': ['n','n']}})
        self.assertEqual(report['naturalness'][0]['invariant_count'], 3)
        self.assertEqual(report['naturalness'][0]['status'], 'enhanced')
        self.assertEqual(report['naturalness'][0]['single_coefficient_status'], 'no_enhancement')

    def test_declared_selection_rule_and_vacuum(self):
        model = {'groups': [{'kind':'cyclic', 'id':'P', 'order': 2}],
                 'fields': [{'id':'s','spin':'scalar','reality':'real','representations':{'P':1}}]}
        config = {'targets':[{'id':'odd', 'factors':['s']}]}
        result = analyze_symmetries(model, config)
        self.assertEqual(result['action']['additional']['finite'], [])
        self.assertTrue(result['protection'][0]['charged_under_known_phases'])
        self.assertEqual(result['protection'][0]['minimum_size'], 0)
        broken = analyze_symmetries(model, {**config,'vev_fields':['s']})
        self.assertFalse(broken['protection'][0]['solutions'])

    def test_duplicate_alias_and_invalid_inputs(self):
        singlet = {'groups': [], 'fields': [{'id': 's', 'spin': 'scalar'}]}
        for config in ({'couplings': {'a':['s'], 'b':['~s']}}, {'couplings':{'a':['unknown']}},
                       {'vev_fields':['bad']}, {'couplings':{'s1':['s']}, 'set_to_zero':['s1'], 'probe':['s1']},
                       {'targets':[{'id':'t','factors':['s'],'misspelt':True}]}, {'search_block':[]},
                       {'targets':[{'id':'t','factors':['s']}]*2}):
            with self.subTest(config=config), self.assertRaises(ValueError):
                analyze_symmetries(singlet, config)
        for limits in ({'max_trials':False}, {'max_operations':0}, {'max_removed':-1}):
            with self.subTest(limits=limits), self.assertRaises(ValueError):
                analyze_symmetries(singlet, **limits)
        result = analyze_symmetries(singlet, max_operations=1)
        self.assertEqual(result['status'], 'partial')
        self.assertFalse(result['protection'])

    def test_first_success_before_truncated_minimum_layer(self):
        model = {'groups': [], 'fields': [{'id': x, 'spin':'weyl'} for x in ('n','m')]}
        config = {'couplings': {'nn':['n','n'], 'nm':['n','m'], 'mm':['m','m']},
                  'targets':[{'id':'mixed', 'factors':['n','m']}],
                  'search_blocks':['nm','nn','mm']}
        result = analyze_symmetries(model, config, max_trials=2)
        self.assertEqual(result['status'], 'partial')
        target = result['protection'][0]
        self.assertEqual(target['minimum_size'], 1)
        self.assertFalse(target['minimum_layer_complete'])
        self.assertEqual(target['solutions'][0]['set_to_zero'], ['nm'])
