# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""One UV potential must be used across candidate breaking-chain backgrounds."""
from copy import deepcopy
import unittest

from model_analysis.breaking import break_model
from model_analysis.chain_dynamics import evaluate_chain_dynamics
from model_analysis.chains import find_breaking_chains
from model_analysis.lagrangian import compile_lagrangian


def fixture():
    model = {'groups': [{'id': name, 'kind': 'cyclic', 'order': 2} for name in ('P', 'Q')],
             'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real',
                         'representations': {'P': 1, 'Q': 0}},
                        {'id': 'T', 'spin': 'scalar', 'reality': 'real',
                         'representations': {'P': 0, 'Q': 1}}]}
    vevs = [{'field': field, 'amplitude': 'v_'+field,
             'components': [{'indices': [0, 0], 'coefficient': 1}]} for field in ('S', 'T')]
    early = break_model(model, {'vevs': vevs[:1]})
    endpoint = break_model(model, {'vevs': vevs})
    couplings = {tuple(row['factors']): row['coefficient']
                 for row in endpoint['broken_lagrangian']['local_terms'] if row['kind'] == 'scalar_potential'}
    return early, endpoint, couplings


class ChainDynamicsTests(unittest.TestCase):
    def test_optional_check_is_not_implicitly_enabled(self):
        self.assertEqual(evaluate_chain_dynamics([])['status'], 'not_requested')

    def test_endpoint_tadpoles_do_not_retune_earlier_stage(self):
        early, endpoint, c = fixture()
        point = {'parameters': {'v_S': 1, 'v_T': 1, c['S', 'S', 'S', 'S']: 1,
                                c['T', 'T', 'T', 'T']: 1, c['S', 'S', 'T', 'T']: 1},
                 'solve_tadpoles': [c['S', 'S'], c['T', 'T']]}
        result = evaluate_chain_dynamics([{'id': 'UV', 'reference_only': True},
                                          {'id': 'S_only', 'broken_report': early},
                                          {'id': 'S_and_T', 'broken_report': endpoint}], point)
        self.assertEqual(result['status'], 'complete')
        self.assertEqual(result['assessment'], 'nonstationary_stage_at_common_parameters')
        self.assertEqual(result['common_parameter_point'][c['S', 'S']], '-3')
        self.assertEqual(result['common_parameter_point'][c['T', 'T']], '-3')
        self.assertEqual([row['stationarity']['status'] for row in result['stages']],
                         ['not_satisfied', 'satisfied'])
        self.assertEqual(result['stages'][0]['parameter_values'][c['S', 'S']], '-3')
        self.assertEqual(len(result['stages'][0]['vevs']), 1)
        self.assertEqual(len(result['untested_reference_nodes']), 1)
        self.assertEqual(result['thermal_history'], 'not_tested')

    def test_symbolic_endpoint_amplitude_is_reference_not_an_extra_vev(self):
        early, endpoint, c = fixture()
        original = deepcopy(early)
        point = {'parameters': {c['S', 'S', 'S', 'S']: 1,
                                c['T', 'T', 'T', 'T']: 1, c['S', 'S', 'T', 'T']: 1},
                 'solve_tadpoles': [c['S', 'S'], c['T', 'T']]}
        result = evaluate_chain_dynamics([{'id': 'early', 'broken_report': early},
                                          {'id': 'end', 'broken_report': endpoint}], point)
        self.assertEqual(result['status'], 'conditional')
        early_result = result['stages'][0]
        self.assertEqual(len(early_result['vevs']), 1)
        self.assertIn('v_T', early_result['parameter_values'][c['S', 'S']])
        self.assertTrue(any('v_T' in row['expression'] for row in early_result['stationarity']['equations']))
        self.assertEqual(result['endpoint_tadpole_solution']['status'], 'solved')
        self.assertEqual(early, original)

    def test_single_endpoint_minimum_is_not_a_thermal_history(self):
        _, endpoint, c = fixture()
        point = {'parameters': {'v_S': 1, 'v_T': 1, c['S', 'S', 'S', 'S']: 1,
                                c['T', 'T', 'T', 'T']: 1, c['S', 'S', 'T', 'T']: 0},
                 'solve_tadpoles': [c['S', 'S'], c['T', 'T']]}
        result = evaluate_chain_dynamics([{'id': 'end', 'broken_report': endpoint}], point)
        self.assertEqual(result['assessment'], 'all_tested_stages_stationary_with_nonnegative_quadratic_curvature')
        self.assertEqual(result['tunnelling'], 'not_tested')
        self.assertEqual(result['heavy_field_decoupling'], 'not_tested')

    def test_foreign_parent_duplicate_ids_and_different_parameters_rejected(self):
        early, endpoint, _ = fixture()
        foreign = deepcopy(endpoint)
        foreign['source_model_sha256'] = 'different'
        with self.assertRaises(ValueError):
            evaluate_chain_dynamics([{'id': 'a', 'broken_report': early},
                                     {'id': 'b', 'broken_report': foreign}], {})
        foreign = deepcopy(endpoint)
        foreign['parameters'][0]['type'] = 'complex'
        with self.assertRaises(ValueError):
            evaluate_chain_dynamics([{'id': 'a', 'broken_report': early},
                                     {'id': 'b', 'broken_report': foreign}], {})
        with self.assertRaises(ValueError):
            evaluate_chain_dynamics([{'id': 'a', 'broken_report': early},
                                     {'id': 'a', 'broken_report': endpoint}], {})

    def test_incomplete_scalar_calculation_does_not_certify_chain_vacua(self):
        early, endpoint, _ = fixture()
        result = evaluate_chain_dynamics([{'id': 'early', 'broken_report': early},
                                          {'id': 'end', 'broken_report': endpoint}], {}, max_coordinates=1)
        self.assertEqual(result['status'], 'partial')
        self.assertEqual(result['assessment'], 'incomplete')
        self.assertTrue(all(row['status'] == 'partial' for row in result['stages']))

    def test_chain_search_checks_all_stages_at_the_same_endpoint_point(self):
        _, endpoint, c = fixture()
        uv = endpoint['structured_input']
        ir = {'groups': [], 'fields': [
            {'id': name, 'spin': 'scalar', 'reality': 'real'} for name in ('s', 't')]}
        dynamics = {'parameters': {'v_chain_S_0': 1, 'v_chain_T_0': 1,
                                    c['S', 'S', 'S', 'S']: 1,
                                    c['T', 'T', 'T', 'T']: 1,
                                    c['S', 'S', 'T', 'T']: 1},
                    'solve_tadpoles': [c['S', 'S'], c['T', 'T']]}
        report = find_breaking_chains(uv, ir, {'dynamics': dynamics})
        self.assertEqual(report['status'], 'found')
        self.assertEqual(len(report['chains']), 2)
        checks = report['solutions'][0]['dynamics']
        self.assertEqual(len(checks), 2)
        for check in checks:
            result = check['result']
            self.assertEqual(result['assessment'], 'nonstationary_stage_at_common_parameters')
            self.assertEqual([row['stationarity']['status'] for row in result['stages']],
                             ['not_satisfied', 'satisfied'])
            self.assertEqual(len(result['untested_reference_nodes']), 1)
            self.assertEqual(result['common_parameter_point'][c['S', 'S']], '-3')
            self.assertTrue(all(row['parameter_values'][c['S', 'S']] == '-3'
                                for row in result['stages']))
            self.assertEqual(result['thermal_history'], 'not_tested')

    def test_zero_step_identity_checks_the_actual_zero_background(self):
        uv = {'groups': [], 'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real'}]}
        ir = {'groups': [], 'fields': [{'id': 'renamed', 'spin': 'scalar', 'reality': 'real'}]}
        compiled = compile_lagrangian(uv)
        parameters = {row['coefficient']: int(len(row['factors']) == 1)
                      for row in compiled['local_terms'] if row['kind'] == 'scalar_potential'}
        report = find_breaking_chains(uv, ir, {'dynamics': {'parameters': parameters}})
        self.assertEqual(report['status'], 'found')
        self.assertEqual(len(report['chains'][0]['nodes']), 1)
        result = report['solutions'][0]['dynamics'][0]['result']
        self.assertEqual(result['assessment'], 'nonstationary_stage_at_common_parameters')
        self.assertEqual(len(result['stages']), 1)
        self.assertEqual(result['stages'][0]['vevs'], [])
        self.assertEqual(result['stages'][0]['stationarity']['status'], 'not_satisfied')
        self.assertEqual(result['untested_reference_nodes'], [])


if __name__ == '__main__':
    unittest.main()
