# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Independent endpoint, search-coverage and input checks for chain finding."""

import unittest

from model_analysis.chains import find_breaking_chains


def _two_parities():
    uv = {'groups': [{'id': 'P', 'kind': 'cyclic', 'order': 2},
                     {'id': 'Q', 'kind': 'cyclic', 'order': 2}],
          'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real', 'representations': {'P': 1, 'Q': 0}},
                     {'id': 'T', 'spin': 'scalar', 'reality': 'real', 'representations': {'P': 0, 'Q': 1}}]}
    ir = {'groups': [], 'fields': [{'id': 's', 'spin': 'scalar', 'reality': 'real'},
                                  {'id': 't', 'spin': 'scalar', 'reality': 'real'}]}
    return uv, ir


class ChainEdgeCases(unittest.TestCase):
    def test_identity_connection_needs_no_scalar_or_nonzero_vev(self):
        uv = {'groups': [{'id': 'U', 'kind': 'u1', 'charge_unit': '1'}],
              'fields': [{'id': 'N', 'spin': 'weyl', 'representations': {'U': 1}}]}
        ir = {'groups': [{'id': 'X', 'kind': 'u1', 'charge_unit': '1'}],
              'fields': [{'id': 'renamed', 'spin': 'weyl', 'representations': {'X': 1}}]}
        result = find_breaking_chains(uv, ir)
        self.assertEqual(result['status'], 'found')
        solution = result['solutions'][0]
        self.assertEqual(len(solution['nodes']), 1)
        self.assertEqual(solution['nodes'][0]['vevs'], [])
        self.assertEqual(solution['chains'], [['N0']])
        self.assertEqual(solution['endpoint_match']['status'], 'matched')

    def test_no_target_fixed_scalar_is_not_a_chain_even_when_fields_branch(self):
        uv = {'groups': [{'id': 'G', 'kind': 'lie', 'family': 'A', 'rank': 1}],
              'fields': [{'id': 'H', 'spin': 'scalar', 'representations': {'G': [1]}}]}
        ir = {'groups': [{'id': 'Y', 'kind': 'u1', 'charge_unit': '1/2'}],
              'fields': [{'id': 'a', 'spin': 'scalar', 'representations': {'Y': '1/2'}},
                         {'id': 'b', 'spin': 'scalar', 'representations': {'Y': '-1/2'}}]}
        config = {'embedding': {'factor_embeddings': [{'target_factor': 'Y', 'kind': 'u1',
                   'generator': [{'factor': 'G', 'generator': 'K0', 'coefficient': '1/2'}]}]}}
        result = find_breaking_chains(uv, ir, config)
        self.assertEqual(result['solutions'], [])
        self.assertEqual(result['candidates'][0]['endpoint_match']['status'], 'matched')
        self.assertEqual(result['candidates'][0]['status'], 'no_fixed_direction')

    def test_nonabelian_spectator_cannot_hide_known_abelian_discrete_remnant(self):
        uv = {'groups': [{'id': 'S', 'kind': 'lie', 'family': 'A', 'rank': 1},
                         {'id': 'U', 'kind': 'u1', 'charge_unit': '1'}],
              'fields': [{'id': 'H', 'spin': 'scalar', 'representations': {'S': [0], 'U': 2}}]}
        ir = {'groups': [{'id': 'S', 'kind': 'lie', 'family': 'A', 'rank': 1}],
              'fields': [{'id': 'h', 'spin': 'scalar', 'representations': {'S': [0]}}]}
        # H has charge two and leaves an independent exact Z2. Keeping the SU2
        # spectator must not make this additional known remnant disappear.
        result = find_breaking_chains(uv, ir)
        self.assertNotEqual(result['status'], 'found')
        self.assertFalse(result['solutions'])

    def test_root_candidate_cutoff_is_reported_even_if_all_fields_mismatch(self):
        uv = {'groups': [{'id': 'G', 'kind': 'lie', 'family': 'A', 'rank': 2}],
              'fields': [{'id': 'H', 'spin': 'scalar', 'representations': {'G': [1, 0]}}]}
        ir = {'groups': [{'id': 'S', 'kind': 'lie', 'family': 'A', 'rank': 1}],
              'fields': [{'id': 'H', 'spin': 'scalar', 'representations': {'S': [1]}}]}
        result = find_breaking_chains(uv, ir, max_embeddings=1)
        self.assertEqual(result['status'], 'inconclusive')
        self.assertTrue(result['search_coverage']['limits_reached'])
        self.assertFalse(result['search_coverage']['exhaustive_over_all_embeddings_or_vevs'])

    def test_path_budget_and_subset_budget_are_distinguished(self):
        uv, ir = _two_parities()
        limited = find_breaking_chains(uv, ir, max_chains=1)
        self.assertEqual(limited['status'], 'found')
        self.assertTrue(limited['solutions'][0]['coverage']['paths_truncated'])
        self.assertTrue(limited['solutions'][0]['coverage']['all_vev_subsets_enumerated'])
        full = find_breaking_chains(uv, ir, max_chains=2)
        self.assertEqual(len(full['solutions'][0]['chains']), 2)
        sparse = find_breaking_chains(uv, ir, max_nodes=2)
        self.assertEqual(sparse['status'], 'found')
        self.assertFalse(sparse['solutions'][0]['coverage']['all_vev_subsets_enumerated'])
        self.assertEqual(sparse['solutions'][0]['coverage']['possible_subset_nodes'], 4)

    def test_global_group_quotients_are_not_claimed_verified(self):
        uv = {'groups': [{'id': 'G', 'kind': 'lie', 'family': 'A', 'rank': 1, 'global_form': 'SO(3)'}],
              'fields': [{'id': 'T', 'spin': 'scalar', 'reality': 'real', 'representations': {'G': [2]}}]}
        ir = {'groups': [{'id': 'H', 'kind': 'lie', 'family': 'A', 'rank': 1, 'global_form': 'SU(2)'}],
              'fields': [{'id': 't', 'spin': 'scalar', 'reality': 'real', 'representations': {'H': [2]}}]}
        result = find_breaking_chains(uv, ir)
        self.assertEqual(result['status'], 'found')
        self.assertIn('global', result['scope']['continuous'])
        verification = result['solutions'][0]['embedding']['verification']
        self.assertEqual(verification['global_group_topology'], 'not_checked')

    def test_zero_step_connection_with_requested_dynamics_does_not_crash(self):
        model = {'groups': [], 'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real'}]}
        result = find_breaking_chains(model, model, {'dynamics': {}})
        self.assertEqual(result['status'], 'found')
        self.assertTrue(result['solutions'][0]['dynamics'])

    def test_unknown_compile_option_is_rejected(self):
        model = {'groups': [], 'fields': []}
        with self.assertRaises((TypeError, ValueError)):
            find_breaking_chains(model, model, max_weigths=1)

    def test_unknown_finite_embedding_key_is_rejected(self):
        model = {'groups': [], 'fields': []}
        with self.assertRaises(ValueError):
            find_breaking_chains(model, model, {'finite_embedding': {'element_images': [[]], 'typo': 1}})


if __name__ == '__main__':
    unittest.main()
