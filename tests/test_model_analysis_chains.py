"""Independent UV/IR model tests for verified scalar-VEV breaking chains.

The expected restrictions are specified as independent field tables, rather
than copied from the branching routine's output. Numerical mass or EFT
matching is never inferred from a representation-level match.
"""

from copy import deepcopy
import json
from pathlib import Path
import os
import unittest

from model_analysis.chains import find_breaking_chains


EXAMPLES = Path(__file__).resolve().parents[1]/'model_analysis/examples'


def fixture(name):
    return json.loads((EXAMPLES/(name+'.json')).read_text(encoding='utf-8'))


def su5():
    return fixture('chain_su5_uv'), fixture('chain_su5_ir'), fixture('chain_su5_config')


def u1_embedding(target='H', factor='G', generator='K0', coefficient='1/2'):
    return {'factor_embeddings': [{'target_factor': target, 'kind': 'u1', 'generator': [
        {'factor': factor, 'generator': generator, 'coefficient': coefficient}]}]}


class ChainIntegrationTests(unittest.TestCase):
    def path_dimensions(self, result, key='continuous_dimension'):
        result_paths = []
        for solution in result['solutions']:
            nodes = {node['id']: node for node in solution['nodes']}
            for path in solution['chains']:
                result_paths.append(tuple(nodes[node][key] for node in path))
        return result_paths

    def test_su5_reaches_the_independently_declared_sm_matter_content(self):
        uv, ir, config = su5()
        result = find_breaking_chains(uv, ir, config)
        self.assertEqual(result['status'], 'found')
        self.assertTrue(result['chains'])
        self.assertIn((24, 12), self.path_dimensions(result))
        match = result['endpoint_match']
        self.assertTrue(match['field_content_match'])
        inventory = match['restricted_uv_inventory']
        dimensions = {statistics: sum(row['dimension']*row['multiplicity'] for row in inventory
                                      if row['statistics'] == statistics) for statistics in ('boson', 'fermion')}
        self.assertEqual(dimensions, {'boson': 24, 'fermion': 15})
        self.assertEqual(result['solutions'][0]['low_energy_effective_action'], 'not_certified')

    def test_su5_embedding_and_hypercharge_are_found_automatically(self):
        uv, ir, _ = su5()
        result = find_breaking_chains(uv, ir, max_embeddings=32)
        self.assertEqual(result['status'], 'found')
        self.assertTrue(result['chains'])

    def test_same_group_names_cannot_hide_wrong_ir_charge_or_flavour(self):
        uv, ir, config = su5()
        for mutation in ('charge', 'flavours'):
            wrong = deepcopy(ir)
            quark = next(field for field in wrong['fields'] if field['id'] == 'Q')
            if mutation == 'charge':
                quark['representations']['Y'] = '1/3'
            else:
                quark['flavours'] = 2
            with self.subTest(mutation=mutation):
                result = find_breaking_chains(uv, wrong, config)
                self.assertNotEqual(result['status'], 'found')
                self.assertFalse(result['chains'])

    def test_omitted_matter_requires_explicit_declaration(self):
        uv, ir, config = su5()
        omitted = [field for field in ir['fields'] if field['spin'] == 'scalar']
        ir['fields'] = [field for field in ir['fields'] if field['spin'] != 'scalar']
        result = find_breaking_chains(uv, ir, config)
        self.assertNotEqual(result['status'], 'found')
        self.assertFalse(result['chains'])
        config['integrated_out'] = omitted
        result = find_breaking_chains(uv, ir, config)
        self.assertEqual(result['status'], 'found')
        self.assertTrue(result['chains'])
        self.assertEqual(result['endpoint_match']['decoupling']['status'], 'assumed')
        self.assertFalse(result['endpoint_match']['decoupling']['mass_hierarchy_verified'])
        self.assertEqual(result['endpoint_match']['decoupling']['effective_coupling_matching'], 'not_performed')

    def test_matching_representations_without_a_scalar_do_not_break_su2(self):
        uv = {'groups': [{'id': 'G', 'kind': 'lie', 'family': 'A', 'rank': 1}],
              'fields': [{'id': 'psi', 'spin': 'weyl', 'representations': {'G': [1]}}]}
        ir = {'groups': [{'id': 'H', 'kind': 'u1', 'charge_unit': '1/2'}],
              'fields': [{'id': 'plus', 'spin': 'weyl', 'representations': {'H': '1/2'}},
                         {'id': 'minus', 'spin': 'weyl', 'representations': {'H': '-1/2'}}]}
        result = find_breaking_chains(uv, ir, {'embedding': u1_embedding()})
        self.assertNotEqual(result['status'], 'found')
        self.assertFalse(result['chains'])

    def test_an_explicit_vev_with_the_wrong_stabilizer_is_not_accepted(self):
        uv, ir, config = su5()
        config['vevs'] = [{'field': 'Sigma', 'amplitude': 'v',
                           'components': [{'indices': [13], 'coefficient': 1}]}]
        result = find_breaking_chains(uv, ir, config)
        self.assertNotEqual(result['status'], 'found')
        self.assertFalse(result['chains'])
        self.assertTrue(result['candidates'][0]['endpoint_match']['field_content_match'])

    def test_charge_two_cannot_silently_discard_the_torus_z2_remnant(self):
        uv = {'groups': [{'id': 'U', 'kind': 'u1', 'charge_unit': 1}],
              'fields': [{'id': 'S', 'spin': 'scalar', 'representations': {'U': 2}}]}
        ir = {'groups': [], 'fields': [{'id': 's', 'spin': 'scalar'}]}
        result = find_breaking_chains(uv, ir, {'embedding': {'factor_embeddings': []}})
        self.assertNotEqual(result['status'], 'found')
        self.assertFalse(result['chains'])
        self.assertIn('additional_torus_discrete_remnant', result['candidates'][0]['candidate_results'])

    def test_unresolved_continuous_finite_compensation_cannot_certify_trivial_ir(self):
        uv = {'groups': [{'id': 'U', 'kind': 'u1', 'charge_unit': 1},
                         {'id': 'P', 'kind': 'cyclic', 'order': 2}],
              'fields': [{'id': 'S', 'spin': 'scalar', 'representations': {'U': 1, 'P': 1}}]}
        ir = {'groups': [], 'fields': [{'id': 's', 'spin': 'scalar'}]}
        result = find_breaking_chains(uv, ir, {'embedding': {'factor_embeddings': []}})
        self.assertNotEqual(result['status'], 'found')
        self.assertFalse(result['chains'])
        self.assertIn('continuous_finite_compensation_unresolved', result['candidates'][0]['candidate_results'])

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_a4_real_triplet_matches_one_real_and_one_complex_z3_field(self):
        result = find_breaking_chains(fixture('a4_triplet'), fixture('chain_a4_ir'))
        self.assertEqual(result['status'], 'found')
        self.assertTrue(result['chains'])
        self.assertIn((12, 3), self.path_dimensions(result, 'finite_order'))
        self.assertEqual(sum(row['dimension']*row['multiplicity']
                             for row in result['endpoint_match']['ir_inventory']), 3)

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_a4_order_two_subgroup_retains_two_real_odd_components(self):
        ir = {'groups': [{'id': 'parity', 'kind': 'cyclic', 'order': 2}],
              'fields': [{'id': 'even', 'spin': 'scalar', 'reality': 'real',
                          'representations': {'parity': 0}},
                         {'id': 'odd', 'spin': 'scalar', 'reality': 'real', 'flavours': 2,
                          'representations': {'parity': 1}}]}
        result = find_breaking_chains(fixture('a4_triplet'), ir)
        self.assertEqual(result['status'], 'found')
        self.assertTrue(result['chains'])
        self.assertIn((12, 2), self.path_dimensions(result, 'finite_order'))

    def test_diagonal_finite_remnant_is_an_actual_product_embedding(self):
        uv = {'groups': [{'id': name, 'kind': 'cyclic', 'order': 2} for name in ('P', 'Q')],
              'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real',
                          'representations': {'P': 1, 'Q': 1}}]}
        ir = {'groups': [{'id': 'diagonal', 'kind': 'cyclic', 'order': 2}],
              'fields': [{'id': 's', 'spin': 'scalar', 'reality': 'real',
                          'representations': {'diagonal': 0}}]}
        result = find_breaking_chains(uv, ir)
        self.assertEqual(result['status'], 'found')
        self.assertTrue(result['chains'])
        self.assertIn((4, 2), self.path_dimensions(result, 'finite_order'))
        image = result['solutions'][0]['finite_embedding']['element_images']
        self.assertEqual({tuple(element) for element in image}, {(0, 0), (1, 1)})

    def test_spin10_uses_two_vevs_to_reach_the_sm_algebra(self):
        result = find_breaking_chains(fixture('spin10_45_16_fields'), fixture('chain_spin10_ir'),
                                      fixture('chain_spin10_config'))
        self.assertEqual(result['status'], 'found')
        self.assertTrue(result['chains'])
        self.assertEqual(set(self.path_dimensions(result)), {(45, 19, 12), (45, 24, 12)})
        self.assertTrue(all(edge['inclusion_verified'] for solution in result['solutions'] for edge in solution['edges']))
        self.assertEqual(sum(row['dimension']*row['multiplicity']
                             for row in result['endpoint_match']['restricted_uv_inventory']), 77)

    def test_chain_count_cutoff_is_reported_without_claiming_exhaustion(self):
        result = find_breaking_chains(fixture('spin10_45_16_fields'), fixture('chain_spin10_ir'),
                                      fixture('chain_spin10_config'), max_chains=1)
        self.assertEqual(result['status'], 'found')
        self.assertEqual(len(result['chains']), 1)
        self.assertTrue(result['solutions'][0]['coverage']['paths_truncated'])

    def test_node_budget_does_not_prove_a_chain_impossible(self):
        result = find_breaking_chains(fixture('spin10_45_16_fields'), fixture('chain_spin10_ir'),
                                      fixture('chain_spin10_config'), max_nodes=1)
        self.assertIn(result['status'], ('inconclusive', 'partial'))
        self.assertFalse(result['chains'])

    def test_unchanged_models_allow_a_zero_breaking_chain_without_scalars(self):
        uv = {'groups': [{'id': 'U', 'kind': 'u1'}],
              'fields': [{'id': 'left', 'spin': 'weyl', 'representations': {'U': 1}}]}
        ir = {'groups': [{'id': 'H', 'kind': 'u1'}],
              'fields': [{'id': 'right_name', 'spin': 'weyl', 'representations': {'H': 1}}]}
        config = {'embedding': u1_embedding(factor='U', generator='Q', coefficient=1)}
        result = find_breaking_chains(uv, ir, config)
        self.assertEqual(result['status'], 'found')
        self.assertTrue(result['chains'])
        self.assertEqual(self.path_dimensions(result), [(1,)])


if __name__ == '__main__':
    unittest.main()
