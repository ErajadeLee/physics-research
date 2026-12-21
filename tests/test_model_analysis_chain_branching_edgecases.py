"""Public certificates, spectator multiplicities and independent-field aliases."""
from copy import deepcopy
from fractions import Fraction
import os
import unittest

from model_analysis.chain_branching import match_models
from model_analysis.chain_finite import finite_embedding_candidates


class ChainBranchingEdgeCases(unittest.TestCase):
    def test_status_flag_cannot_forge_coroot_embedding_on_unfaithful_matter(self):
        uv = {'groups': [{'id': 'G', 'kind': 'lie', 'family': 'A', 'rank': 1}],
              'fields': [{'id': 's', 'spin': 'scalar', 'reality': 'real', 'representations': {'G': [0]}}]}
        ir = {'groups': [{'id': 'H', 'kind': 'lie', 'family': 'A', 'rank': 1}],
              'fields': [{'id': 't', 'spin': 'scalar', 'reality': 'real', 'representations': {'H': [0]}}]}
        forged = {'status': 'verified', 'factor_embeddings': [{'target_factor': 'H', 'kind': 'lie',
                   'simple_roots': [{'parent_factor': 'G', 'root': [1]}],
                   'simple_coroots': [[{'factor': 'G', 'generator': 'K0', 'coefficient': 2}]]}]}
        # Both observed field characters are trivial, so character dimension
        # checks alone cannot detect this incorrectly normalized Lie map.
        with self.assertRaisesRegex(ValueError, 'coroot'):
            match_models(uv, ir, forged)
        del forged['factor_embeddings'][0]['simple_roots']
        with self.assertRaises(ValueError):
            match_models(uv, ir, forged)

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_removed_finite_factor_counts_only_its_dimension_once(self):
        uv = {'groups': [{'id': 'G', 'kind': 'lie', 'family': 'A', 'rank': 1},
                         {'id': 'A', 'kind': 'finite', 'order': 12, 'catalog_id': 3}],
              'fields': [{'id': 'T', 'spin': 'scalar', 'reality': 'real', 'flavours': 2,
                          'representations': {'G': [2], 'A': 4}}]}
        ir = {'groups': [{'id': 'Y', 'kind': 'u1', 'charge_unit': 1}],
              'fields': [{'id': 'r', 'spin': 'scalar', 'reality': 'real', 'flavours': 6, 'representations': {'Y': 0}},
                         {'id': 'z', 'spin': 'scalar', 'flavours': 6, 'representations': {'Y': 2}}]}
        embedding = {'factor_embeddings': [{'target_factor': 'Y', 'kind': 'u1',
                       'generator': [{'factor': 'G', 'generator': 'K0', 'coefficient': 1}]}]}
        finite = finite_embedding_candidates(uv['groups'], ir['groups'])['candidates'][0]
        result = match_models(uv, ir, embedding, finite_embedding=finite)
        self.assertEqual(result['status'], 'matched')
        self.assertEqual(sum(row['dimension']*row['multiplicity'] for row in result['restricted_uv_inventory']), 18)
        self.assertEqual(result['branching']['dimension_checks'][0]['parent_dimension'], 9)
        corrupted = deepcopy(finite)
        corrupted['element_images'] = [[1]]
        with self.assertRaises(ValueError):
            match_models(uv, ir, embedding, finite_embedding=corrupted)

    def test_generated_dirac_aliases_match_independently_named_chiral_fields(self):
        uv = {'groups': [{'id': 'Y', 'kind': 'u1'}],
              'fields': [{'id': 'D', 'kind': 'dirac', 'flavours': 2, 'representations': {'Y': 1}}]}
        ir = {'groups': [{'id': 'Q', 'kind': 'u1'}],
              'fields': [{'id': 'left', 'spin': 'left_weyl', 'flavours': 2, 'representations': {'Q': 1}},
                         {'id': 'right', 'spin': 'right_weyl', 'flavours': 2, 'representations': {'Q': 1}}]}
        embedding = {'factor_embeddings': [{'target_factor': 'Q', 'kind': 'u1',
                       'generator': [{'factor': 'Y', 'generator': 'Q', 'coefficient': 1}]}]}
        result = match_models(uv, ir, embedding)
        self.assertEqual(result['status'], 'matched')
        self.assertEqual(sum(row['multiplicity'] for row in result['restricted_uv_inventory']), 4)
        self.assertEqual({row['source_field'] for row in result['branching']['branches']}, {'D_L', 'D_Rc'})

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_matching_matter_is_not_a_certificate_that_trivial_action_breaks(self):
        from model_analysis.chains import find_breaking_chains
        uv = {'groups': [{'id': 'A', 'kind': 'finite', 'order': 12, 'catalog_id': 3}],
              'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real', 'representations': {'A': 1}}]}
        ir = {'groups': [], 'fields': [{'id': 's', 'spin': 'scalar', 'reality': 'real'}]}
        result = find_breaking_chains(uv, ir, max_candidates=3)
        self.assertNotEqual(result['status'], 'found')
        self.assertFalse(result['chains'])
        self.assertTrue(result['candidates'][0]['endpoint_match']['matter_content_match'])

    def test_dynamics_does_not_allow_explicit_vev_to_alias_a_potential_parameter(self):
        from model_analysis.chains import _break_report
        from model_analysis.lagrangian import compile_lagrangian
        uv = {'groups': [{'id': 'P', 'kind': 'cyclic', 'order': 2}],
              'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real', 'representations': {'P': 1}}]}
        compiled = compile_lagrangian(uv)
        node = {'_vevs': {('S', 0, 0, 0, 0): {('c_V_1',): Fraction(1)}}, 'residual_symmetry': {}}
        with self.assertRaisesRegex(ValueError, 'collid'):
            _break_report(compiled, node)


if __name__ == '__main__':
    unittest.main()
