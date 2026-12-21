"""Independent dimension and character checks for UV to IR field matching."""
import os
import unittest

from model_analysis.chain_branching import branch_fields, match_models


def _su5_embedding():
    def row(index, coefficient=1):
        return {'factor': 'G', 'generator': f'K{index}', 'coefficient': coefficient}
    return {'status': 'verified', 'factor_embeddings': [
        {'target_factor': 'C', 'kind': 'lie', 'simple_roots': [{'parent_factor': 'G', 'root': [1, 0, 0, 0]},
                                                           {'parent_factor': 'G', 'root': [0, 1, 0, 0]}],
         'simple_coroots': [[row(0)], [row(1)]]},
        {'target_factor': 'W', 'kind': 'lie', 'simple_roots': [{'parent_factor': 'G', 'root': [0, 0, 0, 1]}],
         'simple_coroots': [[row(3)]]},
        {'target_factor': 'Y', 'kind': 'u1', 'generator': [row(0, '-1/3'), row(1, '-2/3'), row(2, -1), row(3, '-1/2')]}]}


UV_GROUPS = [{'id': 'G', 'kind': 'lie', 'family': 'A', 'rank': 4}]
IR_GROUPS = [{'id': 'C', 'kind': 'lie', 'family': 'A', 'rank': 2},
             {'id': 'W', 'kind': 'lie', 'family': 'A', 'rank': 1},
             {'id': 'Y', 'kind': 'u1', 'charge_unit': '1/6'}]


def scalar(identifier, c, w, y, real=False, flavours=1):
    return {'id': identifier, 'spin': 'scalar', 'reality': 'real' if real else 'complex',
            'flavours': flavours, 'representations': {'C': c, 'W': w, 'Y': y}}


class ChainBranchingTests(unittest.TestCase):
    def test_su5_fundamental_standard_hypercharge(self):
        uv = {'groups': UV_GROUPS, 'fields': [{'id': 'H', 'spin': 'scalar', 'representations': {'G': [1, 0, 0, 0]}}]}
        ir = {'groups': IR_GROUPS, 'fields': [scalar('triplet', [1, 0], [0], '-1/3'),
                                            scalar('doublet', [0, 0], [1], '1/2')]}
        result = match_models(uv, ir, _su5_embedding())
        self.assertEqual(result['status'], 'matched')
        self.assertEqual(sorted((x['dimension'], x['multiplicity']) for x in result['branching']['branches']), [(2, 1), (3, 1)])
        self.assertEqual(result['branching']['dimension_checks'][0]['parent_dimension'], 5)

    def test_real_adjoint_matches_one_complex_conjugate_pair(self):
        uv = {'groups': UV_GROUPS, 'fields': [{'id': 'Sigma', 'spin': 'scalar', 'reality': 'real',
                                              'representations': {'G': [1, 0, 0, 1]}}]}
        ir = {'groups': IR_GROUPS, 'fields': [scalar('O', [1, 1], [0], 0, True),
                                            scalar('T', [0, 0], [2], 0, True),
                                            scalar('S', [0, 0], [0], 0, True),
                                            scalar('X', [1, 0], [1], '-5/6')]}
        result = match_models(uv, ir, _su5_embedding())
        self.assertTrue(result['field_content_match'])
        self.assertEqual(len(result['branching']['branches']), 5)
        self.assertEqual(sum(x['dimension']*x['multiplicity'] for x in result['restricted_uv_inventory']), 24)
        wrong = {'groups': IR_GROUPS, 'fields': [*ir['fields'], scalar('Xbar_extra', [0, 1], [1], '5/6')]}
        self.assertEqual(match_models(uv, wrong, _su5_embedding())['status'], 'mismatch')

    def test_independent_field_names_flavours_and_right_weyl_equivalence(self):
        uv = {'groups': UV_GROUPS, 'fields': [{'id': 'f', 'spin': 'right_weyl', 'flavours': 3,
                                              'representations': {'G': [1, 0, 0, 0]}}]}
        ir = {'groups': IR_GROUPS, 'fields': [
            {'id': 'd', 'spin': 'weyl', 'flavours': 3, 'representations': {'C': [0, 1], 'W': [0], 'Y': '1/3'}},
            {'id': 'L', 'spin': 'weyl', 'flavours': 3, 'representations': {'C': [0, 0], 'W': [1], 'Y': '-1/2'}}]}
        self.assertEqual(match_models(uv, ir, _su5_embedding())['status'], 'matched')
        ir['fields'][0]['flavours'] = 2
        result = match_models(uv, ir, _su5_embedding())
        self.assertEqual(result['status'], 'mismatch')
        self.assertEqual(result['excess'][0]['multiplicity'], 1)

    def test_explicit_omission_is_assumed_not_a_mass_certificate(self):
        uv = {'groups': UV_GROUPS, 'fields': [{'id': 'H', 'spin': 'scalar', 'representations': {'G': [1, 0, 0, 0]}}]}
        ir = {'groups': IR_GROUPS, 'fields': [scalar('doublet', [0, 0], [1], '1/2')]}
        result = match_models(uv, ir, _su5_embedding())
        self.assertEqual(result['status'], 'mismatch')
        result = match_models(uv, ir, _su5_embedding(), integrated_out=[scalar('heavy_color', [1, 0], [0], '-1/3')])
        self.assertEqual(result['status'], 'matched')
        self.assertEqual(result['decoupling']['status'], 'assumed')
        self.assertFalse(result['decoupling']['mass_hierarchy_verified'])

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_symmetric_su6_representation_and_dropped_finite_multiplicity(self):
        uv = {'groups': [{'id': 'G', 'kind': 'lie', 'family': 'A', 'rank': 5},
                         {'id': 'A4', 'kind': 'finite', 'order': 12, 'catalog_id': 3}],
              'fields': [{'id': 'X', 'spin': 'scalar', 'representations': {'G': [3, 0, 0, 0, 0], 'A4': 4}}]}
        ir = {'groups': [{'id': 'H', 'kind': 'lie', 'family': 'A', 'rank': 4}, {'id': 'Q', 'kind': 'u1'}], 'fields': []}
        row = lambda k, c=1: {'factor': 'G', 'generator': f'K{k}', 'coefficient': c}
        embedding = {'status': 'verified', 'factor_embeddings': [
            {'target_factor': 'H', 'kind': 'lie', 'simple_roots': [{'parent_factor': 'G', 'root': [int(j == k) for j in range(5)]}
                                                               for k in range(4)],
             'simple_coroots': [[row(k)] for k in range(4)]},
            {'target_factor': 'Q', 'kind': 'u1', 'generator': [row(k, k+1) for k in range(5)]}]}
        result = branch_fields(uv, ir, embedding)
        self.assertEqual(result['status'], 'complete')
        actual = sorted((x['dimension'], x['representations']['Q'], x['multiplicity']) for x in result['branches'])
        self.assertEqual(actual, [(1, '-15', 3), (5, '-9', 3), (15, '-3', 3), (35, '3', 3)])
        self.assertEqual(result['dimension_checks'][0]['parent_dimension'], 168)

    def test_resource_limit_is_partial_and_invalid_projection_rejected(self):
        uv = {'groups': UV_GROUPS, 'fields': [{'id': 'H', 'spin': 'scalar', 'representations': {'G': [1, 0, 0, 0]}}]}
        ir = {'groups': IR_GROUPS, 'fields': [scalar('h', [0, 0], [1], '1/2')]}
        result = match_models(uv, ir, _su5_embedding(), max_weights=1)
        self.assertEqual(result['status'], 'partial')
        self.assertFalse(result['field_content_match'])
        embedding = _su5_embedding()
        embedding['factor_embeddings'][0]['simple_coroots'][0][0]['coefficient'] = '1/2'
        with self.assertRaises(ValueError):
            branch_fields(uv, ir, embedding)

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_a4_real_triplet_to_z3_matches_real_plus_complex_scalar(self):
        from model_analysis.chain_finite import finite_embedding_candidates
        uv = {'groups': [{'id': 'A', 'kind': 'finite', 'order': 12, 'catalog_id': 3}],
              'fields': [{'id': 'Phi', 'spin': 'scalar', 'reality': 'real', 'representations': {'A': 4}}]}
        ir = {'groups': [{'id': 'Z', 'kind': 'cyclic', 'order': 3}],
              'fields': [{'id': 'h', 'spin': 'scalar', 'reality': 'real', 'representations': {'Z': 0}},
                         {'id': 'z', 'spin': 'scalar', 'representations': {'Z': 1}}]}
        finite = finite_embedding_candidates(uv['groups'], ir['groups'])['candidates'][0]
        result = match_models(uv, ir, {'status': 'verified', 'factor_embeddings': []}, finite_embedding=finite)
        self.assertEqual(result['status'], 'matched')
        self.assertEqual([r['representations']['Z'] for r in result['branching']['branches']], [0, 1, 2])

    def test_nonsimply_laced_characters_and_diagonal_product_restriction(self):
        for family, labels in [('B', [0, 2]), ('C', [1, 1]), ('G', [0, 1])]:
            with self.subTest(family=family):
                uv = {'groups': [{'id': 'G', 'kind': 'lie', 'family': family, 'rank': 2}],
                      'fields': [{'id': 'X', 'spin': 'scalar', 'representations': {'G': labels}}]}
                ir = {'groups': [{'id': 'H', 'kind': 'lie', 'family': family, 'rank': 2}],
                      'fields': [{'id': 'Y', 'spin': 'scalar', 'representations': {'H': labels}}]}
                embedding = {'status': 'verified', 'factor_embeddings': [{'target_factor': 'H', 'kind': 'lie',
                              'simple_roots': [{'parent_factor': 'G', 'root': [int(j == i) for j in range(2)]} for i in range(2)],
                              'simple_coroots': [[{'factor': 'G', 'generator': f'K{i}', 'coefficient': 1}] for i in range(2)]}]}
                self.assertEqual(match_models(uv, ir, embedding)['status'], 'matched')
        uv = {'groups': [{'id': name, 'kind': 'lie', 'family': 'A', 'rank': 1} for name in ('L', 'R')],
              'fields': [{'id': 'X', 'spin': 'scalar', 'representations': {'L': [1], 'R': [1]}}]}
        ir = {'groups': [{'id': 'H', 'kind': 'lie', 'family': 'A', 'rank': 1}],
              'fields': [{'id': 's', 'spin': 'scalar', 'representations': {'H': [0]}},
                         {'id': 't', 'spin': 'scalar', 'representations': {'H': [2]}}]}
        embedding = {'status': 'verified', 'factor_embeddings': [{'target_factor': 'H', 'kind': 'lie',
                      'simple_coroots': [[{'factor': name, 'generator': 'K0', 'coefficient': 1} for name in ('L', 'R')]]}]}
        # The projection algorithm can decompose this character, but the public
        # regular-root schema cannot certify diagonal embeddings. Never accept
        # a caller-provided status flag in place of that missing certificate.
        with self.assertRaises(ValueError):
            match_models(uv, ir, embedding)


if __name__ == '__main__':
    unittest.main()
