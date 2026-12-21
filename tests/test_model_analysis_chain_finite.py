"""Independent exact subgroup and branching benchmarks for finite chain steps."""
from copy import deepcopy
import json
from pathlib import Path
import os
import unittest

from model_analysis.chain_finite import (FiniteProduct, finite_embedding_candidates,
                                       finite_fixed_spaces, finite_restriction)
from model_analysis.lagrangian import compile_lagrangian
from model_analysis.breaking import break_model


EXAMPLES = Path(__file__).resolve().parents[1]/'model_analysis/examples'


def cyclic(name, order, role='global'):
    return {'id': name, 'kind': 'cyclic', 'order': order, 'role': role}


def a4(name='A'):
    return {'id': name, 'kind': 'finite', 'order': 12, 'catalog_id': 3, 'role': 'global'}


class FiniteChainTests(unittest.TestCase):
    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_a4_to_z3_embedding_triplet_restriction_and_vev(self):
        model = json.loads((EXAMPLES/'a4_triplet.json').read_text())
        compiled = compile_lagrangian(model)
        uv, ir = compiled['structured_input']['groups'], [cyclic('Z', 3)]
        result = finite_embedding_candidates(uv, ir)
        self.assertEqual(result['status'], 'complete')
        self.assertEqual(len(result['candidates']), 8)
        embedding = result['candidates'][0]
        branches = finite_restriction(compiled['structured_input']['fields'][0], uv, ir, embedding)['branches']
        self.assertEqual([(row['representations']['Z'], row['multiplicity']) for row in branches], [(0,1), (1,1), (2,1)])
        fixed = finite_fixed_spaces(compiled, embedding)['fixed_spaces'][0]
        self.assertEqual(fixed['real_dimension_per_flavour'], 1)
        self.assertEqual(fixed['directions'][0], [{'indices':[i], 'coefficient':1} for i in range(3)])
        report = break_model(model, {'vevs':[{'field':'Phi', 'amplitude':'v', 'components':fixed['directions'][0]}]})
        self.assertEqual(report['residual_symmetry']['discrete']['embedding']['elements'], embedding['element_images'])

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_a4_to_z2_and_to_identity(self):
        uv = [a4()]
        result = finite_embedding_candidates(uv, [cyclic('P',2)])
        self.assertEqual(len(result['candidates']), 3)
        branches = finite_restriction({'representations':{'A':4}}, uv, [cyclic('P',2)], result['candidates'][0])['branches']
        self.assertEqual([(x['representations']['P'],x['multiplicity']) for x in branches], [(0,1),(1,2)])
        trivial = finite_embedding_candidates(uv, [])['candidates'][0]
        self.assertEqual(finite_restriction({'representations':{'A':4}}, uv, [], trivial)['branches'],
                         [{'representations':{},'multiplicity':3,'dimension':1}])

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_nonabelian_target_embeddings(self):
        uv = [a4()]
        ir = [{'id':'V','kind':'finite','order':4,'catalog_id':2,'role':'global'}]
        candidates = finite_embedding_candidates(uv, ir)['candidates']
        self.assertEqual(len(candidates),6)  # six isomorphisms onto A4's unique Klein subgroup

    def test_diagonal_product_embedding(self):
        parent = [cyclic('P',2),cyclic('Q',2)]
        target = [cyclic('D',2)]
        embeddings = finite_embedding_candidates(parent,target)['candidates']
        self.assertEqual(len(embeddings),3)
        diagonal = next(row for row in embeddings if row['element_images'][1] == [1,1])
        restricted = finite_restriction({'representations':{'P':1,'Q':1}},parent,target,diagonal)['branches']
        self.assertEqual(restricted,[{'representations':{'D':0},'multiplicity':1,'dimension':1}])
        model = {'groups':parent,'fields':[{'id':'S','spin':'scalar','reality':'real','representations':{'P':1,'Q':1}}]}
        fixed = finite_fixed_spaces(compile_lagrangian(model),diagonal)['fixed_spaces'][0]
        self.assertEqual(fixed['directions'],[[{'indices':[0,0],'coefficient':1}]])

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_explicit_embeddings_are_independently_validated(self):
        uv, ir = [a4()], [cyclic('Z',3)]
        images = [[0],[1],[4]]
        result = finite_embedding_candidates(uv,ir,element_images=images)
        self.assertTrue(result['candidates'][0]['verified'])
        for wrong in ([[0],[1],[1]], [[1],[4],[0]], [[0],[1],[2]], [[0],[1],[12]]):
            with self.subTest(wrong=wrong), self.assertRaises(ValueError):
                finite_embedding_candidates(uv,ir,element_images=wrong)

    def test_role_preservation_in_cyclic_embeddings(self):
        with self.assertRaises(ValueError):
            finite_embedding_candidates([cyclic('P',2,'gauge')],[cyclic('Q',2)],element_images=[[0],[1]])

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_cutoffs_are_not_nonexistence_proofs(self):
        truncated = finite_embedding_candidates([a4()],[cyclic('Z',3)],max_candidates=1)
        self.assertEqual(truncated['status'],'inconclusive')
        self.assertFalse(truncated['search_exhausted'])
        self.assertEqual(len(truncated['candidates']),1)

    def test_incompatible_cyclic_factors(self):
        impossible = finite_embedding_candidates([cyclic('P',2)],[cyclic('Q',3)])
        self.assertEqual(impossible['status'],'complete')
        self.assertTrue(impossible['search_exhausted'])
        self.assertEqual(impossible['candidates'],[])
        impossible_same_order = finite_embedding_candidates([cyclic('P',2),cyclic('Q',2)],[cyclic('R',4)])
        self.assertEqual(impossible_same_order['status'],'complete')
        self.assertEqual(impossible_same_order['candidates'],[])

    def test_joint_finite_continuous_fixed_space_is_intersection(self):
        groups = [{'id':'W','kind':'lie','family':'A','rank':1},cyclic('P',2)]
        model = {'groups':groups,'fields':[{'id':'S','spin':'scalar','representations':{'W':[1],'P':1}}]}
        compiled = compile_lagrangian(model)
        broken_parity = finite_embedding_candidates(compiled['structured_input']['groups'],[])['candidates'][0]
        fixed = finite_fixed_spaces(compiled,broken_parity)['fixed_spaces'][0]
        self.assertEqual(fixed['real_dimension_per_flavour'],4)
        fixed = finite_fixed_spaces(compiled,broken_parity,continuous_target={'preserve_factors':['W'],'generators':[]})['fixed_spaces'][0]
        self.assertEqual(fixed['real_dimension_per_flavour'],0)
        unbroken_parity = finite_embedding_candidates(compiled['structured_input']['groups'],[cyclic('Q',2)])['candidates'][0]
        fixed = finite_fixed_spaces(compiled,unbroken_parity)['fixed_spaces'][0]
        self.assertEqual(fixed['real_dimension_per_flavour'],0)

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_incomplete_generator_certificate_is_rejected(self):
        model = json.loads((EXAMPLES/'a4_triplet.json').read_text())
        compiled = compile_lagrangian(model)
        embedding = finite_embedding_candidates(compiled['structured_input']['groups'],[cyclic('Z',3)])['candidates'][0]
        malformed = deepcopy(embedding)
        malformed['generator_images'] = []
        with self.assertRaises(ValueError):
            finite_fixed_spaces(compiled,malformed)


if __name__ == '__main__':
    unittest.main()
