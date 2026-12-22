# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Root-certified labels for intermediate compact stabilizer algebras."""
from fractions import Fraction
import json
from pathlib import Path
import unittest

from model_analysis.analysis import normalize_model
from model_analysis.chain_algebra import identify_regular_stabilizer
from model_analysis.chain_embeddings import validate_embedding
from model_analysis.gauge import GaugeSector
from model_analysis.stabilizer import ContinuousParent
from model_analysis.target_vev import _target_basis


EXAMPLES = Path(__file__).resolve().parents[1]/'model_analysis/examples'


def _parent(groups):
    model = normalize_model({'groups': groups, 'fields': []})
    return ContinuousParent({'structured_input': model, 'gauge': GaugeSector(model['groups']).report()})


def _lie(name, family, rank):
    return {'id': name, 'kind': 'lie', 'family': family, 'rank': rank}


class ChainAlgebraTests(unittest.TestCase):
    def test_full_parent_root_systems_have_exact_types(self):
        for family, rank in [('A', 4), ('B', 3), ('C', 3), ('D', 5), ('F', 4), ('G', 2)]:
            with self.subTest(family=family, rank=rank):
                parent = _parent([_lie('G', family, rank)])
                result = identify_regular_stabilizer(parent, [{i: Fraction(1)} for i in range(len(parent.generators))])
                self.assertTrue(result['regular_basis_verified'])
                self.assertEqual([(row['family'], row['rank']) for row in result['simple_factors']], [(family, rank)])
                self.assertEqual(result['abelian_dimension'], 0)

    def test_su5_to_standard_model_root_subsystem(self):
        parent = _parent([_lie('gut', 'A', 4)])
        target = json.loads((EXAMPLES/'su5_sm_target.json').read_text())['target']
        basis = _target_basis(parent, target, 2_000_000)
        result = identify_regular_stabilizer(parent, basis)
        self.assertEqual(result['dimension'], 12)
        self.assertEqual([(row['family'], row['rank']) for row in result['simple_factors']], [('A', 1), ('A', 2)])
        self.assertEqual(result['abelian_dimension'], 1)

    def test_spin10_su5_intermediate_is_not_guessed_from_dimension(self):
        uv = {'groups': [_lie('G', 'D', 5)], 'fields': []}
        ir = {'groups': [_lie('H', 'A', 4)], 'fields': []}
        roots = [{'parent_factor': 'G', 'root': [int(i == j) for i in range(5)]} for j in range(4)]
        embedding = validate_embedding(uv, ir, {'factor_embeddings': [
            {'target_factor': 'H', 'simple_roots': roots}]})
        parent = _parent(uv['groups'])
        result = identify_regular_stabilizer(parent, _target_basis(parent, embedding['target'], 2_000_000))
        self.assertEqual(result['label'], 'su(5)')
        self.assertEqual(result['dimension'], 24)
        self.assertEqual(result['abelian_dimension'], 0)

    def test_nonregular_orientation_is_left_unclassified(self):
        parent = _parent([_lie('G', 'A', 1)])
        # This is a genuine one-dimensional (conjugate Cartan) subalgebra, but
        # root R0 alone does not use the classifier's fixed parent Cartan.
        index = next(i for i, row in enumerate(parent.generators) if row['name'] == 'R0')
        result = identify_regular_stabilizer(parent, [{index: Fraction(1)}])
        self.assertFalse(result['regular_basis_verified'])
        self.assertEqual(result['status'], 'unclassified')
        self.assertEqual(result['simple_factors'], [])

    def test_root_planes_without_coroot_are_not_a_subalgebra(self):
        parent = _parent([_lie('G', 'A', 1)])
        roots = [{i: Fraction(1)} for i, row in enumerate(parent.generators) if row['name'] != 'K0']
        self.assertEqual(identify_regular_stabilizer(parent, roots)['status'], 'unclassified')

    def test_incomplete_nonorthogonal_root_subsystem_is_not_misidentified(self):
        parent = _parent([_lie('G', 'A', 2)])
        # Keep both simple-root planes and full Cartan, but omit alpha1+alpha2.
        simple = {i for i, root in enumerate(parent._bases['G'].positive_roots) if sum(root) == 1}
        names = {'K0', 'K1'} | {f'{kind}{index}' for index in simple for kind in ('R', 'I')}
        rows = [{i: Fraction(1)} for i, generator in enumerate(parent.generators) if generator['name'] in names]
        result = identify_regular_stabilizer(parent, rows)
        self.assertEqual(result['status'], 'unclassified')
        self.assertIn('not a closed root subsystem', result['diagnostics'][0])

    def test_float_coefficients_are_not_exact_certificates(self):
        parent = _parent([{'id': 'Y', 'kind': 'u1'}])
        with self.assertRaises(ValueError):
            identify_regular_stabilizer(parent, [{0: 0.1}])

    def test_abelian_linear_combinations_and_empty_algebra(self):
        parent = _parent([{'id': 'X', 'kind': 'u1'}, {'id': 'Y', 'kind': 'u1'}])
        result = identify_regular_stabilizer(parent, [{0: Fraction(2), 1: Fraction(3)}])
        self.assertEqual(result['label'], 'u(1)')
        self.assertEqual(result['abelian_dimension'], 1)
        self.assertEqual(identify_regular_stabilizer(parent, [])['label'], 'trivial Lie algebra')


if __name__ == '__main__':
    unittest.main()
