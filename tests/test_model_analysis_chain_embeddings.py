# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Independent root and matrix checks of continuous UV-to-IR embeddings."""

from fractions import Fraction
import unittest

from model_analysis.chain_embeddings import embedding_candidates, validate_embedding
from model_analysis.lagrangian import compile_lagrangian
from model_analysis.stabilizer import ContinuousParent
from model_analysis.target_vev import _target_basis


def _lie(name, family, rank, **extra):
    return dict(id=name, kind='lie', family=family, rank=rank, **extra)


def _model(groups, fields=None):
    return {'groups': groups, 'fields': [] if fields is None else fields}


def _root(factor, values):
    return {'parent_factor': factor, 'root': values}


def _factor(name, roots):
    return {'target_factor': name, 'kind': 'lie', 'simple_roots': roots}


class ChainEmbeddingTests(unittest.TestCase):
    def test_automatic_su5_contains_hypercharge_and_exact_closed_span(self):
        uv = _model([_lie('G', 'A', 4)], [{'id': 'F', 'spin': 'weyl', 'representations': {'G': [1, 0, 0, 0]}}])
        ir = _model([_lie('c', 'A', 2), _lie('w', 'A', 1), {'id': 'Y', 'kind': 'u1', 'charge_unit': '1/6'}])
        result = embedding_candidates(uv, ir)
        self.assertFalse(result['exhaustive'])
        expected = {'K0': Fraction(-1, 3), 'K1': Fraction(-2, 3), 'K2': Fraction(-1), 'K3': Fraction(-1, 2)}
        chosen = next(candidate for candidate in result['candidates'] if
                      {row['generator']: Fraction(row['coefficient']) for row in candidate['factor_embeddings'][-1]['generator']} == expected)
        self.assertEqual(chosen['status'], 'verified')
        self.assertEqual(chosen['continuous_dimension'], 12)
        parent = ContinuousParent(compile_lagrangian(uv))
        self.assertEqual(len(_target_basis(parent, chosen['target'], 2_000_000)), 12)

    def test_spin10_to_su5_u1_and_to_standard_model(self):
        uv = _model([_lie('G', 'D', 5, global_form='Spin')],
                    [{'id': 'F', 'spin': 'weyl', 'representations': {'G': [0, 0, 0, 1, 0]}}])
        ir = _model([_lie('S', 'A', 4), {'id': 'X', 'kind': 'u1', 'charge_unit': '1'}])
        result = embedding_candidates(uv, ir)
        self.assertTrue(result['candidates'])
        candidate = result['candidates'][0]
        self.assertEqual(candidate['continuous_dimension'], 25)
        parent = ContinuousParent(compile_lagrangian(uv))
        self.assertEqual(len(_target_basis(parent, candidate['target'], 2_000_000)), 25)
        sm = _model([_lie('c', 'A', 2), _lie('w', 'A', 1), {'id': 'Y', 'kind': 'u1', 'charge_unit': '1/6'}])
        result = embedding_candidates(uv, sm, max_embeddings=8)
        self.assertTrue(result['candidates'])
        self.assertTrue(all(candidate['continuous_dimension'] == 12 for candidate in result['candidates']))

    def test_general_regular_roots_include_long_root_su3_in_g2(self):
        uv = _model([_lie('G', 'G', 2)])
        ir = _model([_lie('S', 'A', 2)])
        supplied = {'factor_embeddings': [_factor('S', [_root('G', [1, 0]), _root('G', [1, 3])])]}
        candidate = validate_embedding(uv, ir, supplied)
        self.assertEqual(candidate['continuous_dimension'], 8)
        self.assertEqual(candidate['factor_embeddings'][0]['simple_coroots'],
                         [[{'factor': 'G', 'generator': 'K0', 'coefficient': 1}],
                          [{'factor': 'G', 'generator': 'K0', 'coefficient': 1},
                           {'factor': 'G', 'generator': 'K1', 'coefficient': 1}]])
        parent = ContinuousParent(compile_lagrangian(uv))
        self.assertEqual(len(_target_basis(parent, candidate['target'], 2_000_000)), 8)
        automatic = embedding_candidates(uv, ir)
        self.assertEqual(automatic['candidates'], [])
        self.assertFalse(automatic['exhaustive'])

    def test_false_orthogonal_short_root_product_is_rejected(self):
        uv = _model([_lie('G', 'B', 2)])
        ir = _model([_lie('L', 'A', 1), _lie('R', 'A', 1)])
        supplied = {'factor_embeddings': [_factor('L', [_root('G', [0, 1])]),
                                          _factor('R', [_root('G', [1, 1])])]}
        with self.assertRaisesRegex(ValueError, 'not closed'):
            validate_embedding(uv, ir, supplied)

    def test_role_commutation_and_cartan_injectivity_are_checked(self):
        uv = _model([_lie('G', 'A', 2)])
        ir = _model([_lie('S', 'A', 1), {'id': 'Y', 'kind': 'u1'}])
        roots = _factor('S', [_root('G', [1, 0])])
        with self.assertRaisesRegex(ValueError, 'does not commute'):
            validate_embedding(uv, ir, {'factor_embeddings': [roots, {'target_factor': 'Y', 'kind': 'u1',
                'generator': [{'factor': 'G', 'generator': 'K0', 'coefficient': 1}]}]})
        with self.assertRaisesRegex(ValueError, 'same role'):
            validate_embedding(uv, _model([_lie('S', 'A', 1, role='global')]), {'factor_embeddings': [roots]})
        uv = _model([{'id': 'U', 'kind': 'u1'}])
        ir = _model([{'id': 'X', 'kind': 'u1'}, {'id': 'Y', 'kind': 'u1'}])
        rows = [{'target_factor': name, 'kind': 'u1', 'generator': [{'factor': 'U', 'generator': 'Q', 'coefficient': 1}]}
                for name in ('X', 'Y')]
        with self.assertRaisesRegex(ValueError, 'not injective'):
            validate_embedding(uv, ir, {'factor_embeddings': rows})

    def test_limits_and_rank_obstructions_are_explicit(self):
        uv = _model([_lie('G', 'A', 4)])
        ir = _model([_lie('S', 'A', 1)])
        result = embedding_candidates(uv, ir, max_embeddings=1)
        self.assertEqual(result['status'], 'partial')
        self.assertTrue(result['candidates'])
        self.assertEqual(len(result['candidates']), 1)
        self.assertFalse(result['exhaustive'])
        result = embedding_candidates(uv, _model([_lie('S', 'A', 5)]))
        self.assertEqual(result['candidates'], [])
        self.assertIn('rank', result['obstruction'])
        # A large Cartan kernel must not allocate the full 5**12 grid.
        result = embedding_candidates(_model([{'id': f'U{i}', 'kind': 'u1'} for i in range(12)]),
                                      _model([{'id': 'X', 'kind': 'u1'}]),
                                      max_search_nodes=30, max_embeddings=3)
        self.assertEqual(result['status'], 'partial')
        self.assertTrue(result['candidates'])


if __name__ == '__main__':
    unittest.main()
