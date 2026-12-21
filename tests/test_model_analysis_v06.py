"""Expanded exact tests for the portable Python/C release."""

from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction
import json
from math import comb
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import os
import unittest
from unittest import mock

from model_analysis import __version__, native
from model_analysis.analysis import analyze, legacy_fields, save_report
from model_analysis.finite import Cyclotomic, FiniteGroup, finite_group_catalog
from model_analysis.interactions import invariant_count, validate_monomial
from model_analysis.lie import LieGroup, ResourceLimit
from model_analysis.schema import cyclic_charge, validate_model
from model_analysis.tensors import invariant_tensors


ROOT = Path(__file__).resolve().parents[1]
GROUPS = ([('A', n) for n in range(1, 21)]
          + [(family, n) for family in ('B', 'C') for n in range(2, 17)]
          + [('D', n) for n in range(4, 17)]
          + [('E', 6), ('E', 7), ('E', 8), ('F', 4), ('G', 2)]
          + [('A', 24), ('A', 32), ('A', 64), ('B', 24), ('B', 32),
             ('C', 24), ('C', 32), ('D', 24), ('D', 32)])


def field_model(fields, groups=None):
    return validate_model({'groups': groups or [], 'fields': fields})


class NativeDimensions(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        native.configure('native')
        if not native.backend_status(load=True)['native_loaded']:
            raise RuntimeError('These expanded tests require the compiled C backend.')

    def test_all_families_fundamentals_and_big_integer_identities(self):
        comparisons = 0
        for family, rank in GROUPS:
            group = LieGroup(family, rank)
            roots = group.positive_roots
            self.assertEqual(len(roots), group.positive_root_count)
            labels_list = [(0,) * rank]
            labels_list += [tuple(int(i == j) for i in range(rank)) for j in range(rank)]
            labels_list += [(m,) * rank for m in (1, 3, 10)]
            for labels in labels_list:
                with self.subTest(group=(family, rank), labels=labels):
                    accelerated = group.dimension(labels)
                    exact = Fraction(1)
                    for root in roots:
                        denominator = sum(d*r for d, r in zip(group.d_scaled, root))
                        numerator = sum((label+1)*d*r for label, d, r in zip(labels, group.d_scaled, root))
                        exact *= Fraction(numerator, denominator)
                    self.assertEqual(exact.denominator, 1)
                    self.assertEqual(accelerated, exact.numerator)
                    if len(set(labels)) == 1:
                        self.assertEqual(accelerated, (labels[0] + 1) ** len(roots))
                    comparisons += 1
        self.assertGreater(comparisons, 1000)
        self.assertGreater(native.backend_status()['statistics']['dimension_bigint'], 0)

    def test_highest_weights_and_rank_with_independent_closed_form(self):
        for rank, power in ((1, 10**20), (8, 10**20), (16, 500), (32, 512), (64, 1024)):
            with self.subTest(rank=rank, power=power):
                group = LieGroup('A', rank)
                labels = [power] + [0] * (rank - 1)
                self.assertEqual(group.dimension(labels), comb(rank + power, rank))
        for rank in (4, 8, 16, 24, 32):
            self.assertEqual(LieGroup('B', rank).dimension([0]*(rank-1)+[1]), 2**rank)
            self.assertEqual(LieGroup('D', rank).dimension([0]*(rank-1)+[1]), 2**(rank-1))

    def test_native_python_backend_and_concurrent_calls(self):
        selected = [('A', 4), ('B', 4), ('C', 4), ('D', 4), ('E', 6), ('F', 4), ('G', 2)]
        for family, rank in selected:
            native.configure('native')
            native_group = LieGroup(family, rank)
            roots = native_group.positive_roots
            answer = native_group.dimension([1] * rank)
            native.configure('python')
            python_group = LieGroup(family, rank)
            self.assertEqual(python_group.positive_roots, roots)
            self.assertEqual(python_group.dimension([1] * rank), answer)
        native.configure('native')
        def compute(index):
            group = LieGroup('A', 16)
            return group.dimension([index] * 16)
        with ThreadPoolExecutor(max_workers=4) as executor:
            answers = list(executor.map(compute, range(1, 17)))
        self.assertEqual(answers, [(index+1)**136 for index in range(1, 17)])

    def test_validation_and_root_budget(self):
        for family, rank in (('A', 0), ('D', 3), ('E', 5), ('F', 3), ('G', 3)):
            with self.assertRaises(ValueError):
                LieGroup(family, rank)
        with self.assertRaises(ValueError):
            LieGroup('A', 2).dimension([-1, 0])
        with self.assertRaises(ResourceLimit):
            LieGroup('E', 8, max_roots=239)
        for labels, roots, scales in (((1, 0), ((1,), (1, 1)), (1, 1)),
                                     ((1,), ((2**32,),), (1,)),
                                     ((1,), ((1,),), (2**32+1,)),
                                     ((-1,), ((1,),), (1,))):
            with self.assertRaises(ValueError):
                native.weyl_dimension(labels, roots, scales)
        with self.assertRaises(ValueError):
            native.root_system(((0,),))


class RepresentationProducts(unittest.TestCase):
    def test_high_rank_tensor_products(self):
        for rank in (16, 32, 64):
            group = LieGroup('A', rank)
            fundamental = (1,) + (0,) * (rank-1)
            result = group.tensor_product(fundamental, fundamental)
            dimensions = sorted(group.dimension(labels) for labels in result)
            self.assertEqual(dimensions, [comb(rank+1, 2), comb(rank+2, 2)])
            self.assertTrue(all(count == 1 for count in result.values()))
        for family in ('B', 'C', 'D'):
            rank = 16
            group = LieGroup(family, rank)
            vector = (1,) + (0,) * (rank-1)
            result = group.tensor_product(vector, vector)
            size = 2*rank + int(family == 'B')
            expected = ([1, comb(size, 2), size*(size+1)//2-1] if family != 'C'
                        else [1, comb(size, 2)-1, size*(size+1)//2])
            self.assertEqual(sorted(group.dimension(labels) for labels in result), sorted(expected))

    def test_known_tensor_products_and_weights(self):
        examples = [
            ('A', 2, (1, 0), (1, 0), {3: 1, 6: 1}),
            ('A', 2, (1, 1), (1, 1), {1: 1, 8: 2, 10: 2, 27: 1}),
            ('B', 2, (1, 0), (1, 0), {1: 1, 10: 1, 14: 1}),
            ('C', 2, (1, 0), (1, 0), {1: 1, 5: 1, 10: 1}),
            ('D', 4, (1, 0, 0, 0), (1, 0, 0, 0), {1: 1, 28: 1, 35: 1}),
            ('G', 2, (0, 1), (0, 1), {1: 1, 7: 1, 14: 1, 27: 1}),
            ('F', 4, (0, 0, 0, 1), (0, 0, 0, 1), {1: 1, 26: 1, 52: 1, 273: 1, 324: 1}),
            ('E', 6, (1, 0, 0, 0, 0, 0), (0, 0, 0, 0, 1, 0), {1: 1, 78: 1, 650: 1}),
            ('E', 7, (0, 0, 0, 0, 0, 1, 0), (0, 0, 0, 0, 0, 1, 0), {1: 1, 133: 1, 1463: 1, 1539: 1}),
        ]
        for family, rank, left, right, expected in examples:
            with self.subTest(group=family+str(rank)):
                group = LieGroup(family, rank)
                result = group.tensor_product(left, right)
                by_dimension = {}
                for labels, count in result.items():
                    dimension = group.dimension(labels)
                    by_dimension[dimension] = by_dimension.get(dimension, 0) + count
                self.assertEqual(by_dimension, expected)
                self.assertEqual(result, group.tensor_product(right, left))
                weights = group.weights(left)
                self.assertEqual(sum(weights.values()), group.dimension(left))
                for weight, count in weights.items():
                    for index in range(rank):
                        reflected = tuple(value - weight[index]*shift for value, shift in zip(weight, group.cartan[index]))
                        self.assertEqual(weights[reflected], count)

    def test_su3_tensor_dimensions_across_nontrivial_weights(self):
        group = LieGroup('A', 2)
        for left, right in (((5, 3), (2, 1)), ((8, 4), (1, 1)), ((10, 0), (0, 10))):
            result = group.tensor_product(left, right)
            self.assertEqual(sum(group.dimension(labels)*count for labels, count in result.items()),
                             group.dimension(left)*group.dimension(right))
        with self.assertRaises(ResourceLimit):
            group.weights([5, 5], max_weights=2)


class FiniteRepresentations(unittest.TestCase):
    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_entire_portable_catalog(self):
        catalog = finite_group_catalog()
        self.assertEqual(len(catalog), 312)
        for record in catalog:
            group = FiniteGroup(record['order'], record['catalog_id'])
            with self.subTest(group=(group.order, group.catalog_id)):
                self.assertEqual(sum(d*d for d in group.dimensions), group.order)
                for index, dimension in enumerate(group.dimensions, 1):
                    self.assertEqual(group.fusion(group.trivial_irrep, index), {index: 1})
                    conjugate = group.conjugates[index-1]
                    result = group.fusion(index, conjugate)
                    self.assertEqual(result.get(group.trivial_irrep), 1)
                    self.assertEqual(sum(group.dimensions[key-1]*value for key, value in result.items()), dimension**2)

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_nonabelian_matrices_and_schur_powers(self):
        for order, identifier in ((6, 1), (12, 3), (24, 12), (60, 5)):
            group = FiniteGroup(order, identifier)
            group.validate(full=True)
            irrep = next(i+1 for i, d in enumerate(group.dimensions) if d > 1)
            dimension = group.dimensions[irrep-1]
            matrices = group.generator_matrices(irrep)
            self.assertTrue(matrices)
            for degree in (2, 3, 4):
                symmetric = group.symmetric_power(irrep, degree)
                exterior = group.exterior_power(irrep, degree)
                self.assertEqual(sum(group.dimensions[i-1]*n for i, n in symmetric.items()), comb(dimension+degree-1, degree))
                self.assertEqual(sum(group.dimensions[i-1]*n for i, n in exterior.items()), comb(dimension, degree) if dimension >= degree else 0)

    def test_cyclotomic_identities(self):
        zeta = Cyclotomic.root(15, 1)
        self.assertEqual(zeta**15, 1)
        self.assertEqual((1+zeta)/(1+zeta), 1)


class FieldsAndInteractions(unittest.TestCase):
    def test_discrete_phase_global_group_and_reality_validation(self):
        self.assertEqual(cyclic_charge({'phase_turns': '1/3'}, 3), 1)
        with self.assertRaises(ValueError):
            cyclic_charge({'phase_turns': '1/6'}, 3)
        for family in ('A', 'a'):
            with self.assertRaises(ValueError):
                field_model([{'id': 's', 'spin': 'scalar', 'representations': {'g': [1]}}],
                            [{'id': 'g', 'kind': 'lie', 'family': family, 'rank': 1, 'global_form': 'SO(3)'}])
        with self.assertRaises(ValueError):
            field_model([{'id': 's', 'spin': 'scalar', 'reality': 'real', 'representations': {'g': [1]}}],
                        [{'id': 'g', 'kind': 'lie', 'family': 'A', 'rank': 1}])
        with self.assertRaises(ValueError):
            field_model([{'id': 's', 'spin': 'scalar', 'representations': {'g': [1, 0]}}],
                        [{'id': 'g', 'kind': 'lie', 'family': 'A', 'rank': 2, 'center_quotient_order': 3}])
        for option in ({'global_form': 'SO(9)'}, {'global_form': []}, {'global_form': 'invented'},
                       {'center_quotient_order': True}, {'center_quotient_order': 1.0},
                       {'center_quotient_order': 7}):
            with self.assertRaises(ValueError):
                validate_model({'groups': [{'id': 'g', 'kind': 'lie', 'family': 'A', 'rank': 1, **option}], 'fields': []})

    def test_compact_reality_against_exact_coroot_formula(self):
        from model_analysis.schema import _lie_reality_indicator
        for family, rank in [('A', 1), ('A', 3), ('B', 3), ('C', 3), ('D', 6), ('E', 7), ('F', 4), ('G', 2)]:
            algebra = LieGroup(family, rank)
            group = {'family': family, 'rank': rank}
            for index in range(rank):
                labels = tuple(int(i == index) for i in range(rank))
                if algebra.conjugate(labels) != labels:
                    self.assertEqual(_lie_reality_indicator(labels, group), 0)
                    continue
                lengths = tuple(map(Fraction, algebra.d_scaled))
                pairing = Fraction(0)
                for root in algebra.positive_roots:
                    norm = sum(root[i]*algebra.cartan[i][j]*lengths[j]*root[j]
                               for i in range(rank) for j in range(rank)) / 2
                    pairing += sum(label*r*d/norm for label, r, d in zip(labels, root, lengths))
                self.assertEqual(pairing.denominator, 1)
                self.assertEqual(_lie_reality_indicator(labels, group), (-1)**pairing.numerator)

    def test_joint_slot_statistics_and_known_interactions(self):
        groups = [{'id': 'weak', 'kind': 'lie', 'family': 'A', 'rank': 1}]
        model = field_model([{'id': 'H', 'spin': 'scalar', 'representations': {'weak': [1]}},
                             {'id': 'F', 'spin': 'weyl', 'flavours': 3, 'representations': {'weak': [1]}}], groups)
        self.assertEqual(validate_monomial(model, ['H', 'H'])['invariant_count'], 0)
        self.assertEqual(validate_monomial(model, ['H', 'H', '~H', '~H'])['invariant_count'], 1)
        self.assertEqual(validate_monomial(model, ['F', 'F'])['invariant_count'], 3)
        self.assertEqual(validate_monomial(model, ['F', 'F', 'H', '~H'])['invariant_count'], 9)
        bifundamental = field_model([{'id': 's', 'spin': 'scalar', 'reality': 'real',
                                     'representations': {'a': [1], 'b': [1]}}],
                                   [{'id': name, 'kind': 'lie', 'family': 'A', 'rank': 1} for name in ('a', 'b')])
        self.assertEqual(validate_monomial(bifundamental, ['s', 's'])['invariant_count'], 1)
        adjoint = field_model([{'id': 's', 'spin': 'scalar', 'reality': 'real', 'representations': {'g': [1, 1]}}],
                             [{'id': 'g', 'kind': 'lie', 'family': 'A', 'rank': 2}])
        self.assertEqual(validate_monomial(adjoint, ['s', 's', 's'])['invariant_count'], 1)

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_no_wolfram_in_main_report_and_partial_coverage(self):
        document = {'name': 'Portable S3', 'groups': [{'id': 'flavor', 'kind': 'finite', 'order': 6, 'catalog_id': 1}],
                    'fields': [{'id': 's', 'spin': 'scalar', 'reality': 'real', 'representations': {'flavor': 3}}]}
        with mock.patch('subprocess.run', side_effect=AssertionError('Unexpected external process')):
            report = analyze(document)
        self.assertEqual(report['status'], 'complete')
        self.assertFalse(report['scope']['optional_uvbuilder_in_main_flow'])
        with tempfile.TemporaryDirectory() as folder:
            path = save_report(report, folder)
            self.assertTrue(path.with_suffix('.html').is_file())
            self.assertEqual(json.loads(path.read_text())['version'], __version__)
        partial = analyze(document, max_monomials=1)
        self.assertEqual(partial['status'], 'partial')


class ExplicitTensors(unittest.TestCase):
    def test_finite_and_lie_generator_certificates(self):
        r = [[0, -1], [1, -1]]
        s = [[0, 1], [1, 0]]
        finite = [{'kind': 'finite', 'matrices': [matrix, matrix]} for matrix in (r, s)]
        result = invariant_tensors(finite, [2, 2], exchanges=[{'slots': [0, 1], 'sign': 1}])
        self.assertEqual(result['invariant_count'], 1)
        self.assertTrue(result['certificate']['all_residuals_zero'])
        su2 = [[[0, 1], [0, 0]], [[0, 0], [1, 0]], [[1, 0], [0, -1]]]
        lie = [{'kind': 'lie', 'matrices': [matrix, matrix]} for matrix in su2]
        self.assertEqual(invariant_tensors(lie, [2, 2])['invariant_count'], 1)
        self.assertEqual(invariant_tensors(lie, [2, 2], exchanges=[{'slots': [0, 1], 'sign': 1}])['invariant_count'], 0)
        self.assertEqual(invariant_tensors(lie, [2, 2], exchanges=[{'slots': [0, 1], 'sign': -1}])['invariant_count'], 1)

    def test_cyclotomic_constraints(self):
        zeta = Cyclotomic.root(3, 1)
        generators = [{'kind': 'finite', 'matrices': [[[zeta]], [[zeta]], [[zeta]]]}]
        self.assertEqual(invariant_tensors(generators, [1, 1, 1])['invariant_count'], 1)
        self.assertEqual(invariant_tensors([{'kind': 'finite', 'matrices': [[[zeta]]]}], [1])['invariant_count'], 0)


if __name__ == '__main__':
    unittest.main(verbosity=2)
