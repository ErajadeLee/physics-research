"""Checks for the represented declared phases in the rephasing quotient."""

from fractions import Fraction
from itertools import product
import os
import unittest

from model_analysis.analysis import normalize_model
from model_analysis.lie import ResourceLimit
from model_analysis.rephasing_known import known_rephasings


def model(groups, representations):
    return normalize_model({'groups': groups, 'fields': [
        {'id': f'X{i}', 'spin': 'scalar', 'representations': dict(zip(
            [g['id'] for g in groups], row))} for i, row in enumerate(representations)]})


def finite_image(report):
    """Expand small returned groups to avoid relying on the chosen basis."""
    rows = report['finite']
    return {tuple(sum(Fraction(power * row[i], order) for power, (order, row)
                      in zip(powers, rows)) % 1 for i in range(len(report['field_order'])))
            for powers in product(*(range(order) for order, _ in rows))}


class KnownRephasingsTests(unittest.TestCase):
    def test_triplets_antitriplets_and_doublets_transform_under_two_centers(self):
        groups = [{'id': 'c', 'kind': 'lie', 'family': 'A', 'rank': 2},
                  {'id': 'w', 'kind': 'lie', 'family': 'A', 'rank': 1}]
        fields = [([1, 0], [1]), ([0, 1], [0]), ([1, 1], [2])]
        actual = finite_image(known_rephasings(model(groups, fields)))
        expected = {((Fraction(i, 3)+Fraction(j, 2)) % 1, Fraction(-i, 3) % 1, 0)
                    for i in range(3) for j in range(2)}
        self.assertEqual(actual, expected)

    def test_nonsimply_laced_center_convention_and_noncyclic_spin_center(self):
        for family, expected in [('B', [0, 0, 1]), ('C', [1, 0, 1])]:
            groups = [{'id': 'G', 'kind': 'lie', 'family': family, 'rank': 3}]
            fields = [([1, 0, 0],), ([0, 1, 0],), ([0, 0, 1],)]
            self.assertEqual(known_rephasings(model(groups, fields))['finite'], [(2, expected)])
        groups = [{'id': 'G', 'kind': 'lie', 'family': 'D', 'rank': 4}]
        fields = [([1, 0, 0, 0],), ([0, 0, 0, 1],), ([0, 0, 1, 0],)]
        actual = finite_image(known_rephasings(model(groups, fields)))
        self.assertEqual(actual, {(0, 0, 0), (.5, .5, 0), (.5, 0, .5), (0, .5, .5)})

    def test_center_quotient_uses_only_the_image_seen_by_fields(self):
        groups = [{'id': 'G', 'kind': 'lie', 'family': 'A', 'rank': 3,
                   'center_quotient_order': 2}]
        fields = [([0, 1, 0],), ([1, 0, 1],)]
        self.assertEqual(known_rephasings(model(groups, fields))['finite'], [(2, [1, 0])])

    def test_fractional_unit_u1_and_declared_z2_compensate_in_a_vev(self):
        groups = [{'id': 'Y', 'kind': 'u1', 'charge_unit': '1/6'},
                  {'id': 'Z', 'kind': 'cyclic', 'order': 2}]
        data = model(groups, [('1/3', 1), ('1/6', 0), ('0', 1)])
        before = known_rephasings(data)
        self.assertIn([2, 1, 0], before['continuous'])
        after = known_rephasings(data, ['X0'])
        self.assertFalse(after['continuous'])
        # 2 theta + k/2 = 0 mod 1. Both separate generators rotate X0,
        # but their combined image has order four.
        self.assertEqual(finite_image(after), {(0, Fraction(j, 4), Fraction(j % 2, 2))
                                               for j in range(4)})

    def test_global_and_gauge_continuous_factors_retain_diagonal_subgroup(self):
        groups = [{'id': 'Y', 'kind': 'u1'}, {'id': 'A', 'kind': 'u1', 'role': 'global'}]
        data = model(groups, [(1, 1), (1, 0), (0, 1)])
        report = known_rephasings(data, ['X0'])
        direction, = report['continuous']
        self.assertIn(direction, [[0, 1, -1], [0, -1, 1]])
        self.assertFalse(report['finite'])

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_finite_character_image_is_sensitive_to_a_nonfaithful_kernel(self):
        # A4 has trivial center, yet its nontrivial singlets act by Z3.
        groups = [{'id': 'A', 'kind': 'finite', 'order': 12, 'catalog_id': 3}]
        data = model(groups, [(2,), (3,)])
        self.assertEqual(finite_image(known_rephasings(data)), {
            (Fraction(i, 3), Fraction(-i, 3) % 1) for i in range(3)})
        faithful = model(groups, [(2,), (3,), (4,)])
        self.assertFalse(known_rephasings(faithful)['finite'])
        # Q8 has a genuine Z2 center on its doublet.
        quaternion = [{'id': 'Q', 'kind': 'finite', 'order': 8, 'catalog_id': 4}]
        data = model(quaternion, [(5,), (1,)])
        self.assertEqual(known_rephasings(data)['finite'], [(2, [1, 0])])

    def test_real_sign_and_universal_fermion_parity_are_retained(self):
        data = normalize_model({'groups': [{'id': 'Z', 'kind': 'cyclic', 'order': 2}],
                                'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real',
                                            'representations': {'Z': 1}},
                                           {'id': 'D', 'kind': 'dirac'}]})
        self.assertEqual(finite_image(known_rephasings(data)), {
            (a, b, b) for a in (0, .5) for b in (0, .5)})
        self.assertEqual(finite_image(known_rephasings(data, ['S'])), {(0, 0, 0), (0, .5, .5)})
        with self.assertRaises(ValueError):
            known_rephasings(data, ['D_L'])
        with self.assertRaises(ResourceLimit):
            known_rephasings(data, max_operations=1)

    def test_empty_image_and_budget_are_explicit(self):
        data = normalize_model({'groups': [], 'fields': []})
        result = known_rephasings(data)
        self.assertEqual((result['continuous'], result['finite']), ([], []))
        with self.assertRaises(ValueError):
            known_rephasings(data, max_operations=False)
        with self.assertRaises(ValueError):
            known_rephasings(data, ['ghost'])


if __name__ == '__main__':
    unittest.main()
