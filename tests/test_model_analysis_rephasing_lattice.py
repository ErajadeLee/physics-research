# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Checks against exact finite grids and continuous symmetry examples."""

from fractions import Fraction
from itertools import product
from math import gcd, lcm
import unittest

from model_analysis.lie import ResourceLimit
from model_analysis.rephasing_lattice import solve_rephasings


def _orbit(generators, n):
    """Enumerate the generated subgroup of Q^n/Z^n, independent of Smith."""
    points = {(0,)*n}
    for order, vector in generators:
        points = {tuple((x + Fraction(j*v, order)) % 1 for x, v in zip(p, vector))
                  for p in points for j in range(order)}
    return points


class RephasingLatticeTests(unittest.TestCase):
    def test_finite_coset_order_can_differ_from_field_order(self):
        answer = solve_rephasings([[4]], 1, known_finite=[(2, [1])])
        self.assertEqual(answer['rank'], 0)
        g, = answer['finite']
        self.assertEqual((g['order'], g['denominator']), (2, 4))
        self.assertIn(g['charges'][0], (1, 3))

    def test_finite_quotients_agree_with_exhaustive_phase_grids(self):
        for a, b in product(range(2, 7), repeat=2):
            rows = [(a, 0), (0, b), (2, -2)]
            full = {(x, y) for x, y in _orbit([(a, [1, 0]), (b, [0, 1])], 2)
                    if (2*x-2*y) % 1 == 0}
            order = lcm(a, b)
            for x, y in sorted(full):
                with self.subTest(a=a, b=b, x=x, y=y):
                    # Include nonfaithful actions and repeated input generators.
                    known = [(order, [int(x*order), int(y*order)])]*2
                    answer = solve_rephasings(rows, 2, known_finite=known)
                    self.assertEqual(answer['rank'], 0)
                    self.assertEqual(len(full), answer['component_group_order']*len(_orbit(known, 2)))
                    lifts = [(g['denominator'], g['charges']) for g in answer['finite']]
                    self.assertEqual(_orbit(known+lifts, 2), full)
                    known_orbit = _orbit(known, 2)
                    for g in answer['finite']:
                        actual = next(t for t in range(1, g['denominator']+1)
                                      if tuple(Fraction(t*q, g['denominator']) % 1
                                               for q in g['charges']) in known_orbit)
                        self.assertEqual(actual, g['order'])

    def test_dependent_continuous_and_overlapping_discrete_generators(self):
        # H = common circle times Z2. A diagonal sign is already in the circle.
        known = [[2, 2], [-3, -3]]
        rows = [[2, -2]]
        answer = solve_rephasings(rows, 2, known_continuous=known,
                                   known_finite=[(2, [1, 1])])
        self.assertEqual((answer['rank'], answer['component_group_order']), (0, 2))
        lifted, = answer['finite']
        x, y = lifted['charges']
        self.assertEqual(Fraction(x-y, lifted['denominator']) % 1, Fraction(1, 2))
        quotient = solve_rephasings(rows, 2, known_continuous=known,
                                    known_finite=[(2, [1, 0]), (2, [0, 1]), (2, [1, 1])])
        self.assertEqual((quotient['rank'], quotient['component_group_order']), (0, 1))

    def test_lifted_circle_is_primitive_and_independent_of_known_u1(self):
        answer = solve_rephasings([[1, 1, -2]], 3, known_continuous=[[1, 1, 1]],
                                   known_finite=[(5, [-1, 1, 0])])
        self.assertEqual(answer['rank'], 1)
        self.assertFalse(answer['finite'])
        (x, y, z), = answer['continuous']
        self.assertEqual(x+y, 2*z)
        self.assertNotEqual(x, y)
        self.assertEqual(gcd(x, y, z), 1)

    def test_two_independent_torsion_generators_and_no_fields(self):
        answer = solve_rephasings([[2, 0, 0], [0, 6, 0]], 3)
        self.assertEqual([g['order'] for g in answer['finite']], [2, 6])
        self.assertEqual(answer['rank'], 1)
        empty = solve_rephasings([[]], 0, known_continuous=[[]], known_finite=[(2, [])])
        self.assertEqual((empty['rank'], empty['component_group_order']), (0, 1))
        self.assertEqual(solve_rephasings([], 3, known_continuous=[[0, 0, 1]])['rank'], 2)

    def test_known_subgroup_must_really_be_a_symmetry(self):
        with self.assertRaisesRegex(ValueError, 'preserve'):
            solve_rephasings([[1, -1]], 2, known_continuous=[[2, 1]])
        with self.assertRaisesRegex(ValueError, 'preserve'):
            solve_rephasings([[1]], 1, known_finite=[(3, [1])])
        with self.assertRaisesRegex(ValueError, 'preserve'):
            solve_rephasings([[1]], 1, known_continuous=[[1]])

    def test_invalid_inputs_and_explicit_budgets(self):
        for row in ([[1.0]], [[True]], [['1']], [[]]):
            with self.assertRaises(ValueError):
                solve_rephasings(row, 1)
        with self.assertRaises(ValueError):
            solve_rephasings([], 1, known_finite=[(0, [1])])
        with self.assertRaises(ResourceLimit):
            solve_rephasings([], 10**8, max_operations=100)
        with self.assertRaises(ResourceLimit):
            solve_rephasings([], 2, known_finite=[(2, [1, 0]), (3, [1, 1])], max_operations=10)


if __name__ == '__main__':
    unittest.main()
