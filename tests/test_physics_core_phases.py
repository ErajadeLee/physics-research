# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact homogeneous lifts of rational phase constraints."""
from fractions import Fraction as F
from itertools import product
import unittest

from physics_core import ResourceLimit
from physics_core.phase_equations import solve_phase_equations


class PhaseEquationsTests(unittest.TestCase):
    def test_zero_and_empty(self):
        self.assertEqual(solve_phase_equations([], [], 0), ())
        self.assertEqual(solve_phase_equations([], [], 3), (0, 0, 0))
        self.assertIsNone(solve_phase_equations([[]], ["1/3"], 0))
        self.assertEqual(solve_phase_equations([[1]], [3], 1), (0,))

    def test_continuous_projection(self):
        q = solve_phase_equations([[2, 2], [3, 0]], ["1/3", F(1, 7)], 2)
        self.assertEqual((2*q[0]+2*q[1]) % 1, F(1, 3))
        self.assertEqual((3*q[0]) % 1, F(1, 7))
        self.assertTrue(all(isinstance(x, F) and 0 <= x < 1 for x in q))

    def test_finite_projection_and_inconsistency(self):
        for a, b in product(range(-2, 3), repeat=2):
            for u, v in product(range(3), repeat=2):
                # In one variable, a nontrivial constraint fixes theta in
                # (1/(3|a|)) Z / Z. The sixths grid includes every solution.
                q = solve_phase_equations([[a], [b]], [F(u, 3), F(v, 3)], 1)
                possible = any((a*i-2*u) % 6 == (b*i-2*v) % 6 == 0 for i in range(6))
                with self.subTest(a=a, b=b, u=u, v=v):
                    self.assertEqual(q is not None, possible)
                    if q is not None:
                        self.assertEqual((a*q[0]) % 1, F(u, 3))
                        self.assertEqual((b*q[0]) % 1, F(v, 3))

    def test_types_and_budget(self):
        for rows, q in (([[1]], [True]), ([[1]], [0.1]), ([[1.0]], ["1/2"]),
                        ([[1]], ["1/0"]), ([[]], [0]), ([[1]], [])):
            with self.assertRaises(ValueError):
                solve_phase_equations(rows, q, 1)
        with self.assertRaises(ResourceLimit):
            solve_phase_equations([[1]], ["1/2"], 1, max_operations=3)


if __name__ == "__main__":
    unittest.main()
