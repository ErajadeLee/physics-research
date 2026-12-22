# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Tests against explicit enumeration in nonnegative integer degree."""
from itertools import combinations_with_replacement
import json
from random import Random
import unittest

from physics_core.integer_minimum import minimum_degree


def brute_force(target, columns, moduli, bound):
    for degree in range(bound + 1):
        minima = []
        for path in combinations_with_replacement(range(len(columns)), degree):
            values = [v + sum(columns[j][i] for j in path)
                      for i, v in enumerate(target)]
            if not any(x % m if m else x for x, m in zip(values, moduli)):
                minima.append([path.count(j) for j in range(len(columns))])
        if minima:
            return degree, minima
    return None, []


class IntegerMinimumTests(unittest.TestCase):
    def test_no_coordinates_or_no_columns(self):
        for t, c, m in (([], [], []), ([], [[], []], []), ([4], [[1]], [2]),
                        ([0, 1], [], [0, 1])):
            result = minimum_degree(t, c, m, max_degree=0)
            self.assertEqual(result["minimum_degree"], 0)
            self.assertEqual(result["solutions"], [[0] * len(c)])
            self.assertTrue(result["solutions_complete"])
            self.assertEqual(result, json.loads(json.dumps(result)))
        self.assertEqual(minimum_degree([1], [], [0])["status"], "impossible")
        self.assertEqual(minimum_degree([1], [[0]], [2])["status"], "impossible")

    def test_duplicate_columns_and_conjugates(self):
        r = minimum_degree([-2, 1], [[1, 1], [1, 1], [-1, -1], [0, 3]], [0, 3])
        self.assertEqual(r["minimum_degree"], 2)
        self.assertEqual(r["solutions"], [[2, 0, 0, 0], [1, 1, 0, 0], [0, 2, 0, 0]])
        self.assertTrue(r["solutions_complete"])
        r = minimum_degree([3], [[1], [-1]], [6])
        self.assertEqual(r["solutions"], [[3, 0], [0, 3]])

    def test_obstruction_certificates(self):
        r = minimum_degree([1], [[2], [-4]], [6])
        self.assertEqual(r["proof"]["kind"], "coordinate_gcd")
        self.assertEqual(r["status"], "impossible")
        r = minimum_degree([1], [[2], [3]], [0])
        self.assertEqual(r["proof"]["kind"], "one_sided")
        self.assertEqual(r["status"], "impossible")
        for target, columns, moduli in [
                ([1, 0], [[1, 1], [-1, -1]], [0, 0]),
                ([-1, 0], [[1, 1], [1, -1]], [0, 0]),
                ([1, 0], [[1, 1]], [2, 2]),
                ([1, 0], [[1, 1], [-1, -1]], [0, 4])]:
            r = minimum_degree(target, columns, moduli, max_degree=0)
            self.assertEqual(r["status"], "impossible")
            self.assertEqual(r["proof"]["kind"], "smith_character")
            p, d = r["proof"]["direction"], r["proof"]["divisor"]

            def pairing(v):
                s = sum(x * y for x, y in zip(p, v))
                return s % d if d else s

            self.assertTrue(all(not pairing(v) for v in columns))
            for i, m in enumerate(moduli):
                self.assertEqual(pairing([m * (i == j) for j in range(len(p))]), 0)
            self.assertTrue(pairing(target))

    def test_degree_cap_is_not_an_obstruction(self):
        # -1 is in the unrestricted lattice of -2, -3. Nonnegative
        # exponents cannot make -1, but the search cutoff is not a proof.
        r = minimum_degree([1], [[-2], [-3]], [0], max_degree=3)
        self.assertEqual(r["status"], "undetermined")
        self.assertEqual(r["proof"]["lower_bound"], 4)
        self.assertFalse(r["solutions_complete"])
        r = minimum_degree([-5], [[1]], [0], max_degree=4)
        self.assertEqual(r["status"], "undetermined")
        self.assertEqual(minimum_degree([-5], [[1]], [0], max_degree=5)["solutions"], [[5]])
        r = minimum_degree([1], [[-1]], [0], max_degree=0)
        self.assertEqual(r["status"], "undetermined")

    def test_cutoffs_preserve_witnesses(self):
        for limit in (1, 9, 10, 11):
            r = minimum_degree([-3], [[1]] * 3, [0], max_solutions=limit)
            self.assertEqual(r["status"], "found")
            self.assertEqual(r["minimum_degree"], 3)
            self.assertEqual(len(r["solutions"]), min(limit, 10))
            self.assertEqual(r["solutions_complete"], limit >= 10)
        observed = set()
        for budget in range(1, 100):
            r = minimum_degree([-3], [[1]] * 3, [0], max_operations=budget)
            observed.add((r["status"], r["solutions_complete"]))
            self.assertLessEqual(r["operations_charged"], budget)
            if r["status"] == "found":
                self.assertTrue(r["solutions"])
                self.assertTrue(all(sum(n) == 3 for n in r["solutions"]))
        self.assertEqual(observed, {("undetermined", False), ("found", False), ("found", True)})

    def test_high_degree_and_integer_limits(self):
        r = minimum_degree([-1200], [[1]], [0], max_degree=1200)
        self.assertEqual(r["solutions"], [[1200]])
        x = (1 << 500) + 7
        r = minimum_degree([x], [[-x]], [0])
        self.assertEqual(r["solutions"], [[1]])
        self.assertEqual(minimum_degree([1 << 512], [], [0])["status"], "undetermined")
        r = minimum_degree([1] * 600, [[1] * 600] * 500, [2] * 600)
        self.assertEqual(r["proof"]["kind"], "input_limit")

    def test_invalid_types(self):
        for t, c, m in (([1], [[1]], [-1]), ([1], [[1]], [True]),
                        ([True], [[0]], [0]), ([0], [[2.0]], [0]),
                        ([], [False], []), ([0], [], []), ([0], [[]], [0]),
                        ([0], {}, [0]), ([0], [[0]], "1")):
            with self.assertRaises(ValueError):
                minimum_degree(t, c, m)
        for options in ({"max_degree": -1}, {"max_degree": False},
                        {"max_solutions": 0}, {"max_operations": 1.1}):
            with self.assertRaises(ValueError):
                minimum_degree([], [], [], **options)

    def test_exhaustive_small_degree_crosscheck(self):
        rnd = Random(1604)
        for trial in range(180):
            width = rnd.randint(1, 4)
            count = rnd.randint(1, 6)
            target = [rnd.randint(-5, 5) for _ in range(width)]
            moduli = [rnd.choice((0, 0, 1, 2, 3, 4, 6)) for _ in range(width)]
            columns = [[rnd.randint(-3, 3) for _ in range(width)] for _ in range(count)]
            bound = 4
            expected, solutions = brute_force(target, columns, moduli, bound)
            with self.subTest(trial=trial):
                r = minimum_degree(target, columns, moduli, max_degree=bound)
                self.assertEqual(r["minimum_degree"], expected)
                self.assertEqual(r["solutions"], solutions)
                if expected is not None:
                    self.assertTrue(r["solutions_complete"])
                    self.assertEqual(r["status"], "found")
                elif all(moduli) and r["status"] == "impossible":
                    # Check finite impossibility independently by closure.
                    closure = {(0,) * width}
                    pending = list(closure)
                    while pending:
                        step = pending.pop()
                        for column in columns:
                            v = tuple((a + b) % m for a, b, m in zip(step, column, moduli))
                            if v not in closure:
                                closure.add(v)
                                pending.append(v)
                    self.assertNotIn(tuple(-x % m for x, m in zip(target, moduli)), closure)


if __name__ == "__main__":
    unittest.main()
