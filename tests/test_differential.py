# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Reference checks for polynomial derivations and real counterexample records."""
import json
from random import Random
import unittest

import sympy as sp

from physics_core.differential import analyze_differential, directional_derivative
from physics_core.lie import ResourceLimit


def analyze(relations, direction, names=("x", "y"), **extra):
    return analyze_differential(dict(real_symbols=list(names), relations=relations,
                                     direction=direction, **extra))


class DerivationTests(unittest.TestCase):
    def test_product_rule_and_extension(self):
        x, y = sp.symbols("x y", real=True)
        p, q = 3*x**2-y, x*y+1
        direction = {"x": "sqrt(2)*y", "y": "-x/3"}

        def d(f):
            return directional_derivative(f, [x, y], direction)
        self.assertEqual(sp.expand(d(p*q) - d(p)*q - p*d(q)), 0)
        self.assertEqual(sp.expand(d(p) - (6*sp.sqrt(2)*x*y + x/3)), 0)
        self.assertEqual(d(2), 0)
        self.assertEqual(directional_derivative("x", ["x", "y"], {"x": "y"}), y)
        with self.assertRaises(ValueError):
            directional_derivative("x+y", [x, y], {"x": 1})

    def test_reference_remainders(self):
        x, y, z = variables = sp.symbols("x y z", real=True)
        rng = Random(1604)

        def draw():
            return sum(rng.randint(-2, 2)*f for f in (1, x, y, z, z**2, x*y))
        for k in range(18):
            with self.subTest(case=k):
                generators = [x - k*y, y**2 - z]
                vectors = [draw() for _ in variables]
                basis = sp.groebner(generators, *variables, order="lex", domain=sp.QQ)
                expected = [sum(f.diff(v)*b for v, b in zip(variables, vectors)) for f in generators]
                reduced = [basis.reduce(sp.expand(f))[1] for f in expected]
                result = analyze(list(map(str, generators)), dict(zip("xyz", map(str, vectors))), "xyz")
                self.assertEqual(result["status"], "complete")
                self.assertEqual(result["ideal_closed"], all(v == 0 for v in reduced))
                self.assertEqual([row["derivative"] for row in result["derivatives"]],
                                 [str(sp.expand(v)) for v in expected])
                self.assertEqual([row["remainder"] for row in result["derivatives"]],
                                 list(map(str, reduced)))
                if result["counterexample"]:
                    proof = result["counterexample"]
                    at = {s: sp.Rational(proof["point"][str(s)]) for s in variables}
                    self.assertTrue(all(g.subs(at) == 0 for g in generators))
                    self.assertEqual([str(g.subs(at)) for g in expected], proof["values"])
                    self.assertTrue(any(g.subs(at) != 0 for g in expected))

    def test_closure_with_products_and_mixed_generators(self):
        result = analyze(["x-y", "z", "2*z"], {"x": "x**2+z", "y": "y**2", "z": "x-y"}, "xyz")
        self.assertTrue(result["ideal_closed"])
        self.assertEqual(result["real_status"], "witnessed")
        self.assertEqual([d["remainder"] for d in result["derivatives"]], ["0"]*3)
        self.assertIsNone(result["counterexample"])
        json.dumps(result)
        trivial = analyze([], {})
        self.assertTrue(trivial["ideal_closed"])
        self.assertEqual(trivial["groebner_basis"], [])

    def test_nonradical_ideal_and_missing_directions(self):
        r = analyze(["x**2"], {"x": "1"})
        self.assertFalse(r["ideal_closed"])
        self.assertEqual(r["derivatives"][0]["remainder"], "2*x")
        self.assertIsNone(r["counterexample"])
        self.assertEqual(r["real_status"], "witnessed")
        # Here the sole real point is stationary despite a nonzero remainder.
        r = analyze(["x**2+y**2"], {"x": "x", "y": 0})
        self.assertFalse(r["ideal_closed"])
        self.assertEqual(r["derivatives"][0]["remainder"], "-2*y**2")
        self.assertEqual(r["witness"], {"x": "0", "y": "0"})
        self.assertIsNone(r["counterexample"])
        r = analyze(["x-y", "x**2"], {"x": 0})
        self.assertIsNone(r["ideal_closed"])
        self.assertEqual(r["missing_direction"], ["y"])
        self.assertEqual(r["status"], "partial")
        self.assertEqual(r["derivatives"], [])
        self.assertTrue(analyze(["x+y-y"], {"x": "x*y"})["ideal_closed"])

    def test_exact_real_witness_and_point_priority(self):
        r = analyze(["x**2-2"], {"x": "sqrt(2)"}, "x")
        self.assertIn(r["counterexample"]["values"][0], {"4", "-4"})
        r = analyze(["x-y"], {"x": "x*y", "y": 0},
                    points=[{"x": 1, "y": 2}, {"x": "1/2", "y": "1/2"}])
        self.assertEqual(r["points_tested"], 2)
        self.assertEqual(r["counterexample"]["values"], ["1/4"])
        self.assertEqual(r["counterexample"]["source"], "points[1]")
        self.assertIn("points[0]", r["diagnostics"][0])
        self.assertEqual(r["witness"], {"x": "1/2", "y": "1/2"})
        r = analyze(["x-7"], {"x": "y*z*t"}, "xyzt")
        self.assertEqual(r["counterexample"]["values"], ["1"])
        self.assertEqual(r["counterexample"]["point"]["x"], "7")

    def test_empty_unknown_and_sampling_cap(self):
        for relations, unit in [(["x", "x-1"], True), (["x**2+1"], False)]:
            with self.subTest(relations=relations):
                r = analyze(relations, {"x": 1})
                self.assertEqual(r["real_status"], "empty")
                self.assertEqual(r["unit_ideal"], unit)
                self.assertIsNone(r["witness"])
                self.assertIsNone(r["counterexample"])
        r = analyze(["x**3-7"], {"x": "1"}, "x")
        self.assertEqual(r["real_status"], "unknown")
        self.assertIsNone(r["counterexample"])
        r = analyze(["x-y"], {"x": "x", "y": 0}, max_points=1)
        self.assertFalse(r["ideal_closed"])
        self.assertEqual(r["points_tested"], 1)
        self.assertIsNone(r["counterexample"])

    def test_input_errors(self):
        cfg = dict(real_symbols=["x"], relations=["x"], direction={"x": 1})
        invalid = ({"direction": {"a": 0}}, {"direction": {"x": True}},
                   {"direction": {"x": "1/x"}}, {"direction": {"x": "sqrt(x)"}},
                   {"direction": {"x": "__import__('os')"}}, {"real_symbols": ["x", "x"]},
                   {"points": [{}]}, {"points": [{"x": "x"}]}, {"points": [{"x": 1.5}]},
                   {"relations": "x"}, {"direction": [1]}, {"max_operations": False},
                   {"unknown": 1}, {"max_points": 0})
        for change in invalid:
            with self.subTest(change=change), self.assertRaises(ValueError):
                analyze_differential({**cfg, **change})

    def test_budgeted_derivative_and_partial_reports(self):
        cfg = dict(real_symbols=["x", "y"], relations=["x**2"], direction={"x": "x**2+y**2"})
        for limit in (dict(max_operations=1), dict(max_degree=2), dict(max_terms=1),
                      dict(max_points=1, points=[{"x": i, "y": i} for i in range(2)])):
            with self.subTest(limit=limit):
                r = analyze_differential({**cfg, **limit})
                self.assertEqual(r["status"], "partial")
                self.assertIsNone(r["ideal_closed"])
                self.assertTrue(r["diagnostics"])
        with self.assertRaises(ResourceLimit):
            directional_derivative("x**3", ["x"], {"x": "x**2"}, max_degree=3)
        r = analyze_differential({**cfg, "max_operations": 1}, max_operations=5000)
        self.assertEqual(r["status"], "complete")


if __name__ == "__main__":
    unittest.main()
