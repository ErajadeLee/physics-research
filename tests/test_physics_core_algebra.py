# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""The exact algebra layer takes matrices and polynomials, never field tables."""
from itertools import product
import json
from random import Random
import unittest

import sympy as sp

from physics_core import ResourceLimit
from physics_core.algebra import (PolynomialIdeal, analyze_relations, basis_invariants,
                                  polynomial_expression, rank_strata, unitary_intertwiner)


class IdealTests(unittest.TestCase):
    def test_ideal_membership_and_real_zero_set_are_different(self):
        r = analyze_relations({"real_symbols": ["x"], "relations": ["x**2"], "queries": ["x", "x**3"]})
        self.assertEqual(r["status"], "complete")
        self.assertEqual(r["witness"], {"x": "0"})
        self.assertEqual([q["member"] for q in r["queries"]], [False, True])
        self.assertEqual(r["queries"][0]["remainder"], "x")
        self.assertEqual(r["groebner_basis"], ["x**2"])
        json.dumps(r)

    def test_real_empty_unknown_and_inconsistent(self):
        unit = PolynomialIdeal(["x"], ["x-1", "x"])
        self.assertTrue(unit.unit_ideal)
        self.assertTrue(unit.contains("1"))
        self.assertEqual(unit.describe()["real_status"], "empty")
        empty = PolynomialIdeal(["x", "y"], ["x**2+y**2+1"])
        self.assertFalse(empty.unit_ideal)
        self.assertEqual(empty.describe()["real_status"], "empty")
        self.assertEqual(PolynomialIdeal(["x"], ["x**3-7"]).describe()["real_status"], "unknown")
        self.assertEqual(PolynomialIdeal(["x", "y"], ["x+y-17"]).describe()["real_status"], "witnessed")

    def test_algebraic_extension(self):
        ideal = PolynomialIdeal(["x", "y"], ["x-sqrt(2)", "y-sqrt(3)"])
        self.assertTrue(ideal.contains("(x*y)**2 - 6"))
        self.assertEqual(ideal.reduce("x*y"), sp.sqrt(6))
        self.assertEqual(ideal.describe()["witness"], {"x": "sqrt(2)", "y": "sqrt(3)"})
        rational = PolynomialIdeal(["x"], ["x-2"])
        self.assertEqual(rational.reduce("sqrt(2)*x"), 2*sp.sqrt(2))

    def test_reference_groebner_and_remainders(self):
        x, y = sp.symbols("x y", real=True)
        rng = Random(15678)
        powers = [1, x, y, x**2, y**2, x*y]
        for index in range(24):
            equations = [sum(m*rng.randint(-2, 2) for m in powers) for _ in range(rng.randint(1, 4))]
            with self.subTest(index=index):
                actual = PolynomialIdeal([x, y], equations)
                reference = sp.groebner(equations, x, y, order="lex", domain=sp.QQ)
                self.assertEqual(tuple(reference), actual.groebner_basis)
                probe = x*y**3+2*x-y+1
                self.assertEqual(reference.reduce(probe)[1], actual.reduce(probe))

    def test_input_restrictions(self):
        for bad in (False, 2.0, "1.0*x", "x/y", "x**y", "x**-2", "sqrt(x)",
                    "x.__class__", "__import__('os')", "f(x)", "1/0", "t", "x=0"):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                polynomial_expression(bad, ["x", "y"])
        with self.assertRaises(ValueError):
            rank_strata([[1, True]], ["x"])
        with self.assertRaises(ValueError):
            analyze_relations({"real_symbols": ["x"], "arguments": []})

    def test_resource_coverage(self):
        cfg = {"real_symbols": ["x", "y"], "relations": ["(x+y)**6"], "queries": ["x"]}
        for limits in (dict(max_terms=3), dict(max_degree=4), dict(max_operations=2)):
            with self.subTest(limits=limits):
                r = analyze_relations(cfg, **limits)
                self.assertEqual(r["status"], "partial")
                self.assertTrue(r["diagnostics"])
        ideal = PolynomialIdeal(["x"], ["x**2-1"], max_operations=40)
        with self.assertRaises(ResourceLimit):
            for _ in range(20):
                ideal.reduce("x**2")


class RankTests(unittest.TestCase):
    def test_missing_rank_between_two_nested_ideals(self):
        # Rank 1 has no real point even though the 2x2 minors generate a
        # proper non-radical ideal different from the 1x1 minors.
        labels = rank_strata([["x", "y", 0], [0, "x", "y"]], ["x", "y"])["rank_at_most"]
        self.assertEqual(labels[1]["groebner_basis"], ["x**2", "x*y", "y**2"])
        self.assertEqual(labels[1]["real_status"], "witnessed")
        self.assertEqual([row["rank_status"] for row in labels], ["witnessed", "empty", "witnessed"])

    def test_compressed_pencil_matches_full_matrix(self):
        x, y = sp.symbols("x y", real=True)
        a = sp.Matrix([[1,x,0], [y,0,x], [0,0,y], [0,0,-y], [0,0,0]])
        result = rank_strata(a, [x, y])
        self.assertEqual(result["rank_offset"], 1)
        self.assertEqual(result["reduced_shape"], [2,2])
        self.assertLess(result["minors"], 10)
        for u, v in product(range(-2, 3), repeat=2):
            at = {x: u, y: v}
            rank = a.subs(at).rank()
            for row in result["rank_at_most"]:
                gb = [polynomial_expression(f, [x,y]) for f in row["groebner_basis"]]
                self.assertEqual(all(f.subs(at) == 0 for f in gb), rank <= row["rank"])
        json.dumps(result)

    def test_algebraic_witness_and_constraint(self):
        x, y = sp.symbols("x y", real=True)
        matrix = sp.Matrix([[sp.sqrt(2), x], [x, sp.sqrt(2)]])
        rows = rank_strata(matrix, [x,y])["rank_at_most"]
        self.assertEqual(rows[1]["groebner_basis"], ["x**2 - 2"])
        self.assertTrue(rows[1]["rank_witness"])
        restricted = rank_strata(matrix, [x,y], ["x**2-2"])["rank_at_most"]
        self.assertEqual(restricted[2]["rank_status"], "empty")
        self.assertEqual(restricted[1]["rank_status"], "witnessed")

    def test_budget_for_minors_and_zero_size(self):
        with self.assertRaises(ResourceLimit):
            rank_strata([["x", 0], [0, "y"]], ["x", "y"], max_minors=2)
        rows = rank_strata(sp.zeros(2,0), ["t"])["rank_at_most"]
        self.assertEqual(len(rows), 1)
        self.assertEqual(rows[0]["rank_status"], "witnessed")
        empty = rank_strata([[0]], ["x"], ["x", "x+1"])["rank_at_most"]
        self.assertTrue(all(v["rank_status"] == "empty" for v in empty))


class IntertwinerTests(unittest.TestCase):
    def test_common_unitary_replayed(self):
        a = [sp.diag(1,3), sp.Matrix([[0,sp.I],[-sp.I,1]])]
        known = sp.Matrix([[1,sp.I],[sp.I,1]])/sp.sqrt(2)
        b = [known.H*x*known for x in a]
        self.assertEqual(basis_invariants(a), basis_invariants(b))
        result = unitary_intertwiner(a, b)
        self.assertEqual(result["status"], "found")
        u = result["matrix"]
        self.assertEqual(u.H*u, sp.eye(2))
        self.assertTrue(all((u.H*m*u-n).applyfunc(sp.simplify) == sp.zeros(2) for m,n in zip(a,b)))

    def test_real_degenerate_spectrum(self):
        x = sp.diag(1,1,2)
        v = sp.Matrix([[1,2,2],[2,1,-2],[2,-2,1]])/3
        y = v.T*x*v
        result = unitary_intertwiner([x], [y], real=True)
        self.assertEqual(result["status"], "found")
        u = result["matrix"]
        self.assertEqual(u.T*x*u, y)

    def test_same_invariants_do_not_establish_equivalence(self):
        a = [sp.Matrix([[0,1],[1,0]]), sp.Matrix([[0,sp.I],[-sp.I,0]]), sp.diag(1,-1)]
        b = [a[0], -a[1], a[2]]
        self.assertEqual(basis_invariants(a), basis_invariants(b))
        self.assertEqual(unitary_intertwiner(a, b)["reason"], "zero_intertwiner_space")
        self.assertEqual(unitary_intertwiner(a, b, max_trials=1)["status"], "undetermined")
        self.assertEqual(unitary_intertwiner([sp.eye(2)], [sp.diag(1,2)])["status"], "inequivalent")

    def test_invalid_matrix_and_budget(self):
        for bad in ([[0,1],[0,1]], [[1.5]], [["x"]]):
            with self.assertRaises(ValueError):
                basis_invariants([bad])
        with self.assertRaises(ResourceLimit):
            unitary_intertwiner([sp.eye(2)], [sp.eye(2)], max_operations=1)
        with self.assertRaises(ResourceLimit):
            basis_invariants([sp.eye(2)], max_operations=1)
        with self.assertRaises(ValueError):
            unitary_intertwiner([sp.eye(2)], [sp.Matrix([[0,sp.I],[-sp.I,1]])], real=True)


if __name__ == "__main__":
    unittest.main()
