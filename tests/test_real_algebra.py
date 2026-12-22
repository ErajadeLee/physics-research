# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Independent checks of the real-locus and orthant certificates."""
import json
from itertools import product
import unittest

import sympy as sp

from physics_core import ResourceLimit
from physics_core.real_algebra import analyze_real_solve, real_points, orthant_quadratic, exact_sign


class RealSystems(unittest.TestCase):
    def test_roots_filters_and_substitution(self):
        config = dict(real_symbols=["x","y"], relations=["x**2-2","y-x"], nonnegative=["x"])
        result = analyze_real_solve(config)
        self.assertEqual(result["status"], "complete")
        self.assertEqual(result["solutions"], [{"x": "sqrt(2)", "y": "sqrt(2)"}])
        self.assertTrue(result["zero_dimensional"])
        self.assertEqual(analyze_real_solve(dict(config,positive=["x-y"]))["real_status"], "empty")
        json.dumps(result, allow_nan=False)

    def test_irrational_coordinates_and_repeated_roots(self):
        r = analyze_real_solve(dict(real_symbols=["x"], relations=["(x**2-2)**2"]))
        self.assertEqual(len(r["solutions"]),2)
        x,y = sp.symbols("x y", real=True)
        r = real_points([x,y], [x*x-y, y*y-2])
        self.assertEqual(len(r["solutions"]),2)
        for p in r["solutions"]:
            self.assertEqual(sp.simplify(p[x]**2-p[y]),0)
            self.assertEqual(sp.simplify(p[y]**2-2),0)
        q = real_points([x], [x**5-x-1])
        self.assertEqual(q["status"], "complete")
        self.assertEqual(len(q["solutions"]),1)
        self.assertEqual(exact_sign(q["solutions"][0][x]-1),1)

    def test_empty_vs_witness_vs_incomplete(self):
        for eq in [["x**2+y**2+1"], ["x","x-1"], ["x**2+1","y"]]:
            r = analyze_real_solve(dict(real_symbols=["x","y"],relations=eq))
            self.assertEqual(r["real_status"],"empty")
            self.assertEqual(r["status"],"complete")
        r = analyze_real_solve(dict(real_symbols=["x","y"],relations=["x*y"],positive=["x"]))
        self.assertEqual((r["status"],r["real_status"]), ("partial","witnessed"))
        self.assertFalse(r["zero_dimensional"])
        self.assertEqual(r["solutions"][0]["y"],"0")

    def test_input_and_resource_guards(self):
        cfg = dict(real_symbols=["x"], relations=["x**2-1"])
        for extra in ({"relations":["x/2.0"]},{"relations":["sqrt(x)"]},
                      {"relations":["z"]}, {"bad":True}, {"max_variables":False}):
            with self.assertRaises(ValueError):
                analyze_real_solve(dict(cfg,**extra))
        for extra in ({"max_points":1},{"max_degree":1},{"max_operations":1}):
            r = analyze_real_solve(dict(cfg,**extra))
            self.assertEqual(r["status"],"partial")
            self.assertNotEqual(r["real_status"],"empty")


class OrthantTests(unittest.TestCase):
    def test_two_variable_copositivity_vs_analytic_criterion(self):
        for a,b,c in product((0,1,2),(-3,-2,0,2,3),(0,1,2)):
            # a x^2 + b xy + c y^2 is copositive iff b + 2 sqrt(ac) >= 0.
            with self.subTest(a=a,b=b,c=c):
                result = orthant_quadratic([[2*a,b],[b,2*c]], [0,0])
                self.assertEqual(result["bounded"], b >= 0 or b*b <= 4*a*c)
                self.assertEqual(sum(result["direction"]), 1)
                if result["bounded"]:
                    self.assertEqual(result["minimum"],0)

    def test_zero_ray_negative_linear_term_and_boundary(self):
        h = [[2,-2],[-2,2]]
        r = orthant_quadratic(h, [-1,-1])
        self.assertFalse(r["bounded"])
        self.assertEqual(r["quadratic_minimum"],0)
        self.assertEqual(r["linear_on_minimizers"],-1)
        self.assertIsNone(r["minimum"])
        r = orthant_quadratic(h, [-2,2])
        self.assertTrue(r["bounded"])
        self.assertEqual(r["minimum"],-1)
        branches = [p for p in r["stationary"] if p["dimension"]]
        self.assertEqual(branches[0]["point"][0] - branches[0]["point"][1],1)

    def test_singular_family_and_multiple_null_faces(self):
        r = orthant_quadratic(sp.ones(3)*2, [-2]*3)
        self.assertEqual(r["minimum"],-1)
        full, = [row for row in r["stationary"] if len(row["support"])==3]
        self.assertEqual(full["dimension"],2)
        self.assertEqual(sum(full["point"]),1)
        self.assertTrue(all(v>0 for v in full["point"]))
        r = orthant_quadratic(sp.zeros(3),[0,1,-1])
        self.assertFalse(r["bounded"])
        self.assertEqual(r["linear_on_minimizers"],-1)

    def test_reject_nonexact_or_unbounded_work(self):
        for args in [([[1.0]], [0]), ([[1,1],[0,1]],[0,0]), ([[1]],[1,0])]:
            with self.assertRaises(ValueError):
                orthant_quadratic(*args)
        with self.assertRaises(ResourceLimit):
            orthant_quadratic(sp.eye(10),sp.ones(10,1))
        with self.assertRaises(ResourceLimit):
            orthant_quadratic(sp.eye(2),[1,0],max_operations=1)


if __name__ == "__main__":
    unittest.main()
