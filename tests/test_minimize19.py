# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Optimization checks independent of any physics model."""
from copy import deepcopy
from fractions import Fraction
from importlib.resources import files
from itertools import product
import json
import unittest

import numpy as np

from physics_core.minimize import minimize_box, quadratic_box


class BoxTests(unittest.TestCase):
    def test_projected_stationarity(self):
        def cost(x):
            self.assertTrue(0 <= x[0] <= 2 and -1 <= x[1] <= .5 and x[2] == 2)
            return np.sum((x-1)**2)
        for grad in [None, lambda x: 2*(x-1)]:
            report = minimize_box(cost, [[2, -1, 2],[0,0,2]], [[0,2],[-1,.5],[2,2]],
                                  gradient=grad)
            self.assertEqual(report["status"], "complete")
            self.assertFalse(report["global_search"])
            self.assertEqual(len(report["solutions"]), 2)
            for row in report["solutions"]:
                np.testing.assert_allclose(row["x"], [1,.5,2], atol=1e-7)
                self.assertTrue(row["converged"])
                self.assertLessEqual(row["projected_gradient"], 1e-7)
            json.dumps(report, allow_nan=False)

    def test_nonlinear(self):
        def rosen(x):
            a,b = x
            return (1-a)**2 + 100*(b-a*a)**2
        result = minimize_box(rosen, [[-1.2,1],[0,0]], [[-3,3],[-2,2]])
        self.assertLess(result["best"]["value"], 1e-13)
        np.testing.assert_allclose(result["best"]["x"], [1,1], atol=1e-6)
        short = minimize_box(rosen, [[-1.2,1]], [[-3,3],[-2,2]], max_iter=1)
        self.assertEqual(short["status"], "partial")
        self.assertEqual(short["best"]["reason"], "iteration_limit")

    def test_partial(self):
        def cost(x):
            return float("inf") if x[0] < -1 else x[0]**2
        out = minimize_box(cost, [[-2],[2]], [[-2,2]])
        self.assertEqual(out["status"], "partial")
        self.assertEqual(out["best"]["start_index"], 1)
        self.assertAlmostEqual(out["best"]["x"][0], 0.)
        invalid = minimize_box(cost, [[-2]], [[-2,2]])
        self.assertIsNone(invalid["best"])
        self.assertEqual(invalid["solutions"], [])
        bad = minimize_box(cost, [[-1]], [[-2,2]])
        self.assertEqual(bad["best"]["reason"], "invalid_gradient")
        json.dumps([invalid,bad,out], allow_nan=False)

    def test_inputs(self):
        base = dict(fun=lambda x: x[0]**2, starts=[[1]], bounds=[[-2,2]])
        for opts in [dict(starts=[]), dict(starts=[[3]]), dict(starts=[[1,2]]),
                     dict(bounds=[[2,-2]]), dict(tol=0), dict(max_iter=True),
                     dict(starts=[[np.nan]]), dict(bounds=[[-1,np.inf]]), dict(bounds=[[-1,True]]),
                     dict(gradient=lambda x: [1,2])]:
            with self.assertRaises(ValueError):
                minimize_box(**dict(base, **opts))


class CertificateTests(unittest.TestCase):
    def test_flat_example(self):
        config = json.loads(files("physics_core").joinpath("examples","box_flat.json").read_text("utf8"))
        original = deepcopy(config)
        result = quadratic_box(config)
        self.assertEqual(config, original)
        self.assertEqual(result["flat_dimension"], 1)
        self.assertEqual(result["certificate"]["gap"], "0")
        self.assertTrue(result["certificate"]["global"])
        self.assertTrue(result["certificate"]["psd"])
        self.assertEqual(result["certificate"]["value"], "-1")
        json.dumps(result, allow_nan=False)

    def test_exact_rational_and_boundary(self):
        config = dict(matrix=[[3,1],[1,3]], linear=["1/3","-2/3"], bounds=[[-1,1],[-1,1]])
        out = quadratic_box(config)
        self.assertEqual(out["certificate"]["x"], ["-5/24","7/24"])
        self.assertEqual(out["certificate"]["lower_bound"], "-19/144")
        out = quadratic_box(dict(config, bounds=[[0,1],[0,"1/5"]]))
        self.assertEqual(out["certificate"]["x"], ["0","1/5"])
        self.assertTrue(out["certificate"]["global"])
        self.assertEqual(out["flat_dimension"], 0)

    def test_singular_convex_faces(self):
        out = quadratic_box(dict(matrix=[[2,2],[2,2]], linear=[-2,-2], bounds=[[0,1],[0,1]]))
        self.assertEqual(out["certificate"]["rank"], 1)
        self.assertEqual(out["flat_dimension"], 1)
        self.assertEqual(out["certificate"]["x"], ["1/2", "1/2"])
        self.assertEqual(out["certificate"]["flat_directions"],
                         [dict(direction=["-1","1"], interval=["-1/2","1/2"])])
        out = quadratic_box(dict(matrix=[[0,0],[0,1]], linear=[1,0], bounds=[[0,1],[-1,1]]))
        self.assertEqual(out["flat_dimension"], 0)
        self.assertEqual(out["certificate"]["x"], ["0","0"])

    def test_indefinite_stationary_point(self):
        cfg = dict(matrix=[[0,1],[1,0]], linear=[0,0], bounds=[[-1,1]]*2)
        r = quadratic_box(dict(cfg, starts=[[0,0]]))
        self.assertTrue(r["best"]["converged"])
        self.assertFalse(r["certificate"]["global"])
        self.assertFalse(r["certificate"]["psd"])
        self.assertEqual(r["certificate"]["gap"], "1")
        self.assertEqual(r["status"], "partial")
        r = quadratic_box(dict(matrix=[[-2]], linear=[0], bounds=[[-1,1]]))
        self.assertTrue(r["certificate"]["global"])
        self.assertEqual(r["certificate"]["lower_bound"], "-1")

    def test_grid_bound(self):
        rng = np.random.default_rng(14)
        grid = list(product(range(-2,3), repeat=3))
        for _ in range(12):
            m = rng.integers(-5,6,(3,3))
            A = m+m.T
            b = rng.integers(-2,3,3)
            config = dict(matrix=A.tolist(), linear=b.tolist(), bounds=[[-2,2]]*3)
            cert = quadratic_box(config)["certificate"]
            minimum = min(int(x@(A@x))//2 + int(b@x) for x in grid)
            self.assertLessEqual(Fraction(cert["lower_bound"]), minimum)

    def test_bad_inputs(self):
        base = dict(matrix=[[1,0],[0,1]], linear=[0,0], bounds=[[-2,2]]*2)
        for opts in [dict(matrix=[[1,2],[0,1]]), dict(linear=[]), dict(bounds=[[0,0]]),
                     dict(starts=[]), dict(extra=True), dict(linear=[True,1]),
                     dict(matrix=[[1,"1/0"],[0,1]]), dict(bounds=[[0,-1],[0,1]])]:
            with self.assertRaises(ValueError):
                quadratic_box(dict(base, **opts))


if __name__ == "__main__":
    unittest.main()
