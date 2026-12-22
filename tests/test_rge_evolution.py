# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Numerical RG checks against analytic flows and independent edge conditions."""
from copy import deepcopy
from importlib.resources import files
import json
import math
import unittest

from physics_rge.evolution import evolve, evolution_markdown


def linear(**changes):
    data = dict(real_symbols=["x"], loop_order=1, normalization="d/d ln mu",
                beta={"x": "x"}, initial={"x": 1.}, mu_start=1., mu_end=10.,
                samples=3)
    return {**data, **changes}


def example(name):
    return json.loads(files("physics_rge").joinpath("examples", name+".json").read_text(encoding="utf8"))


class EvolutionTests(unittest.TestCase):
    def checked(self, config):
        saved = deepcopy(config)
        result = evolve(config)
        self.assertEqual(config, saved)
        json.dumps(result, allow_nan=False)
        self.assertIn(result["status"], evolution_markdown(result))
        if result["complete"]:
            self.assertEqual(result["status"], "complete")
            self.assertEqual(result["trajectory"][-1], result["final"])
            self.assertTrue(result["statistics"]["max_accepted_error_ratio"] <= 1.)
        return result

    def test_cubic_gauge_system_and_reverse(self):
        data = example("run_gauge")
        result = self.checked(data)
        self.assertTrue(result["complete"])
        self.assertEqual(len(result["trajectory"]), 5)
        coefficients = {"g_color": -7, "g_weak": -19/6, "g_Y": 41/6}
        for entry in result["trajectory"]:
            for key, g0 in data["initial"].items():
                t = math.log(entry["mu"]/data["mu_start"])
                exact = 1/math.sqrt(g0**-2-2*coefficients[key]*t/(4*math.pi)**2)
                self.assertAlmostEqual(entry["values"][key], exact, delta=2.e-10)
        reverse = dict(data, mu_start=data["mu_end"], mu_end=data["mu_start"],
                       initial=result["final"]["values"])
        back = self.checked(reverse)
        for key, value in data["initial"].items():
            self.assertAlmostEqual(back["final"]["values"][key], value, delta=5.e-10)

    def test_adaptive_coupled_rotation_preserves_norm(self):
        config = linear(real_symbols=["x","y"], initial={"x":1.,"y":0.},
                        beta={"x":"-y","y":"x"}, mu_end=math.exp(2*math.pi),
                        samples=2, max_step=6, rtol=1.e-11, atol=1.e-13)
        result = self.checked(config)
        self.assertGreater(result["statistics"]["rejected"], 0)
        x, y = result["final"]["values"].values()
        self.assertAlmostEqual(x*x+y*y, 1, delta=1.e-10)
        self.assertAlmostEqual(y, 0, delta=1.e-10)

    def test_generated_gauge_system(self):
        from physics_rge import generate_gauge, attach_system
        generated = generate_gauge(example("gauge_sm"))
        report = self.checked(attach_system(example("run_sm_scales"), generated))
        self.assertEqual(report["model_id"], generated["model_id"])
        self.assertEqual(report["trajectory"], self.checked(example("run_gauge"))["trajectory"])
        with self.assertRaises(ValueError):
            attach_system({"beta":{"g_Y":"0"}}, generated)

    def test_named_scales_and_frozen_input(self):
        config = linear(real_symbols=["x", "a"], beta={"x":"sqrt(2)*a","a":0},
                        initial={"x":1, "a":2}, mu_start=100, mu_end=2, scales=[28, 6, 3])
        config.pop("samples")
        r = self.checked(config)
        self.assertEqual([p["mu"] for p in r["trajectory"]], [100, 28, 6, 3, 2])
        for p in r["trajectory"]:
            self.assertEqual(p["values"]["a"], 2.)
            self.assertAlmostEqual(p["values"]["x"], 1+math.sqrt(2)*2*math.log(p["mu"]/100), places=12)

    def test_grid_and_equal_endpoints(self):
        same = self.checked(linear(mu_start=10))
        self.assertEqual(len(same["trajectory"]), 1)
        self.assertEqual(same["statistics"]["attempts"], 0)
        fixed = self.checked(linear(beta={"x":0}, mu_start=1.e-200, mu_end=1.e200,
                                    max_step=10, samples=5))
        self.assertEqual(fixed["final"]["values"], {"x":1.})
        self.assertAlmostEqual(fixed["trajectory"][2]["mu"], 1., places=12)

    def test_magnitude_limit_is_not_a_pole_claim(self):
        for x0, sign, end in [(1., 1, 100.), (-1., -1, 0.01)]:
            report = self.checked(linear(initial={"x":x0}, beta={"x": f"{sign}*x"},
                                        max_abs={"x":2}, mu_end=end, samples=2,
                                        rtol=1.e-11, atol=1.e-13))
            self.assertEqual(report["status"], "stopped")
            self.assertEqual(report["reason"], "max_abs")
            self.assertEqual(report["event"]["parameters"], ["x"])
            self.assertAlmostEqual(report["final"]["mu"], 2.**sign, delta=5.e-10)
            self.assertLess(abs(report["final"]["values"]["x"]), 2)
            self.assertGreaterEqual(abs(report["event"]["at_or_beyond_limit"]["values"]["x"]), 2)
            self.assertEqual(len(report["trajectory"]), 1)
        initial = self.checked(linear(max_abs=1))
        self.assertEqual(initial["reason"], "max_abs")
        self.assertEqual(initial["statistics"]["attempts"], 0)

    def test_termination_and_budget(self):
        self.assertEqual(self.checked(linear(max_steps=1))["reason"], "max_steps")
        report = self.checked(linear(max_operations=50))
        self.assertFalse(report["complete"])
        self.assertEqual(report["reason"], "resource_limit")
        self.assertLessEqual(report["statistics"]["operations"], 50)
        blowup = self.checked(linear(beta={"x":"x**4"}, initial={"x":1.e200}))
        self.assertEqual(blowup["reason"], "nonfinite")
        self.assertEqual(blowup["final"]["mu"], 1.)
        large_coeff = self.checked(linear(beta={"x":"1"+"0"*350}))
        self.assertEqual(large_coeff["reason"], "nonfinite")

    def test_missing_equations_not_frozen_and_missing_initial(self):
        for override, reason in [({"beta":{}}, "missing_beta"), ({"initial":{}}, "missing_initial")]:
            report = self.checked(linear(**override))
            self.assertEqual(report["status"], "incomplete")
            self.assertEqual(report["reason"], reason)
            self.assertEqual(report["trajectory"], [])
            self.assertEqual(report[reason], ["x"])

    def test_strict_validation_and_no_free_code(self):
        for invalid in [dict(normalization="n/a"), dict(normalization=None),
                        dict(loop_order=True), dict(mu_start=0), dict(mu_end=-1),
                        dict(samples=True), dict(scales=[2]), dict(max_abs=0),
                        dict(max_abs={"z":1}), dict(initial={"x":float("inf")}),
                        dict(beta={"x":"__import__('sys')"}), dict(beta={"x":"x/t"}),
                        dict(initial={"x":True}),dict(max_step=0),dict(rtol=0),
                        dict(beta={"x":1.0}),dict(real_symbols=["x","x"])]:
            with self.subTest(invalid=invalid), self.assertRaises(ValueError):
                evolve(linear(**invalid))
        for points in [[2, 1.5], [1,1,10], [11], [10,1]]:
            config = linear(scales=points)
            config.pop("samples")
            with self.assertRaises(ValueError):
                evolve(config)


if __name__ == "__main__":
    unittest.main()
