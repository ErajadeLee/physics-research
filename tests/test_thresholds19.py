# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Piecewise evolution, explicit matching and complex matrix regression."""
from copy import deepcopy
from importlib.resources import files
import json
import math
import unittest

from physics_rge.system import NORMALIZATION, system_id
from physics_rge.thresholds import evolve_thresholds


def pair():
    return {"mu_start": 1, "initial": {"x": 1},
            "regimes": [{"name": "A", "mu_end": 10, "real_symbols": ["x"],
                         "normalization": "d/d ln mu", "loop_order": 1, "beta": {"x": 1}},
                        {"name": "B", "mu_end": 100, "real_symbols": ["y"],
                         "normalization": NORMALIZATION, "loop_order": 1,
                         "beta": {"y": "y"}, "match": {"y": "2*x"}}]}


def benchmark():
    return json.loads(files("physics_rge").joinpath("examples", "thresholds_demo.json").read_text("utf-8"))


def complex_entry(values, name):
    return complex(values[name+"r"], values[name+"i"])


def analytic_yukawa(initial, dt):
    """Y' = Y Y† Y. Apply (1 - 2 t Y0 Y0†)^(-1/2) on the left."""
    u, v = [[complex_entry(initial, f"y{i}{j}") for j in (1, 2)] for i in (1, 2)]
    a = 1 - 2*dt*sum(abs(z)**2 for z in u)
    b = -2*dt*sum(x*y.conjugate() for x, y in zip(u, v))
    d = 1 - 2*dt*sum(abs(z)**2 for z in v)
    det_root = math.sqrt(a*d - abs(b)**2)
    scale = 1/(det_root * math.sqrt(a+d+2*det_root))
    return [[scale*((d+det_root)*x - b*y) for x, y in zip(u, v)],
            [scale*((a+det_root)*y - b.conjugate()*x) for x, y in zip(u, v)]]


class ThresholdTests(unittest.TestCase):
    def run_tower(self, cfg):
        before = deepcopy(cfg)
        result = evolve_thresholds(cfg)
        self.assertEqual(cfg, before)
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["task"], "thresholds")
        self.assertFalse(result["scope"]["automatic_decoupling"])
        self.assertFalse(result["scope"]["automatic_matching"])
        return result

    def test_mixed_normalizations(self):
        r = self.run_tower(pair())
        self.assertTrue(r["complete"])
        self.assertEqual(r["direction"], "up")
        m, = r["matches"]
        self.assertEqual(m["mu"], 10)
        x = 1+math.log(10)
        self.assertAlmostEqual(m["before"]["x"], x)
        self.assertAlmostEqual(m["after"]["y"], 2*x)
        self.assertAlmostEqual(r["final"]["values"]["y"], 2*x*10**(1/(4*math.pi)**2), places=10)

    def test_complex_matrix_and_two_matches(self):
        config = benchmark()
        result = self.run_tower(config)
        self.assertEqual((result["status"], result["direction"]), ("complete", "down"))
        self.assertEqual(result["final"]["mu"], 100)
        self.assertEqual(len(result["stages"]), 3)
        m1, m2 = result["matches"]
        self.assertEqual([m1["mu"], m2["mu"]], [10000, 1000])
        ev, = result["events"]
        self.assertEqual((ev["status"], ev["regime"]), ("located", "UV-toy"))
        self.assertAlmostEqual(ev["mu"], 12960.433, delta=.001)
        dt = -math.log(10)/(4*math.pi)**2
        matrix = analytic_yukawa(config["initial"], dt)
        h, l = [], []
        for i, (a, b) in enumerate(matrix, 1):
            self.assertAlmostEqual(complex_entry(m1["before"], f"y{i}1"), a, places=12)
            self.assertAlmostEqual(complex_entry(m1["before"], f"y{i}2"), b, places=12)
            h.append((a+1j*b)/math.sqrt(2))
            l.append((a-1j*b)/math.sqrt(2))
            self.assertAlmostEqual(complex_entry(m1["after"], f"l{i}"), l[-1], places=12)
        factor = 1/math.sqrt(1-2*dt*sum(abs(z)**2 for z in l))
        for i, j in ((0, 0), (0, 1), (1, 1)):
            symbol = f"K{i+1}{j+1}"
            first = h[i]*h[j]/10000
            second = first + l[i]*l[j]*factor**2/1000
            self.assertAlmostEqual(complex_entry(m1["after"], symbol), first, places=15)
            self.assertAlmostEqual(complex_entry(m2["after"], symbol), second, places=15)
            self.assertAlmostEqual(complex_entry(result["final"]["values"], symbol), second, places=15)

    def test_simultaneous_rotation(self):
        c = pair()
        c["initial"] = {"x": 1, "y": 2}
        a, b = c["regimes"]
        for piece in (a, b):
            piece.update(real_symbols=["x", "y"], beta={"x": 0, "y": 0})
        b["match"] = {"x": "y", "y": "-x"}
        self.assertEqual(self.run_tower(c)["final"]["values"], {"x": 2, "y": -1})

    def test_no_fake_root_across_jump(self):
        c = pair()
        a, b = c["regimes"]
        a.update(monitors={"sign": "x"})
        b.update(monitors={"sign": "y"}, match={"y": "-x"})
        r = self.run_tower(c)
        self.assertTrue(r["complete"])
        self.assertFalse(r["events"])
        self.assertLess(r["final"]["values"]["y"], 0.)

    def test_stopping_propagates(self):
        c = pair()
        c["regimes"][0]["max_abs"] = 2
        r = self.run_tower(c)
        self.assertEqual((r["status"], r["reason"]), ("stopped", "max_abs"))
        self.assertEqual(len(r["stages"]), 1)
        self.assertLess(r["final"]["mu"], 10)
        self.assertFalse(r["matches"])
        c = pair()
        c["regimes"][1]["max_abs"] = 2
        r = self.run_tower(c)
        self.assertEqual(r["status"], "stopped")
        self.assertEqual(r["final"]["regime"], "B")
        self.assertEqual(r["final"]["mu"], 10)

    def test_event_budget_halts_before_matching(self):
        c = pair()
        c["regimes"][0].update(monitors={"root": "x-2"}, max_event_operations=1)
        r = self.run_tower(c)
        self.assertEqual(r["reason"], "event_budget")
        self.assertEqual(r["matches"], [])

    def test_singular_or_unrepresentable_match(self):
        for expression in ({"numerator": "x", "denominator": "x-x"},
                           {"numerator": "x", "denominator": "1/100", "min_abs_denominator": .01},
                           "x**2"):
            c = pair()
            c["regimes"][1]["match"]["y"] = expression
            if isinstance(expression, str):
                c["initial"]["x"] = 1e200
            r = self.run_tower(c)
            self.assertEqual((r["status"], r["reason"]), ("incomplete", "matching_numerics"))
            self.assertEqual(r["final"]["regime"], "A")
            self.assertEqual(r["final"]["mu"], 10)
            self.assertFalse(r["matches"])

    def test_generated_system_integrity(self):
        c = pair()
        opts = c["regimes"][1]
        flow = {k: opts.pop(k) for k in ("real_symbols", "beta", "normalization", "loop_order")}
        flow.update(model_id="model", family_id="family")
        opts["system"] = dict(task="matter", status="complete", flow=flow, system_id=system_id(flow))
        r = self.run_tower(c)
        self.assertEqual(r["stages"][1]["system_id"], system_id(flow))
        flow["beta"]["y"] = 1
        with self.assertRaises(ValueError):
            self.run_tower(c)

    def test_invalid_layout(self):
        for change in ({"mu_end": 5}, {"mu_end": 10}, {"mu_end": 0}, {"mu_end": True},
                       {"mu_start": 10}, {"initial": {"y": 3}}, {"name": "A"},
                       {"match": {}}, {"match": {"x": 3}}, {"beta": {}},
                       {"match": {"y": "y"}}, {"match": {"y": "__import__('os')"}},
                       {"match": {"y": 1.2}}, {"match": {"y": "x/(x+1)"}}):
            with self.subTest(change=change), self.assertRaises(ValueError):
                c = pair()
                c["regimes"][1].update(change)
                self.run_tower(c)
        with self.assertRaises(ValueError):
            c = pair()
            c["regimes"][0]["match"] = {"x": 1}
            self.run_tower(c)


if __name__ == "__main__":
    unittest.main()
