# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Integration of the public dispatch layer and exact complex-matrix beta functions."""
import json
import unittest
import numpy as np
from physics_dispatch import invoke
from physics_core import polynomial_expression, ResourceLimit
from physics_rge import generate_matter, evolve, attach_system
from physics_dispatch.vacua import _compiled, clear_action_cache


def run(task, **inputs):
    return invoke("physics_run", dict(task=task,inputs=inputs,detail="full"))


class VacuumTools(unittest.TestCase):
    def test_planning(self):
        plan=invoke("physics_plan",dict(goal="vacuum-study",inputs={"config":{"parameters":{}}}))
        self.assertEqual(plan["missing"],["model","binding","config.gauge","config.starts",
                                          "config.bounds","config.scale"])
        self.assertNotIn("trace",plan)
        with self.assertRaises(ValueError):
            run("vacuum-study",example="st-vacuum",precision="fake")
        with self.assertRaises(ValueError):
            run("vacuum-study",example="st-vacuum",check_scale=-1)
        with self.assertRaises(ValueError):
            run("component-vacuum",example="st-vacuum")
        plan=invoke("physics_plan",dict(goal="vacuum-study",inputs=dict(example="st-vacuum",precision="standard")))
        self.assertNotIn("quantum.refined",plan["steps"])

    def test_chained_and_direct(self):
        clear_action_cache()
        self.addCleanup(clear_action_cache)
        r=run("vacuum-study",example="st-vacuum",check_scale=180,cache=True)
        self.assertEqual(r["status"],"partial",r["summary"])
        s=r["summary"]
        self.assertEqual(s["tree"]["best"]["parity"],"preserved")
        self.assertTrue(s["precision_check"]["agreed"])
        self.assertEqual(s["modes"],dict(scalar=11,weyl=49,vector=12))
        self.assertEqual(len(s["fixed_input_scale"]["real_part_only"]["tachyonic"]),3)
        self.assertIsNone(s["fixed_input_scale"]["best"])
        self.assertFalse(s["running_applied"])
        self.assertEqual([t["stage"] for t in r["trace"]],r["steps"])
        self.assertEqual({v["action_id"] for v in r["reports"].values()},{s["action_id"]})
        self.assertAlmostEqual(s["coordinate_shift"][1],1.80651,places=4)
        json.dumps(r,allow_nan=False)
        r["reports"]["model.export_rge"]["components"].clear()
        for case,task in [("st-spectrum","background-spectrum"),("st-tree","component-vacuum"),
                          ("st-loop","radiative-vacuum")]:
            rr=run(task,example=case,cache=True)
            self.assertEqual(rr["status"],"complete",rr["summary"])
            self.assertEqual(rr["summary"]["action_id"],s["action_id"])
        self.assertEqual(_compiled.cache_info().hits,3)
        self.assertEqual(_compiled.cache_info().misses,1)

    def test_standalone(self):
        q=run("quadratic-box",example="box-flat")["summary"]
        self.assertTrue(q["certificate"]["global"])
        self.assertEqual(q["flat_dimension"],1)
        t=run("thresholds",example="threshold-demo")["summary"]
        self.assertEqual([r["mu"] for r in t["matches"]],[10000,1000])
        self.assertEqual(t["final"]["mu"],100)
        self.assertEqual(t["events_count"],1)


class MatrixFlow(unittest.TestCase):
    def test_nineteen_beta_functions(self):
        cfg=invoke("physics_example",dict(name="complex-y3"))["inputs"]["config"]
        g=generate_matter(cfg)
        self.assertEqual(g["status"],"complete",g["diagnostics"])
        self.assertEqual(len(g["beta"]),19)
        self.assertEqual(g["projection"]["unmatched"],0)
        # Numerical evaluation via the same sparse reader as evolution, compared
        # against independent dense linear algebra at three complex points.
        import sympy as sp
        names=g["real_symbols"]
        symbols=[sp.Symbol(n, real=True) for n in names]
        vector=sp.lambdify(symbols,[polynomial_expression(g["beta"][name],symbols,expanded=True)
                                    for name in names],modules="numpy")
        rng=np.random.default_rng(19)
        for _ in range(3):
            state=rng.normal(0,0.25,19)
            lam=state[0]
            y=(state[1::2]+1j*state[2::2]).reshape(3,3)
            h=y.conj().T@y
            dy=3*y@h+2*np.trace(h)*y
            dl=3*lam**2+8*lam*np.trace(h)-48*np.trace(h@h)
            beta=np.asarray(vector(*state))
            np.testing.assert_allclose(beta[0],dl,atol=1e-12)
            np.testing.assert_allclose(beta[1::2]+1j*beta[2::2],dy.flatten(),atol=1e-12)
        options=dict(mu_start=100,mu_end=110,initial=dict(zip(names,state.tolist())))
        self.assertTrue(evolve(attach_system(options,g))["complete"])

    def test_long_expression_bounds(self):
        good="x"+" + 12345678*x"*340
        with self.assertRaises(ValueError):
            polynomial_expression(good,["x"])
        self.assertEqual(str(polynomial_expression(good,["x"],expanded=True)),str(1+340*12345678)+"*x")
        for suffix in [" + (x+1)"," + evil(x)"," + x"*600," + x**99999999"]:
            with self.assertRaises((ValueError,ResourceLimit)):
                polynomial_expression(good+suffix,["x"],expanded=True)
        with self.assertRaises(ResourceLimit):
            polynomial_expression(good,["x"],expanded=True,max_operations=20)
