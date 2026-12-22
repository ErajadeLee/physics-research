# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Sampled event localization, trajectory boundaries and diagnostics."""
from copy import deepcopy
from importlib.resources import files
import json
import math
import unittest

from physics_rge.events import events_markdown, locate_events
from physics_rge.evolution import evolve


def example(stem, package="physics_rge"):
    return json.loads(files(package).joinpath("examples",stem+".json").read_text("utf-8"))


def linear(**overrides):
    return {**example("events_linear"),**overrides}


class EventTests(unittest.TestCase):
    def audit(self, config):
        saved = deepcopy(config)
        out = locate_events(config)
        self.assertEqual(config,saved)
        json.dumps(out,allow_nan=False)
        self.assertIn(out["status"],events_markdown(out))
        self.assertFalse(out["scope"]["exhaustive"])
        self.assertLessEqual(out["statistics"]["operations"],out["options"]["max_event_operations"])
        for e in out["events"]:
            a,b = e["bracket"]
            self.assertTrue(min(a,b)<=e["mu"]<=max(a,b))
            if e["status"]=="located":
                self.assertLessEqual(e["log_width"],out["options"]["event_log_tol"])
                self.assertLessEqual(math.prod(e["monitor_values"]),0)
        return out

    def test_exact_linear_crossing_and_original_trajectory(self):
        c = linear(model_id="model",family_id="family",event_log_tol=1e-11)
        r = self.audit(c)
        self.assertTrue(r["complete"])
        self.assertEqual((r["model_id"],r["family_id"]),("model","family"))
        self.assertEqual(r["evolution"],evolve({k:v for k,v in c.items()
                                                      if k not in ("monitors","event_log_tol")}))
        e, = r["events"]
        self.assertEqual((e["name"],e["kind"],e["direction"]),("root","crossing",-1))
        self.assertAlmostEqual(e["mu"],math.e,delta=3.e-11)
        self.assertEqual(e["values"]["x"],e["residual"])

    def test_reverse_and_multiple_roots(self):
        r = self.audit(linear(mu_start=10,mu_end=1,initial={"x":-1},
                              monitors={"poly":"4*x**2-1","linear":"x"}))
        self.assertEqual([e["direction"] for e in r["events"]],[-1,1,1])
        for e,t in zip(r["events"],(0.5,1,1.5)):
            self.assertAlmostEqual(e["mu"],10*math.exp(-t),delta=1.e-7)
            self.assertGreaterEqual(*e["bracket"])

    def test_exact_zeros_and_zero_runs(self):
        r = self.audit(linear(monitors={"start":"x-1","curve":"x**2+1","all":"x-x"}))
        self.assertEqual({e["name"]:e["kind"] for e in r["events"]},
                         {"all":"zero_run","start":"sample_zero"})
        self.assertEqual(r["events"][0]["bracket"],[1,10])
        self.assertEqual(self.audit(linear(initial={"x":0},mu_end=1))["events"][0]["bracket"],[1,1])
        # Exact interior zeros do not turn one event into two brackets.
        c = linear(initial={"x":1},mu_end=math.exp(2),samples=3,max_step=0.25)
        r = self.audit(c)
        self.assertEqual(len(r["events"]),1)
        self.assertEqual(r["events"][0]["direction"],-1)

    def test_tangency_and_even_roots_inside_grid_are_not_certified(self):
        r = self.audit(linear(samples=2,monitors={"touch":"x**2","pair":"4*x**2-1"}))
        self.assertEqual(r["events"],[])
        self.assertFalse(r["scope"]["exhaustive"])

    def test_stop_before_endpoint_and_initial_limit(self):
        c = linear(samples=2,max_abs=1.1,monitors={"in":"x","out":"x+6/5"})
        r = self.audit(c)
        self.assertEqual((r["status"],r["reason"]),("stopped","max_abs"))
        self.assertEqual([e["name"] for e in r["events"]],["in"])
        self.assertAlmostEqual(r["searched_through"],math.exp(2.1),delta=2.e-8)
        self.assertEqual(len(r["evolution"]["trajectory"]),1)
        hit = self.audit(linear(max_abs=1))
        self.assertEqual(hit["searched_through"],1.)
        self.assertFalse(hit["events"])

    def test_empty_and_nonfinite(self):
        missing = self.audit(linear(beta={}))
        self.assertEqual(missing["reason"],"missing_beta")
        self.assertIsNone(missing["searched_through"])
        for x in (1e180,1e-180):
            r = self.audit(linear(beta={"x":0},initial={"x":x},monitors={"square":"x**2"}))
            self.assertEqual(r["reason"],"event_numerics")
            self.assertTrue(r["evolution"]["complete"])

    def test_budget_limits(self):
        c = linear(max_events=1,monitors={"a":"x","b":"x-1/2"})
        r = self.audit(c)
        self.assertEqual((r["reason"],len(r["events"])),("event_budget",1))
        self.assertEqual(r["statistics"]["detected"],2)
        for budget in [dict(max_refinements=1),dict(max_event_operations=24),
                       dict(max_event_operations=3)]:
            r = self.audit(linear(**budget))
            self.assertEqual(r["status"],"incomplete")
            self.assertEqual(r["reason"],"event_budget")
            if r["events"]:
                self.assertEqual(r["events"][-1]["status"],"unresolved")

    def test_reject_invalid_monitors(self):
        for override in [dict(monitors=x) for x in (None,{},[],{"<bad>":"x"},{"x":"y"},
                         {"ok":0.2},{"fun":"sin(x)"},{"ok":True},{"call":"__import__('sys')"})] + [
                         dict(event_log_tol=True),dict(max_refinements=0),dict(event_log_tol=1.e-30),
                         dict(max_event_operations=-1),dict(max_events=0),dict(monitor="x")]:
            with self.subTest(override=override),self.assertRaises(ValueError):
                locate_events(linear(**override))

    def test_generated_gauge(self):
        from physics_rge import attach_system, generate_gauge
        system = generate_gauge(example("gauge_sm"))
        options = dict(example("run_sm_scales"), monitors={"color":"g_color-1"})
        r = self.audit(attach_system(options,system))
        e, = r["events"]
        t = (1-options["initial"]["g_color"]**-2)*(4*math.pi)**2/14
        self.assertEqual(e["direction"],-1)
        self.assertAlmostEqual(math.log(e["mu"]/options["mu_start"]),t,delta=1e-7)

    def test_ma_mass_zero_and_curvature_zero_differ(self):
        from model_analysis import AnalysisSession
        from physics_rge import generate_matter, attach_system
        s = AnalysisSession(example("ma_symmetry_fields","model_analysis"))
        action = s.export_rge(example("rg_ma_one","model_analysis"))
        system = generate_matter(action=action)
        r = self.audit(attach_system(example("events_ma_one"),system))
        e,f = r["events"]
        self.assertTrue(r["complete"])
        self.assertEqual([e["name"],f["name"]],["m_eta_squared","curvature_times_lambda1"])
        self.assertTrue(8700<e["mu"]<8800)
        self.assertTrue(15800<f["mu"]<16000)
        self.assertLess(f["values"]["m2sq"],0)
        for event in (e,f):
            p = event["values"]
            self.assertTrue(p["m1sq"]<0 and p["lambda1"]>0 and p["lambda5"]>0)
            self.assertLess(p["lambda4"]-p["lambda5"],0)
            self.assertEqual(event["direction"],-1)
