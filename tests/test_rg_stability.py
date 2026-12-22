# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Physics-facing interpretation of differential ideal checks."""
from importlib.resources import files
import json
import unittest

from physics_core.parameter_relations import attach_relations, parameter_relations
from quantum_analysis.rg_stability import analyze_rg_stability, rg_markdown


def example(name):
    path = files("quantum_analysis").joinpath("examples", f"rg_ma_{name}.json")
    return json.loads(path.read_text(encoding="utf-8"))


def check(relations, beta, **options):
    config = dict(loop_order=1, real_symbols=["x", "y"], relations=relations, beta=beta)
    config.update(options)
    report = analyze_rg_stability(config)
    json.dumps(report, allow_nan=False)
    rg_markdown(report)
    return report


class RGStabilityTests(unittest.TestCase):
    def test_ma_quartics_share_the_same_input_flow(self):
        positive, negative = map(example, ("lambda5", "lambda4"))
        self.assertEqual(positive["beta"], negative["beta"])
        self.assertEqual(positive["witnesses"], negative["witnesses"])
        closed, violated = map(analyze_rg_stability, (positive, negative))
        self.assertEqual(closed["status"], "closed")
        self.assertTrue(closed["invariant"] and closed["ideal_closed"] and closed["complete"])
        self.assertEqual(closed["checks"][0]["remainder"], "0")
        self.assertEqual(violated["status"], "violated")
        self.assertTrue(violated["complete"])
        self.assertIs(violated["invariant"], False)
        point = violated["counterexample"]["point"]
        self.assertEqual(point, closed["witness"])
        self.assertEqual(point["lambda4"], "0")
        self.assertEqual(violated["counterexample"]["values"], ["3"])
        self.assertEqual(violated["checks"][0]["remainder"], "4*Tnue + 3*g1**2*g2**2 + 8*lambda5**2")
        self.assertIn("counterexample", rg_markdown(violated))
        self.assertFalse(violated["scope"]["higher_orders_checked"])

    def test_ma_without_manual_point_and_spectator_betas(self):
        cfg = example("lambda4")
        cfg.pop("witnesses")
        cfg["beta"].pop("lambda5")
        report = analyze_rg_stability(cfg)
        self.assertEqual(report["status"], "violated")
        self.assertEqual(report["counterexample"]["source"], "automatic")
        self.assertEqual(report["missing_beta"], [])

    def test_all_generators_are_reduced_against_the_full_ideal(self):
        flow = {"x": "x+y", "y": "x-y"}
        closed = check(["x", "y"], flow)
        self.assertEqual(closed["status"], "closed")
        self.assertEqual([c["member"] for c in closed["checks"]], [True, True])
        self.assertEqual(check(["x"], flow)["status"], "violated")
        self.assertEqual(check(["y"], flow)["status"], "violated")

    def test_nonlinear_relation_and_equal_mass_condition(self):
        self.assertTrue(check(["x**2-y"], {"x": "x", "y": "2*y"})["invariant"])
        self.assertTrue(check(["x-y"], {"x": "3*x", "y": "3*y"})["invariant"])
        split = check(["x-y"], {"x": "3*x+1", "y": "3*y"})
        self.assertEqual(split["counterexample"]["values"], ["1"])

    def test_real_coordinates_for_complex_coupling(self):
        flow = {"x": "a*x-b*y", "y": "a*y+b*x"}
        full = ["x", "y", "a", "b"]
        self.assertEqual(check(["x", "y"], flow, real_symbols=full)["status"], "closed")
        self.assertEqual(check(["y"], flow, real_symbols=full)["status"], "violated")

    def test_counterexample_checked_on_all_equations(self):
        r = check(["x-2*y", "y**2-2"], {"x": "1/2", "y": "0"},
                  witnesses=[{"x": 0, "y": 0}, {"x": "2*sqrt(2)", "y": "sqrt(2)"}])
        self.assertEqual(r["counterexample"]["point"]["y"], "sqrt(2)")
        self.assertEqual(r["counterexample"]["values"], ["1/2", "0"])
        self.assertTrue(r["diagnostics"])

    def test_nonradical_ideal_does_not_prove_violation(self):
        # For beta=(y,0) the origin is invariant, although D(x**2)=2*x*y
        # is outside the ordinary ideal. Conversely beta=(1,0) moves away
        # at once, but the stated first derivative test cannot certify it.
        for dx in ("y", "1"):
            with self.subTest(dx=dx):
                r = check(["x**2", "y**2"], {"x": dx, "y": 0})
                self.assertIs(r["ideal_closed"], False)
                self.assertEqual(r["real_status"], "witnessed")
                self.assertEqual(r["status"], "undetermined")
                self.assertIsNone(r["invariant"])
                self.assertIsNone(r["counterexample"])
                self.assertFalse(r["complete"])

    def test_no_vacuous_physical_success(self):
        for relations in (["x", "x-1"], ["x**2+y**2+1"]):
            with self.subTest(relations=relations):
                r = check(relations, {"x": 0, "y": 0})
                self.assertEqual(r["status"], "empty")
                self.assertIsNone(r["invariant"])
                self.assertTrue(r["ideal_closed"])
        unknown = check(["x**3-7"], {"x": 0}, max_points=1)
        self.assertTrue(unknown["ideal_closed"])
        self.assertEqual(unknown["reason"], "real_existence_unknown")
        self.assertIsNone(unknown["invariant"])

    def test_absent_components_and_truncation_never_pass(self):
        r = check(["x-y"], {"x": "y"})
        self.assertEqual(r["missing_beta"], ["y"])
        self.assertEqual(r["reason"], "missing_beta")
        self.assertEqual(r["status"], "incomplete")
        self.assertIsNone(r["ideal_closed"])
        limited = check(["x"], {"x": "x"}, max_operations=1)
        self.assertEqual(limited["status"], "incomplete")
        self.assertIsNone(limited["invariant"])
        points = check(["x"], {"x": 1}, max_points=1, witnesses=[dict(x=0, y=n) for n in (1, 2)])
        self.assertEqual(points["reason"], "calculation_incomplete")

    def test_relation_identity_is_distinct_from_full_configuration(self):
        relation = parameter_relations(dict(model_id="model", family_id="family",
                                            real_symbols=["x", "y"], relations=["y-x"]))
        cfg = attach_relations({"beta": {"x": "x", "y": "y"}, "loop_order": 1}, relation)
        r = analyze_rg_stability(cfg)
        self.assertEqual(r["relations_id"], relation["relations_id"])
        self.assertEqual(r["family_id"], "family")
        cfg["beta"]["y"] = 1
        updated = analyze_rg_stability(cfg)
        self.assertNotEqual(r["configuration_sha256"], updated["configuration_sha256"])
        self.assertEqual(r["configuration"]["beta"]["y"], "y")
        self.assertEqual(updated["status"], "violated")
        for key, new in [("model_id", "other"), ("family_id", "other"),
                         ("real_symbols", ["y", "x"]), ("relations", ["x"])]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                analyze_rg_stability({**cfg, key: new})

    def test_reject_malformed_or_ambiguous_input(self):
        for options in ({"loop_order": True}, {"loop_order": 0}, {"loop_order": "1"},
                        {"real_symbols": ["x", "x"]}, {"beta": {"y": "x/0"}},
                        {"beta": {"z": 1}}, {"beta": {"x": 0.5}}, {"beta": {"x": "x/y"}},
                        {"witnesses": [{"x": 0}]}, {"witnesses": [{"x": 0, "y": "x"}]},
                        {"relations": []}, {"relations": ["x=0"]}, {"scheme": " "},
                        {"max_points": False}, {"beta_functions": {"x": 1}}):
            with self.subTest(options=options), self.assertRaises(ValueError):
                analyze_rg_stability({"real_symbols": ["x", "y"], "relations": ["x"],
                                      "loop_order": 1, "beta": {"x": 0}, **options})


if __name__ == "__main__":
    unittest.main()
