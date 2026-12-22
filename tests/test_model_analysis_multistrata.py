# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Model-specific rank conditions over the exact Physics Core algebra."""
from copy import deepcopy
import json
from pathlib import Path
import unittest

from physics_core import Basis, Model, ParameterPoint, read_model_document
from physics_core.algebra import polynomial_expression
from physics_core.symbolic import exact_scalar, flavour_symbols
from model_analysis import AnalysisSession
from model_analysis.multistrata import analyze_multistrata


def example(name):
    return read_model_document(Path(__file__).resolve().parents[1] / "model_analysis" / "examples" / (name + ".json"))


def matching_layers(report, point):
    variables = flavour_symbols(report["real_symbols"])
    sub = {s: exact_scalar(point[k]) for k, s in variables.items()}

    def vanishes(expr):
        return polynomial_expression(expr, list(variables.values())).xreplace(sub).expand() == 0

    return [s for s in report["strata"] if all(map(vanishes, s["equations"]))
            and not all(map(vanishes, s["nonzero_any"]))]


class MultiStrataTests(unittest.TestCase):
    def setUp(self):
        self.pair = example("flavour_pair")
        self.config = example("multistrata_pair")
        self.triplet = example("strata_triplet_model")

    def assertCertified(self, report):
        self.assertEqual(report["status"], "complete", report["diagnostics"])
        self.assertEqual(Basis.from_report(report).basis_id, report["basis_id"])
        self.assertEqual(report, json.loads(json.dumps(report)))
        for point in report["points"]:
            layer, = matching_layers(report, point["values"])
            self.assertEqual(layer["rank"], point["rank"])
            self.assertEqual(layer["dimension"], point["dimension"])
            self.assertEqual(layer["real_status"], "witnessed")
            self.assertTrue(point["kernel_verified"])
            self.assertTrue(point["action"]["closure_verified"])
            self.assertEqual(point["point_id"], ParameterPoint(
                Model.from_report(report), point["configuration"]).point_id)

    def test_pair_commutator_rank_gap_and_replay(self):
        session = AnalysisSession(self.pair)
        report = analyze_multistrata(session, self.config)
        self.assertCertified(report)
        self.assertEqual(report["gauge_dimension"], 1)
        self.assertEqual(report["generic"], {"dimension": 1, "rank": 2})
        self.assertEqual([s["rank"] for s in report["strata"]], [0, 2])
        self.assertEqual([p["dimension"] for p in report["points"]], [3, 1, 1])
        self.assertEqual(report["points"][0]["action"]["lie_algebra"], "su(2)")
        for p in report["points"]:
            self.assertEqual(session.flavour(p["configuration"])["action"]["dimension"], p["dimension"])
        self.assertEqual(session.cache_info()["lagrangian"]["misses"], 1)

    def test_triplet_intersecting_enhancement_lines(self):
        report = analyze_multistrata(self.triplet, example("multistrata_triplet"))
        self.assertCertified(report)
        self.assertEqual(report["generic"]["dimension"], 2)
        self.assertEqual([p["dimension"] for p in report["points"]], [8, 4, 4, 4, 2])
        self.assertEqual(report["points"][0]["action"]["lie_algebra"], "su(3)")
        for x, y in [(0, 0), (-3, -3), (0, -2), (5, 0), (3, 7)]:
            layer, = matching_layers(report, {"x": x, "y": y})
            expected = 8 if x == y == 0 else 4 if x*y*(x-y) == 0 else 2
            self.assertEqual(layer["dimension"], expected)

    def test_curve_and_inconsistent_domain(self):
        session = AnalysisSession(self.triplet)
        curve = analyze_multistrata(session, example("multistrata_curve"))
        self.assertCertified(curve)
        self.assertEqual(curve["domain_status"], "witnessed")
        self.assertIsNone(curve["generic"])
        self.assertEqual([p["dimension"] for p in curve["points"]], [4, 2])
        self.assertEqual(matching_layers(curve, {"x": 0, "y": 0}), [])
        point, = matching_layers(curve, {"x": -1, "y": -1})
        self.assertEqual(point["dimension"], 4)
        empty = analyze_multistrata(session, example("multistrata_inconsistent"))
        self.assertCertified(empty)
        self.assertEqual(empty["domain_status"], "empty")
        self.assertIsNone(empty["rank_upper_bound"])
        self.assertIsNone(empty["generic"])
        self.assertEqual(empty["strata"], [])
        self.assertEqual(curve["family_id"], empty["family_id"])
        self.assertNotEqual(curve["domain_id"], empty["domain_id"])

    def test_no_real_witness_does_not_certify_reachability(self):
        config = dict(self.config, points=[], relations=["x**2+y**2+1"])
        report = analyze_multistrata(self.pair, config)
        self.assertCertified(report)
        self.assertIn(report["domain_status"], ("empty", "unknown"))
        self.assertIsNone(report["generic"])
        self.assertIsNone(report["max_witnessed_rank"])
        for s in report["strata"]:
            self.assertEqual(s["real_status"], "unknown")
            self.assertIsNone(s["witness"])

    def test_complex_st_coupling_requires_both_parts_to_vanish(self):
        session = AnalysisSession(example("st_symmetry_fields"))
        config = example("multistrata_st")
        report = analyze_multistrata(session, config)
        self.assertCertified(report)
        self.assertEqual(len(report["independent_symbols"]), 84)
        self.assertEqual(report["generic"], {"rank": 47, "dimension": 1})
        self.assertEqual([s["rank"] for s in report["strata"]], [46, 47])
        self.assertEqual(set(report["strata"][0]["equations"]), {"x", "y"})
        self.assertEqual([p["dimension"] for p in report["points"]], [2, 1, 1])
        root = report["points"][0]
        self.assertEqual(root["action"]["lie_algebra"], "u(1) + u(1)")
        self.assertEqual(root["configuration"]["parameters"], {"c_V_10": "0"})
        self.assertEqual(session.flavour(root["configuration"])["point_id"], root["point_id"])
        self.assertEqual(session.cache_info()["lagrangian"]["misses"], 1)
        self.assertEqual(analyze_multistrata(session, dict(config, independent_mode="reject"))["status"], "partial")

    def test_algebraic_point_and_missing_generic_of_constrained_family(self):
        config = dict(self.config, relations=["x**2-2"], points=[{"x": "sqrt(2)", "y": 1}])
        report = analyze_multistrata(Basis(self.pair), config)
        self.assertCertified(report)
        self.assertEqual(report["points"][0]["dimension"], 1)
        self.assertIsNone(report["generic"])

    def test_constant_and_zero_width(self):
        cfg = dict(real_symbols=["x", "y"], unspecified="zero", points=[{"x": 0, "y": 0}])
        for m, expected in (({"groups": [], "fields": [{"id": "A", "spin": "scalar", "reality": "real"}]}, 0),
                            (self.pair, 3)):
            report = analyze_multistrata(m, cfg)
            self.assertCertified(report)
            self.assertEqual(report["generic"]["dimension"], expected)
            self.assertEqual(report["points"][0]["dimension"], expected)

    def test_budgets_do_not_claim_fully_solved_loci(self):
        session = AnalysisSession(self.pair)
        for options in ({"max_entries": 1}, {"max_operations": 1}, {"max_points": 1},
                        {"max_minors": 1}, {"max_terms": 1}, {"max_flavour_generators": 1}):
            with self.subTest(options=options):
                report = analyze_multistrata(session, self.config, **options)
                self.assertEqual(report["status"], "partial")
                self.assertTrue(report["diagnostics"])
                self.assertIsNone(report["generic"])
                self.assertFalse(report["strata"])
        with self.assertRaises(ValueError):
            analyze_multistrata(session, self.config, max_points=True)

    def test_invalid_relations_and_points(self):
        session = AnalysisSession(self.pair)
        for change in ({"relations": ["x*z"]}, {"relations": ["x + 1"]},
                       {"relations": "x+y"}, {"relations": ["x.__class__"]},
                       {"points": [{"x": 1}]}, {"points": [{"x": "I", "y": 1}]},
                       {"points": [{"x": 0.5, "y": 1}]}, {"real_symbols": ["x"]},
                       {"independent_mode": "arbitrary"}, {"vevs": []}):
            with self.subTest(change=change), self.assertRaises(ValueError):
                analyze_multistrata(session, dict(self.config, **change))

    def test_family_interchange_and_caller_isolation(self):
        original = deepcopy(self.config)
        no_points = dict(self.config)
        del no_points["points"]
        family = ParameterPoint(self.pair, no_points)
        first = analyze_multistrata(self.pair, family)
        self.assertCertified(first)
        second = analyze_multistrata(self.pair, self.config)
        self.assertEqual(first["family_id"], family.point_id)
        self.assertEqual(first["domain_id"], second["domain_id"])
        with self.assertRaises(ValueError):
            analyze_multistrata(self.triplet, family)
        second["configuration"]["points"].clear()
        self.assertEqual(self.config, original)


if __name__ == "__main__":
    unittest.main()
