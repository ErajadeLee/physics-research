# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Audit the boundaries between upstream, quantum and independently generated data."""
from copy import deepcopy
from importlib.resources import files
import json
import unittest
from unittest.mock import patch

from quantum_analysis.evidence import analyze_evidence, evidence_markdown


def read(stem, package="quantum_analysis"):
    return json.loads(files(package).joinpath("examples", stem+".json").read_text(encoding="utf-8"))


class EvidenceTests(unittest.TestCase):
    def setUp(self):
        self.sm = read("sm_fields")

    def audit(self, model, cfg, **kw):
        saved = deepcopy((model, cfg, kw))
        result = analyze_evidence(model, cfg, **kw)
        self.assertEqual(saved, (model, cfg, kw))
        self.assertIn("Radiative protection to all orders | Not established", evidence_markdown(result))
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["radiative_stability"]["all_orders"], "not_established")
        return result

    def test_current_independent_of_continuous_gauge_checks(self):
        config = read("evidence_sm")
        self.assertEqual(config["currents"], read("sm_currents"))
        with patch("quantum_analysis.rg_stability.engine", side_effect=AssertionError("unexpected engine")):
            result = self.audit(self.sm, config)
        self.assertEqual(result["status"], "complete")
        self.assertEqual(result["anomaly_status"], "passed")
        self.assertEqual(result["current_status"], "failed")
        self.assertEqual(result["rg_status"], "not_requested")
        self.assertEqual(result["currents"]["selected"]["kind"], "gauge_only")
        self.assertIsNone(result["radiative_stability"]["fixed_order_invariant"])

    def test_single_current_and_empty_directions(self):
        result = self.audit(self.sm, {"currents":{"charges":{"L":1}}})
        self.assertEqual(result["current_status"], "failed")
        cfg = {"currents":{"currents":[{"id":"B","charges":{"Q":1}}],"target":["L"]}}
        self.assertEqual(self.audit(self.sm, cfg)["current_status"], "no_direction")

    def test_discrete_and_failed_anomaly(self):
        r = self.audit(read("spin_z3"), {"discrete":["Z3"]})
        self.assertEqual(r["discrete_status"], {"Z3":"passed"})
        self.assertEqual(self.audit(read("witten_doublet"), {})["anomaly_status"], "failed")
        with self.assertRaises(ValueError):
            self.audit(read("spin_z3"), {"discrete":["Z3","Z3"]})

    def test_unavailable_provider(self):
        with patch("quantum_analysis.rg_stability.engine", side_effect=ImportError("missing RGE")):
            result = self.audit(self.sm, {"rg":{"real_symbols":["x"], "loop_order":1,
                                                "relations":["x"], "beta":{"x":"x"}}})
        self.assertEqual(result["anomaly_status"], "passed")
        self.assertEqual(result["status"], "partial")
        self.assertEqual(result["rg_status"], "unavailable")

    def test_generated_system_is_bound_to_model(self):
        from physics_rge import generate_gauge
        generated = generate_gauge(self.sm)
        config = read("evidence_gauge")
        r = self.audit(self.sm, config, system=generated)
        self.assertEqual(r["rg_status"], "closed")
        self.assertEqual(r["rg"]["scope"]["beta_source"], "generated")
        self.assertEqual(r["rg"]["system_id"], generated["system_id"])
        self.assertTrue(r["radiative_stability"]["fixed_order_invariant"])
        with self.assertRaises(ValueError):
            self.audit(read("witten_doublet"), config, system=generated)
        bad = deepcopy(generated)
        bad["flow"]["beta"]["g_Y"] = "1"
        with self.assertRaises(ValueError):
            self.audit(self.sm, config, system=bad)
        bad = deepcopy(generated)
        bad["status"] = "partial"
        with self.assertRaises(ValueError):
            self.audit(self.sm, config, system=bad)

    def test_supplied_flow_negative_and_undetermined(self):
        supplied = {"real_symbols":["x"],"relations":["x"],"loop_order":1,"beta":{"x":1}}
        result = self.audit(self.sm, {"rg":supplied})
        self.assertEqual(result["status"], "complete")
        self.assertEqual(result["rg_status"], "violated")
        self.assertFalse(result["radiative_stability"]["fixed_order_invariant"])
        for cfg, reason in [(dict(supplied, beta={}),"incomplete"), (dict(supplied, relations=["x**2"]),"undetermined")]:
            result = self.audit(self.sm, {"rg":cfg})
            self.assertEqual(result["status"], "partial")
            self.assertEqual(result["rg_status"], reason)
            self.assertIsNone(result["radiative_stability"]["fixed_order_invariant"])
        with self.assertRaises(ValueError):
            self.audit(self.sm, {"rg":dict(supplied, model_id="other")})

    def test_ma_classical_relation_record(self):
        from model_analysis import analyze_protection
        model = read("ma_symmetry_fields", "model_analysis")
        cfg = read("evidence_ma")
        classical = analyze_protection(model, read("protection_ma", "model_analysis"))
        result = self.audit(model, cfg, classical=classical)
        self.assertEqual(result["classical_status"], "protected")
        self.assertEqual(result["rg_status"], "closed")
        self.assertEqual(result["rg"]["relations_id"], result["classical"]["relations_id"])
        self.assertFalse(result["classical"]["physics_recomputed"])
        with self.assertRaises(ValueError):
            self.audit(self.sm, cfg, classical=classical)
        conflict = deepcopy(cfg)
        conflict["rg"]["relations"] = ["lambda4"]
        with self.assertRaises(ValueError):
            self.audit(model, conflict, classical=classical)
        for key, value in [("status","partial"),("family_id","other"),("configuration_sha256","bad"),
                           ("basis_id","other"),("checks",[]),("relations_id",None)]:
            with self.subTest(key=key), self.assertRaises(ValueError):
                self.audit(model, cfg, classical={**classical,key:value})


if __name__ == "__main__":
    unittest.main()
