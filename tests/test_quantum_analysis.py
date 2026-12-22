# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Standalone Quantum Analysis, using only the Physics Core contract."""
from contextlib import redirect_stderr, redirect_stdout
from fractions import Fraction
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from physics_core import Model, native, read_model_document, source_digest
from quantum_analysis import (analyze_anomalies, analyze_currents,
                              mixed_rephasing_anomalies, prefer_current)
from quantum_analysis.__main__ import main

EXAMPLES = Path(__file__).resolve().parents[1] / "quantum_analysis" / "examples"


def example(name):
    return read_model_document(EXAMPLES / f"{name}.json")


def values(report):
    return {(r["kind"], *r["factors"]): r["value"] for r in report["checks"]}


class QuantumTests(unittest.TestCase):
    def setUp(self):
        mode = patch.object(native, "_mode", "python")
        mode.start()
        self.addCleanup(mode.stop)
        self.sm = example("sm_fields")
        self.config = example("sm_currents")

    def test_model_and_dictionary_apis_reuse_validated_snapshot(self):
        m = Model.from_document(self.sm)
        expected = [analyze_anomalies(self.sm), analyze_currents(self.sm, self.config),
                    mixed_rephasing_anomalies(self.sm, {"L": 1})]
        with patch("physics_core.model.normalize_model", side_effect=AssertionError):
            actual = [analyze_anomalies(m), analyze_currents(m, self.config),
                      mixed_rephasing_anomalies(m, {"L": 1})]
        self.assertEqual(expected, actual)
        for result in actual:
            self.assertEqual(result["source_model_sha256"], source_digest(self.sm))
            self.assertEqual(result["model_id"], m.model_id)
            json.dumps(result, allow_nan=False)
        self.assertEqual(analyze_anomalies(m.to_document())["model_id"], m.model_id)

    def test_gauge_channels_and_per_field_contributions(self):
        r = analyze_anomalies(self.sm)
        self.assertEqual((r["status"], len(r["checks"])), ("passed", 7))
        self.assertEqual(set(values(r).values()), {"0"})
        row = next(c for c in r["checks"] if c["factors"] == ["weak", "Y"])
        nonzero = {f["field"]: f["value"] for f in row["contributions"] if f["value"] != "0"}
        self.assertEqual(nonzero, {"Q": "3/4", "L": "-3/4"})
        odd = example("witten_doublet")
        self.assertEqual(values(analyze_anomalies(odd))[("SU2_Witten", "weak")], "1")
        odd["fields"][0]["flavours"] = 2
        self.assertEqual(analyze_anomalies(odd)["status"], "passed")

    def test_discrete_and_budget_gaps_are_not_passes(self):
        w = example("witten_doublet")
        w["groups"].append({"id": "P", "kind": "cyclic", "order": 2, "role": "gauge"})
        self.assertEqual(analyze_anomalies(w)["status"], "failed")
        self.assertFalse(analyze_anomalies(w)["complete"])
        w["fields"][0]["flavours"] = 2
        self.assertEqual(analyze_anomalies(w)["status"], "partial")
        mix = analyze_currents(w, {"currents": [{"id": "A", "charges": {"psi": 1}}], "target": ["psi"]})
        self.assertEqual((mix["status"], mix["selected"]["kind"]), ("partial", "partial"))
        limit = analyze_anomalies(self.sm, max_weights=1)
        self.assertEqual(limit["status"], "partial")
        self.assertIsNone(values(limit)[("G3", "color")])
        early = analyze_currents(self.sm, self.config, max_operations=1)
        self.assertFalse(early["complete"])
        self.assertIsNone(early["selected"])

    def test_single_current_is_not_a_gauge_verdict(self):
        lepton = analyze_currents(self.sm, example("sm_lepton"))
        self.assertEqual(values(lepton), {("G2_X", "color"): "0", ("G2_X", "weak"): "3/2",
                                          ("U1_U1_X", "Y", "Y"): "-3/2", ("gravity2_X",): "3"})
        self.assertEqual(lepton["status"], "failed")
        self.assertEqual(analyze_anomalies(self.sm)["status"], "passed")

    def test_span_solution_reconstructed_and_checked_with_and_without_singlets(self):
        result = analyze_currents(self.sm, self.config)
        self.assertEqual(result["status"], "complete")
        self.assertEqual(result["target"], ["uc", "dc", "dc"] * 2)
        selected = result["selected"]
        self.assertEqual(selected["kind"], "gauge_only")
        self.assertEqual(selected["coefficients"], {"B": "-3", "L": "3"})
        self.assertEqual(selected["target_charge"], "6")
        self.assertEqual(values(selected)[("gravity2_X",)], "9")
        self.sm["fields"].append({"id": "Nc", "spin": "weyl", "su2": 1, "y": 0, "flavours": 3})
        self.config["currents"][1]["charges"]["Nc"] = -1
        # Include a dependent vector and change the basis order.
        self.config["currents"].insert(0, {"id": "B2", "charges": {
            "Q": "2/3", "uc": "-2/3", "dc": "-2/3"}})
        selected = analyze_currents(self.sm, self.config)["selected"]
        self.assertEqual(selected["kind"], "all_tested")
        self.assertEqual(selected["status"], "passed")
        self.assertEqual(selected["charges"]["Nc"], "-3")
        for field, value in selected["charges"].items():
            rebuilt = sum(Fraction(selected["coefficients"][i["id"]]) * Fraction(i["charges"].get(field, 0))
                          for i in self.config["currents"])
            self.assertEqual(rebuilt, Fraction(value))

    def test_neutral_and_fallback_targets(self):
        self.config["target"] = ["~L", "L"]
        r = analyze_currents(self.sm, self.config)
        self.assertTrue(r["complete"])
        self.assertIsNone(r["selected"])
        self.config.update(target=["~L"], currents=self.config["currents"][1:])
        s = analyze_currents(self.sm, self.config)["selected"]
        self.assertEqual(s["kind"], "charged_only")
        self.assertEqual(s["target_charge"], "1")
        self.assertEqual(s["coefficients"], {"L": "-1"})

    def test_prefer_current_uses_full_kernel(self):
        def current(gauge, gravity):
            return {"checks": [{"kind": "G2_X", "value": gauge}, {"kind": "gravity2_X", "value": gravity}]}

        inputs = [current("1/2", 1), current(0, -1), current("1/2", 0)]
        basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
        q = prefer_current(basis, (1, 0, 0), inputs)
        self.assertIn(q, [(1, 1, -1), (-1, -1, 1)])
        self.assertIsNone(prefer_current(basis, (0, 0, 0), inputs))
        self.assertEqual(prefer_current(basis[:1], (1, 0, 0), inputs[:1]), basis[0])
        with self.assertRaises(ValueError):
            prefer_current(basis, (1, 0), inputs)
        with self.assertRaises(ValueError):
            prefer_current(basis, (1, 0, 0), inputs[1:])

    def test_validate_current_configuration(self):
        for cfg in ({"charges": {"wrong": 1}}, {"charges": {"L": 1.0}},
                    {"charges": None}, {"charges": {}, "currents": []},
                    {"currents": [], "target": ["L"]}, {**self.config, "target": ["missing"]},
                    {**self.config, "currents": self.config["currents"] * 2},
                    {**self.config, "target": []}):
            with self.subTest(cfg=cfg), self.assertRaises(ValueError):
                analyze_currents(self.sm, cfg)
        with self.assertRaises(ValueError):
            mixed_rephasing_anomalies({"groups": [], "fields": [
                {"id": "s", "spin": "scalar", "reality": "real"}]}, {"s": 1})

    def cli(self, *args, expect_code=0):
        stdout, stderr = StringIO(), StringIO()
        with redirect_stdout(stdout), redirect_stderr(stderr):
            code = main(["--backend", "python", *map(str, args)])
        self.assertEqual(code, expect_code, stderr.getvalue() + stdout.getvalue())
        return json.loads((stderr if code else stdout).getvalue())

    def test_command_line_scope_model_report_roundtrip(self):
        self.assertEqual(self.cli("scope")["quantum_tasks"], ["anomalies", "currents", "discrete", "joint", "twisted", "match", "rg-stability", "evidence", "coleman-weinberg", "radiative-vacuum"])
        with TemporaryDirectory() as tmp:
            a = self.cli("anomalies", "--model", EXAMPLES / "sm_fields.json", "--output-dir", tmp)
            gauge = read_model_document(a["report_json"])
            self.assertEqual(gauge["status"], "passed")
            self.assertIn("Contributions by field", Path(a["report_markdown"]).read_text(encoding="utf-8"))
            q = self.cli("currents", "--report", a["report_json"], "--current-config",
                         EXAMPLES / "sm_currents.json", "--output-dir", tmp)
            r = read_model_document(q["report_json"])
            self.assertEqual(r["model_id"], a["model_id"])
            self.assertEqual(r["source_model_sha256"], source_digest(gauge["structured_input"]))
            self.assertEqual(r["input_report"]["upstream_source_model_sha256"], a["source_model_sha256"])
            self.assertTrue(r["input_report"]["model_id_verified"])
            self.assertEqual(r["selected"]["kind"], "gauge_only")
            self.assertIn("mixed gravitational term is nonzero", Path(q["report_markdown"]).read_text(encoding="utf-8"))

    def test_report_requires_matching_id_or_explicit_legacy_import(self):
        with TemporaryDirectory() as tmp:
            report = Path(tmp) / "report.json"
            args = ("anomalies", "--report", report, "--output-dir", tmp)
            legacy = {"structured_input": self.sm}
            report.write_text(json.dumps(legacy), encoding="utf-8")
            self.assertEqual(self.cli(*args, expect_code=2)["status"], "error")
            accepted = self.cli(*args, "--allow-unverified-report")
            imported = read_model_document(accepted["report_json"])["input_report"]
            self.assertFalse(imported["model_id_verified"])
            report.write_text(json.dumps(dict(legacy, model_id="tampered")), encoding="utf-8")
            self.assertEqual(self.cli(*args, "--allow-unverified-report", expect_code=2)["status"], "error")


if __name__ == "__main__":
    unittest.main()
