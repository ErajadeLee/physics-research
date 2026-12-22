# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Scientific verdicts must be grounded in the corresponding full receipt."""
from copy import deepcopy
import unittest

from physics_dispatch import invoke
from physics_dispatch.api import _load
from physics_dispatch.reporting.evidence import evaluate


class ReportEvidenceTests(unittest.TestCase):
    def receipt(self, task, **inputs):
        plan = invoke("physics_plan", dict(goal=task, inputs=inputs))
        self.assertEqual(plan["status"], "ready")
        return invoke("physics_run", dict(task=task, inputs=inputs, detail="full"))

    def check(self, receipt, execution, verdict):
        original = deepcopy(receipt)
        result = evaluate(receipt)
        self.assertEqual(receipt, original)
        self.assertEqual((result["execution"], result["verdict"]), (execution, verdict))
        self.assertTrue(result["observations"])
        for row in result["observations"]:
            self.assertTrue(row["label_zh"] and row["label_en"])
            value = receipt
            for key in row["path"].split("/")[1:]:
                value = value[int(key)] if isinstance(value, list) else value[key]
            self.assertEqual(value, row["value"])
        return result

    def test_scalar_action_uses_actual_operator_factors(self):
        model = dict(groups=[], fields=[dict(id="S", spin="scalar", reality="real")])
        report = self.check(self.receipt("lagrangian", model=model), "complete", "computed")
        factors = [r["value"] for r in report["observations"] if r["path"].endswith("/factors")]
        self.assertIn(["S"] * 4, factors)

    def test_global_current_and_gauge_anomalies_differ(self):
        receipt = self.receipt("evidence", example="sm-evidence")
        result = self.check(receipt, "complete", "mixed")
        rows = {r["path"]: r["value"] for r in result["observations"]}
        self.assertEqual(rows["/summary/anomaly_status"], "passed")
        self.assertEqual(rows["/summary/current_status"], "failed")
        gravity = [r for r in result["observations"] if "gravity2_X" in r["label_en"]]
        self.assertEqual([r["value"] for r in gravity], ["9"])

    def test_negative_witten_result_is_a_completed_test(self):
        receipt = self.receipt("anomalies", model=_load("quantum_analysis/witten_doublet"))
        result = self.check(receipt, "complete", "refuted")
        self.assertTrue(any("Witten" in r["label_en"] and r["value"] == "1"
                            for r in result["observations"]))
        self.check(self.receipt("anomalies", model=_load("quantum_analysis/sm_fields")),
                   "complete", "supported")
        self.check(dict(task="anomalies", status="passed", summary={"checks": []}),
                   "complete", "undetermined")

    def test_rg_stability_needs_a_nonempty_real_locus_and_complete_flow(self):
        for relation, beta, execution, verdict in [
                ("x", {"x": "x"}, "complete", "supported"),
                ("x", {"x": "1"}, "complete", "refuted"),
                ("x**2+1", {"x": "x"}, "complete", "undetermined"),
                ("x", {}, "partial", "undetermined")]:
            with self.subTest(relation=relation, beta=beta):
                cfg = dict(loop_order=1, real_symbols=["x"], relations=[relation], beta=beta)
                result = self.check(self.receipt("rg-stability", config=cfg), execution, verdict)
                values = {r["path"]: r["value"] for r in result["observations"]}
                self.assertEqual(values["/reports/rge.rg-stability/loop_order"], 1)
                if verdict == "refuted":
                    self.assertEqual(values["/summary/counterexample"]["values"], ["1"])
                if not beta:
                    self.assertEqual(values["/reports/rge.rg-stability/missing_beta"], ["x"])

    def test_error_and_missing_inputs_are_not_counterexamples(self):
        bad = self.receipt("rg-stability", config={})
        result = self.check(bad, "error", "not_evaluated")
        self.assertIn(bad["summary"]["message"], result["diagnostics"])
        missing = invoke("physics_plan", {"goal": "anomalies"})
        self.check(missing, "needs_input", "not_evaluated")

    def test_stopped_flow_and_invalid_crossing_are_not_extrapolated(self):
        result = self.check(dict(task="running", status="stopped",
                                 inputs=dict(config=dict(mu_start=1, mu_end=100)),
                                 summary=dict(final=dict(mu=5), reason="cutoff")),
                            "stopped", "undetermined")
        self.assertNotIn(100, [r["value"] for r in result["observations"]])
        events = [dict(status="located", physical_branch_exists=True, name="m2sq", mu=3,
                       min_inert_odd_m2=10, tree_phase_at_estimate="inert"),
                  dict(status="located", physical_branch_exists=False, name="axis", mu=4)]
        scan = dict(event_count=2, events=events, diagnostics=["partial scan"])
        result = self.check(dict(task="ma-parity", status="partial", summary=dict(scan=scan)),
                            "partial", "undetermined")
        self.assertIn("partial scan", result["diagnostics"])
        self.assertEqual([(r["value"], r["unit"]) for r in result["observations"]
                          if "unit" in r], [(3, "GeV"), (10, "GeV²")])

    def test_tree_candidate_does_not_certify_loop_vacuum_or_ranking(self):
        summary = dict(tree=dict(best=dict(background=[3], parity="preserved")),
                       loop=dict(scale=4, varied_indices=[0]), global_certified=False,
                       precision_check=dict(agreed=False), loop_parity="not_established",
                       fixed_input_scale=dict(scale=5, real_part_only=dict(tachyonic=[1])),
                       running_applied=False)
        result = self.check(dict(task="vacuum-study", status="partial", summary=summary),
                            "partial", "undetermined")
        rows = {r["path"]: r["value"] for r in result["observations"]}
        self.assertIs(rows["/summary/global_certified"], False)
        self.assertIs(rows["/summary/precision_check/agreed"], False)
        self.assertIs(rows["/summary/running_applied"], False)
        self.assertEqual(rows["/summary/loop_parity"], "not_established")
        self.assertEqual(rows["/summary/fixed_input_scale/real_part_only/tachyonic"], [1])
        self.assertTrue(any("negative modes" in item["en"] for item in result["limits"]))
