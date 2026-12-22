# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""The contract fixes coverage, the agent chooses actions, receipts fix findings."""
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from physics_core import source_digest
from physics_dispatch import invoke, tools_catalog
from physics_dispatch.reporting import ReportSession, validate_report
from physics_dispatch.reporting.bundle import run_local, verify_directory
from physics_dispatch.reporting.contract import QUESTIONS, prepare


SM = {"include_sm": True, "fields": []}
ODD = {"groups": [dict(id="weak", kind="lie", family="A", rank=1)],
       "fields": [dict(id="psi", spin="weyl", representations={"weak": [1]})]}
MOTIVE = dict(reason="Check sensitivity to the second doublet mass", test="Compare the tree phases")
CONTROL = dict(task="inert-vacuum", control_of="E1", **MOTIVE)


def example(name):
    return invoke("physics_example", {"name": name})["inputs"]


def calculate(session, task, inputs=None, **kwargs):
    return session.invoke("physics_run", dict(task=task, inputs=inputs or {}, **kwargs))


def control_session(**kwargs):
    return ReportSession(SM, inputs={"inert-vacuum": {"example": "two-doublets"}},
                         tasks=["inert-vacuum"], required_controls=["inert-vacuum"], **kwargs)


def varied():
    return dict(config=dict(example("two-doublets")["config"], m2sq=-3))


class ContractTests(unittest.TestCase):
    def test_scope_from_field_table_without_choosing_a_numerical_point(self):
        self.assertEqual(set(QUESTIONS), set(invoke("physics_catalog", {})["tasks"]))
        self.assertEqual(len(tools_catalog()), 4)
        session = ReportSession()
        self.assertEqual(len(session.tools_catalog()), 8)
        self.assertEqual(session.invoke("physics_report_plan", {})["missing"], ["model"])
        with self.assertRaises(ValueError):
            calculate(session, "inspect")
        plan = session.invoke("physics_report_plan", dict(model=SM))
        self.assertEqual(plan["open_tasks"], ["inspect", "lagrangian", "anomalies", "gauge"])
        self.assertEqual(plan["usage"]["runs"], 0)
        options = {q["task"]: q for q in plan["questions"] if not q["required"]}
        self.assertEqual(options["vacuum-study"]["missing"], ["binding", "config"])
        self.assertIn("parameter-count", options)
        self.assertEqual(ReportSession(dict(fields=[], groups=[])).review()["open_tasks"], ["inspect", "lagrangian"])
        cyclic = dict(groups=[dict(kind="cyclic", role="gauge", order=3, id="Z3")],
                      fields=[dict(id="X", spin="weyl", reps={"Z3": 1})])
        plan = ReportSession(cyclic).invoke("physics_report_plan", {})
        self.assertEqual(plan["contract"]["inputs"]["evidence"], {"config": {"discrete": ["Z3"]}})

    def test_lock_model_selection_scope_and_budget(self):
        args = dict(model=deepcopy(SM), tasks=["gauge"], budget={"max_runs": 2})
        session = ReportSession(**args)
        args["model"]["fields"].append({})
        plan = session.invoke("physics_report_plan", {})
        plan["contract"]["budget"]["max_runs"] = 50
        self.assertEqual(session.review()["budget"]["max_runs"], 2)
        for change in (dict(model=SM), dict(tasks=["inspect"]), dict(budget=dict(max_runs=6))):
            with self.assertRaises(ValueError):
                session.invoke("physics_report_plan", change)
        for supplied in ({"example": "sm-gauge"}, {"model": ODD}, {"config": {"max_entries": 1}}):
            with self.assertRaises(ValueError):
                calculate(session, "gauge", supplied)
        self.assertEqual(calculate(session, "gauge")["status"], "complete")
        for bad in (dict(tasks=["ma-parity"]), dict(inputs={"gauge": {"model": ODD}}),
                    dict(inputs={"evolve": {"system": {"flow": {"model_id": "different"}}}}),
                    dict(inputs={"events": {"config": {"model_id": "other"}}}),
                    dict(inputs={"inspect": {"model": {"data_file": "secret"}}}),
                    dict(budget=dict(max_runs=True)), dict(budget=dict(max_seconds=0)),
                    dict(budget=dict(max_runs=65)), dict(budget=dict(max_controls=-1)),
                    dict(tasks=["inspect"], required_controls=["inspect"]), dict(tasks=[])):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                ReportSession(SM, **bad)

    def test_missing_numerics_and_independent_symbolic_progress(self):
        s = ReportSession(SM, tasks=["vacuum-study", "anomalies"])
        missing = calculate(s, "vacuum-study")
        self.assertEqual(missing["status"], "needs_input")
        self.assertNotIn("evidence_id", missing)
        self.assertEqual(calculate(s, "anomalies")["evidence_id"], "E1")
        r = s.generate()
        self.assertEqual((r["execution_status"], r["research_status"], r["report_status"]),
                         ("complete", "needs_input", "complete"))
        self.assertEqual(s.validate()["open_tasks"], ["vacuum-study"])
        self.assertIn("open_questions", r["review_reasons"])
        self.assertEqual(run_local({"tasks": ["gauge"]})["missing"], ["model"])

    def test_freedom_to_select_order_and_expand_with_an_explicit_test(self):
        s = ReportSession(ODD, tasks=["inspect", "anomalies"], scope_mode="exploratory")
        calculate(s, "anomalies")
        with self.assertRaises(ValueError):
            calculate(s, "gauge")
        calculate(s, "gauge", reason="One-loop consistency", test="Check the sign of b")
        self.assertEqual(s.validate()["open_tasks"], ["inspect"])
        calculate(s, "inspect")
        r = s.generate()
        self.assertEqual([f["task"] for f in r["findings"]], ["anomalies", "gauge", "inspect"])
        self.assertEqual(r["findings"][0]["verdict"], "refuted")
        self.assertEqual(r["research_status"], "completed")
        self.assertEqual(r["execution_status"], "complete")
        with self.assertRaises(ValueError):
            calculate(s, "thresholds", **MOTIVE)

    def test_mixed_evidence_is_reviewable(self):
        model = example("sm-evidence")["model"]
        s = ReportSession(model, tasks=["evidence"], inputs={"evidence": {"example": "sm-evidence"}})
        r = calculate(s, "evidence")
        self.assertEqual(r["example"], "sm-evidence")
        f = s.generate()["findings"][0]
        self.assertEqual((f["scope"], f["verdict"]), ("model", "mixed"))
        self.assertIn("mixed_evidence", s.validate()["review_reasons"])
        self.assertEqual({x["value"] for x in f["observations"]
                          if x["path"] in ("/summary/anomaly_status", "/summary/current_status")},
                         {"passed", "failed"})


class ResearchTests(unittest.TestCase):
    def test_control_requirements_and_replay(self):
        s = control_session()
        with self.assertRaises(ValueError):
            calculate(s, inputs=varied(), **CONTROL)
        calculate(s, "inert-vacuum")
        q = s.review()["questions"][0]
        self.assertEqual(q["status"], "needs_control")
        self.assertIn("config.m2sq", q["control_fields"])
        for change in (dict(inputs={}), dict(reason=""), dict(test=""),
                       dict(control_of="E3"), dict(task="inspect")):
            with self.assertRaises(ValueError):
                calculate(s, **{**CONTROL, "inputs": varied(), **change})
        calculate(s, inputs=varied(), **CONTROL)
        r = s.invoke("physics_report_generate", {})
        a, b = r["findings"]
        self.assertEqual((a["scope"], b["control_of"], b["changes"]),
                         ("independent", "E1", ["/config/m2sq"]))
        self.assertEqual(b["input_comparison"], [dict(path="/config/m2sq", baseline=-0.5, control=-3)])
        self.assertEqual(r["research_status"], "completed")
        self.assertIn("independent_results", r["review_reasons"])
        self.assertEqual(validate_report(r, s.receipts())["report_id"], r["report_id"])
        with TemporaryDirectory() as d:
            target = Path(d, "report")
            s.export(target)
            replay = json.loads((target / "replay.json").read_text(encoding="utf8"))
            self.assertEqual(run_local(replay)["report_id"], r["report_id"])
            (target / "report.md").unlink()
            self.assertEqual(verify_directory(target)["report_status"], "invalid")

    def test_required_interpretation_must_cover_baseline_and_control_together(self):
        s = control_session(require_interpretation=True)
        calculate(s, "inert-vacuum")
        calculate(s, inputs=varied(), **CONTROL)
        note = dict(kind="interpretation", zh="比较两个参数点的树级真空。",
                    en="Compare tree vacua at the two points.", evidence=["E1"])
        s.invoke("physics_report_review", {"note": note})
        self.assertEqual(s.review()["questions"][0]["status"], "needs_interpretation")
        self.assertEqual(s.generate()["research_status"], "partial")
        note["evidence"].append("E2")
        s.invoke("physics_report_review", {"note": note})
        self.assertEqual(s.validate()["research_status"], "completed")
        self.assertTrue(s.validate()["review_required"])
        self.assertTrue(s.generate()["normalized_model"]["fields"])

    def test_cannot_swap_nested_theory_or_threshold_maps(self):
        for task, cfg, replacement in (
                ("events", {"beta": {"g": "g**2"}}, {"beta": {"g": "0"}}),
                ("thresholds", example("threshold-demo")["config"], {"regimes": []}),
                ("vacuum-study", {}, {"parity": []})):
            s = ReportSession(SM, tasks=[task], required_controls=[task], inputs={task: {"config": cfg}})
            with self.subTest(task=task), self.assertRaises(ValueError):
                prepare(s.generate()["contract"], task, dict(config={**cfg, **replacement}), control=True)

    def test_control_cannot_substitute_for_partial_baseline(self):
        s = ReportSession(SM, tasks=["gauge"], required_controls=["gauge"],
                          inputs={"gauge": {"config": {"max_entries": 1}}})
        self.assertEqual(calculate(s, "gauge")["status"], "partial")
        with self.assertRaises(ValueError):
            calculate(s, "gauge", {"config": {}}, control_of="E1", **MOTIVE)
        self.assertEqual(s.validate()["open_tasks"], ["gauge"])

    def test_budget_and_isolated_sessions(self):
        a = ReportSession(ODD, tasks=["inspect", "gauge"], budget={"max_runs": 1})
        b = ReportSession(ODD, tasks=["inspect"])
        calculate(a, "inspect")
        self.assertEqual(calculate(a, "gauge")["reason"], "max_runs")
        self.assertEqual(a.generate()["research_status"], "budget_exhausted")
        self.assertEqual(b.receipts(), {})
        self.assertEqual(b.generate()["execution_status"], "not_run")
        s = control_session(budget={"max_controls": 0, "max_notes": 0})
        calculate(s, "inert-vacuum")
        self.assertEqual(calculate(s, inputs=varied(), **CONTROL)["reason"], "max_controls")
        note = dict(kind="hypothesis", zh="待检验", en="To be tested")
        self.assertEqual(s.invoke("physics_report_review", {"note": note})["reason"], "max_notes")
        with patch("physics_dispatch.reporting.session.monotonic", side_effect=[0, 1]):
            timed = ReportSession(SM, budget={"max_seconds": 1})
            self.assertEqual(calculate(timed, "inspect")["reason"], "max_seconds")
            self.assertEqual(timed.validate()["research_status"], "budget_exhausted")

    def test_tool_error_cannot_support_a_physical_interpretation(self):
        s = ReportSession(SM, tasks=["gauge"], inputs={"gauge": {"config": {"unknown": 3}}})
        self.assertEqual(calculate(s, "gauge")["status"], "error")
        self.assertEqual(s.generate()["findings"][0]["verdict"], "not_evaluated")
        note = dict(kind="interpretation", zh="说明", en="Explanation", evidence=["E1"])
        with self.assertRaises(ValueError):
            s.invoke("physics_report_review", {"note": note})
        self.assertEqual(s.validate()["research_status"], "error")

    def test_agent_notes_cannot_become_verdicts(self):
        s = ReportSession(SM, tasks=["gauge"])
        calculate(s, "gauge")
        note = dict(kind="interpretation", zh="有待审阅", en="Needs review", evidence=["E1"])
        for change in (dict(evidence=[]), dict(evidence=["E2"]), dict(kind="confirmed"),
                       dict(verdict="supported"), dict(zh="")):
            with self.assertRaises(ValueError):
                s.invoke("physics_report_review", {"note": {**note, **change}})
        s.invoke("physics_report_review", {"note": note})
        note["zh"] = "new claim"
        r = s.generate()
        self.assertEqual(r["notes"][0]["zh"], "有待审阅")
        self.assertIn("agent_commentary", r["review_reasons"])
        self.assertEqual(r["findings"][0]["verdict"], "computed")
        for field in ("claims", "receipts", "directory", "verdict"):
            with self.assertRaises(ValueError):
                s.invoke("physics_report_generate", {field: {}})

    def test_validation_reconstructs_stage_links_values_and_outcomes(self):
        s = ReportSession(ODD, tasks=["anomalies"])
        result = calculate(s, "anomalies", detail="full")
        result["reports"].clear()
        report = s.generate()
        receipts = s.receipts()
        for mutate in (lambda r, e: r["findings"][0].update(verdict="supported"),
                       lambda r, e: r["findings"][0]["observations"][0].update(value=3),
                       lambda r, e: r["contract"].update(objective="replacement"),
                       lambda r, e: r.update(execution_status="error"),
                       lambda r, e: e.clear(),
                       lambda r, e: e["E1"]["reports"]["quantum.anomalies"].update(checks=[]),
                       lambda r, e: e["E1"]["inputs"].update(model=SM)):
            a, b = deepcopy(report), deepcopy(receipts)
            mutate(a, b)
            a["report_id"] = source_digest({k: v for k, v in a.items() if k != "report_id"})
            self.assertEqual(validate_report(a, b)["report_status"], "invalid")
        self.assertEqual(s.validate()["report_status"], "complete")
