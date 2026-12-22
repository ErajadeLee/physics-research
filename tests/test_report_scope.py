# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Enforce the local researcher's contract independently of model instructions."""
from io import BytesIO
import json
import unittest
from unittest.mock import patch

from physics_dispatch import mcp_server
from physics_dispatch.reporting import ReportSession
from physics_dispatch.reporting.bundle import run_local
from physics_dispatch.reporting.render import render_markdown


MODEL = {"include_sm": True, "fields": []}
SETTINGS = dict(model=MODEL, tasks=["gauge"])
MOTIVE = dict(reason="Check charge normalization", test="Inspect the hypercharges")
CONTROL = dict(control_of="E1", inputs={"config": {"couplings": {"Y": "gPrime"}}})


class ReportScopeTests(unittest.TestCase):
    def test_default_rejects_extra_tasks_and_controls_even_with_a_reason(self):
        session = ReportSession(**SETTINGS)
        plan = session.invoke("physics_report_plan", {})
        self.assertEqual(plan["contract"]["scope_mode"], "strict")
        questions = {q["task"]: q for q in plan["questions"]}
        self.assertTrue(questions["gauge"]["authorized"])
        self.assertEqual(questions["gauge"]["control_fields"], [])
        self.assertFalse(questions["vacuum-study"]["authorized"])
        self.assertEqual(questions["vacuum-study"]["missing"], ["binding", "config"])
        self.assertEqual(questions["vacuum-study"]["control_fields"], [])
        session.invoke("physics_run", dict(task="gauge", inputs={}))
        for name, args in (
                ("physics_plan", dict(goal="vacuum-study")),
                ("physics_run", dict(task="inspect", inputs={}, **MOTIVE)),
                ("physics_plan", dict(goal="gauge", **CONTROL)),
                ("physics_run", dict(task="gauge", **CONTROL, **MOTIVE))):
            with self.subTest(tool=name, args=args), self.assertRaisesRegex(ValueError, "outside strict scope"):
                session.invoke(name, args)
        self.assertEqual(session.review()["usage"], dict(runs=1, controls=0, notes=0))
        self.assertIn("Strict mode", render_markdown(session.generate()))

    def test_scope_must_be_explicit_and_cannot_be_replaced(self):
        for mode in ("", "auto", True, None):
            with self.subTest(mode=mode), self.assertRaisesRegex(ValueError, "scope_mode"):
                ReportSession(**SETTINGS, scope_mode=mode)
        with self.assertRaisesRegex(ValueError, "outside strict scope"):
            ReportSession(**SETTINGS, inputs={"inspect": {}})
        session = ReportSession()
        plan = session.invoke("physics_report_plan", dict(**SETTINGS, scope_mode="exploratory",
                                                         inputs={"inspect": {}}))
        question = next(q for q in plan["questions"] if q["task"] == "inspect")
        self.assertFalse(question["required"])
        self.assertTrue(question["authorized"])
        self.assertIn("Exploratory mode", render_markdown(session.generate()))
        with self.assertRaises(ValueError):
            session.invoke("physics_report_plan", {"scope_mode": "strict"})
        inferred = ReportSession(MODEL, inputs={"running": {}}).review()
        self.assertIn("running", inferred["open_tasks"])

    def test_preflight_rejects_late_violation_before_any_solver_runs(self):
        bad_actions = [
            dict(task="inspect", **MOTIVE),
            dict(task="gauge", **CONTROL, **MOTIVE),
            dict(task="gauge", inputs={}, control_of="E4", **MOTIVE),
            dict(note=dict(kind="interpretation", zh="检查", en="Check", evidence=["E2"])),
            dict(note=dict(kind="next_step", zh="检查", en="Check"), task="gauge"),
        ]
        with patch("physics_dispatch.api.invoke") as solver:
            for bad in bad_actions:
                with self.subTest(action=bad), self.assertRaisesRegex(ValueError, "Action 2"):
                    run_local(dict(SETTINGS, actions=[{"task": "gauge"}, bad]))
            solver.assert_not_called()

    def test_preflight_projects_evidence_for_ready_tasks_only(self):
        session = ReportSession(MODEL, tasks=["running", "gauge"], required_controls=["gauge"])
        note = dict(kind="interpretation", zh="比较", en="Compare", evidence=["E1", "E2"])
        actions = [{"task": "running"}, {"task": "gauge"}, dict(task="gauge", **CONTROL, **MOTIVE),
                   {"note": note}]
        with patch("physics_dispatch.api.invoke") as solver:
            plans = session.preflight(actions)
            solver.assert_not_called()
        self.assertEqual(plans[0]["status"], "needs_input")
        self.assertEqual(plans[2]["control_of"], "E1")
        self.assertEqual(plans[3]["evidence"], ["E1", "E2"])
        self.assertEqual(session.receipts(), {})
        self.assertEqual(session.review()["usage"], dict(runs=0, controls=0, notes=0))

    def test_mcp_relisting_after_client_setup_reflects_the_bound_scope(self):
        session = ReportSession()
        output = BytesIO()
        server = mcp_server._Server(output, session.tools_catalog, session.invoke, None)
        self.assertIn("scope_mode", server.tools["physics_report_plan"]["inputSchema"]["properties"])
        session.invoke("physics_report_plan", SETTINGS)
        server.initialized = True
        server.handle(dict(jsonrpc="2.0", method="tools/list", id=1))
        schemas = {t["name"]: t["inputSchema"] for t in json.loads(output.getvalue())["result"]["tools"]}
        self.assertEqual(schemas["physics_report_plan"]["properties"], {})
        self.assertEqual(schemas["physics_plan"]["properties"]["goal"]["enum"], ["gauge"])
        self.assertEqual(schemas["physics_run"]["properties"]["task"]["enum"], ["gauge"])
