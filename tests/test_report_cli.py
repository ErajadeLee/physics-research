# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Offline, process-level checks of report publication and the opt-in MCP tools."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


MODEL = {"include_sm": True, "fields": []}
CONTRACT = dict(model=MODEL, tasks=["gauge"], objective="核对规范系数")
BASE = {"physics_catalog", "physics_example", "physics_plan", "physics_run"}
REPORT = {"physics_report_plan", "physics_report_review", "physics_report_validate",
          "physics_report_generate"}


def save(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False), encoding="utf-8")
    return path


class ReportCliTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.contract = save(self.root / "contract.json", CONTRACT)

    def invoke(self, module, *args, wire=b"", code=0):
        proc = subprocess.run([sys.executable, "-B", "-m", module, *args],
                              cwd=Path(__file__).resolve().parents[1],
                              env=dict(os.environ, PYTHONIOENCODING="utf-8"),
                              input=wire, capture_output=True, timeout=45)
        self.assertEqual(proc.returncode, code, (proc.stderr or proc.stdout).decode("utf-8", "replace"))
        return proc.stdout or proc.stderr

    def cli(self, *args, code=0):
        return json.loads(self.invoke("physics_dispatch", *args, code=code))

    def test_plan_raw_model_and_run_fixed_scope(self):
        model = save(self.root / "model.json", MODEL)
        plan = self.cli("report", "--model", model, "--plan-only")
        self.assertEqual(plan["status"], "ready")
        self.assertEqual(plan["usage"]["runs"], 0)
        self.assertEqual(set(plan["open_tasks"]), {"inspect", "lagrangian", "anomalies", "gauge"})
        report = self.cli("report", "--inputs", self.contract)
        self.assertEqual(report["contract"]["model_id"], plan["contract"]["model_id"])
        self.assertEqual(report["contract"]["objective"], CONTRACT["objective"])
        self.assertEqual([f["task"] for f in report["findings"]], ["gauge"])
        self.assertEqual(report["research_status"], "completed")

    def test_plan_only_checks_the_same_actions_as_execution(self):
        save(self.contract, dict(CONTRACT, actions=[{"task": "gauge"}]))
        plan = self.cli("report", "--inputs", self.contract, "--plan-only")
        self.assertEqual(plan["contract"]["scope_mode"], "strict")
        self.assertEqual(plan["planned_actions"][0]["task"], "gauge")
        self.assertEqual(plan["usage"]["runs"], 0)
        save(self.contract, dict(CONTRACT, actions=[{"task": "gauge"}, {"task": "inspect"}]))
        target = self.root / "unauthorized"
        for flags in (["--plan-only"], ["--out", target]):
            error = self.cli("report", "--inputs", self.contract, *flags, code=2)
            self.assertIn("Action 2", error["message"])
            self.assertIn("outside strict scope", error["message"])
            self.assertFalse(target.exists())

    def test_export_verify_replay_and_preserve_existing_directory(self):
        note = dict(kind="interpretation", zh="核对超荷约定", en="Check hypercharge", evidence=["E1"])
        save(self.contract, dict(CONTRACT, actions=[{"task": "gauge"}, {"note": note}]))
        root = self.root / "original"
        first = self.cli("report", "--inputs", self.contract, "--out", root)
        self.assertEqual(first["report_status"], "complete")
        self.assertEqual(self.cli("report-verify", root)["report_id"], first["report_id"])
        report = json.loads((root / "report.json").read_bytes())
        self.assertEqual(report["notes"], [note])
        receipt = json.loads((root / "evidence/E1.json").read_bytes())
        self.assertEqual(receipt["summary"]["coefficients"]["Y"], "41/6")
        self.assertEqual(report["findings"][0]["receipt_id"], receipt["receipt_id"])
        new = self.root / "replayed"
        self.assertEqual(json.loads((root / "replay.json").read_bytes())["scope_mode"], "strict")
        second = self.cli("report", "--inputs", root / "replay.json", "--out", new)
        self.assertEqual(second["report_id"], first["report_id"])
        prior = {p: p.read_bytes() for p in root.rglob("*") if p.is_file()}
        error = self.cli("report", "--inputs", self.contract, "--out", root, code=2)
        self.assertEqual(error["status"], "error")
        self.assertEqual(prior, {p: p.read_bytes() for p in root.rglob("*") if p.is_file()})

    def test_verify_detects_changes_to_evidence_replay_and_views(self):
        root = self.root / "report"
        self.cli("report", "--inputs", self.contract, "--out", root)
        evidence = root / "evidence/E1.json"
        altered = json.loads(evidence.read_bytes())
        altered["summary"]["coefficients"]["Y"] = "0"
        for path, bad in [(evidence, json.dumps(altered)), (root / "replay.json", "{}"),
                          (root / "report.md", "changed"), (root / "report.html", "changed")]:
            with self.subTest(file=path.name):
                original = path.read_bytes()
                try:
                    path.write_text(bad, encoding="utf-8")
                    result = self.cli("report-verify", root, code=2)
                    self.assertEqual(result["report_status"], "invalid")
                    self.assertTrue(result["issues"])
                finally:
                    path.write_bytes(original)

    def test_language_is_a_verified_view_setting_and_preserves_legacy_bundles(self):
        from physics_core import source_digest
        save(self.contract, {"model": MODEL, "tasks": ["gauge"]})
        views = {}
        for lang, flags in (("en", []), ("zh", ["--language", "zh"]), ("both", ["--language", "both"])):
            target = self.root / lang
            result = self.cli("report", "--inputs", self.contract, *flags, "--out", target)
            self.assertEqual(self.cli("report-verify", target)["report_id"], result["report_id"])
            views[lang] = result["report_id"]
            html = (target / "report.html").read_text(encoding="utf-8")
            md = (target / "report.md").read_text(encoding="utf-8")
            for view in (html, md):
                self.assertEqual("Physics research report" in view, lang != "zh")
                self.assertEqual("物理研究报告" in view, lang != "en")
                if lang == "en":
                    self.assertNotRegex(view, r"[\u4e00-\u9fff]")
            manifest = json.loads((target / "environment.json").read_bytes())
            self.assertEqual(manifest["language"], lang)
        self.assertEqual(len(set(views.values())), 1)
        manifest.pop("language")
        manifest.pop("digest")
        save(target / "environment.json", dict(manifest, digest=source_digest(manifest)))
        self.assertEqual(self.cli("report-verify", target)["report_id"], views["both"])

    def mcp(self, flags, *calls):
        messages = [
            dict(id=0, method="initialize", params=dict(protocolVersion="2025-06-18", capabilities={},
                                                        clientInfo=dict(name="test", version="1"))),
            dict(method="notifications/initialized"),
            dict(id=1, method="tools/list"),
        ]
        for i, (name, arguments) in enumerate(calls, 2):
            messages.append(dict(id=i, method="tools/call", params=dict(name=name, arguments=arguments)))
        wire = b"".join(json.dumps(dict(jsonrpc="2.0", **msg)).encode() + b"\n" for msg in messages)
        output = self.invoke("physics_dispatch.mcp_server", *flags, wire=wire)
        replies = {msg["id"]: msg for msg in map(json.loads, output.splitlines())}
        tools = {t["name"]: t["inputSchema"] for t in replies[1]["result"]["tools"]}
        self.assertEqual(set(tools), BASE | REPORT if flags else BASE)
        return tools, [replies[i] for i in range(2, 2 + len(calls))]

    def test_mcp_report_opt_in_and_process_isolation(self):
        _, (unknown,) = self.mcp([], ("physics_report_plan", {}))
        self.assertEqual(unknown["error"]["code"], -32602)
        tools, replies = self.mcp(["--report"], ("physics_report_plan", {}),
                                  ("physics_report_plan", CONTRACT), ("physics_run", dict(task="gauge", inputs={})),
                                  ("physics_report_review", {}))
        self.assertIn("model", tools["physics_report_plan"]["properties"])
        self.assertEqual(tools["physics_report_plan"]["properties"]["scope_mode"]["default"], "strict")
        missing, plan, run, review = [r["result"]["structuredContent"] for r in replies]
        self.assertEqual(missing["status"], "needs_input")
        self.assertEqual(plan["open_tasks"], ["gauge"])
        self.assertEqual(run["evidence_id"], "E1")
        self.assertEqual(review["open_tasks"], [])
        _, (fresh,) = self.mcp(["--report"], ("physics_report_plan", {}))
        self.assertEqual(fresh["result"]["structuredContent"]["missing"], ["model"])

    def test_mcp_strict_scope_filters_schema_and_rejects_a_direct_call(self):
        tools, (bad, review) = self.mcp(
            ["--report-contract", self.contract],
            ("physics_run", dict(task="inspect", inputs={}, reason="Check", test="Read charges")),
            ("physics_report_review", {}))
        self.assertEqual(tools["physics_run"]["properties"]["task"]["enum"], ["gauge"])
        self.assertEqual(tools["physics_plan"]["properties"]["goal"]["enum"], ["gauge"])
        self.assertTrue(bad["result"]["isError"])
        self.assertIn("outside strict scope", bad["result"]["structuredContent"]["message"])
        self.assertEqual(review["result"]["structuredContent"]["usage"]["runs"], 0)

    def test_mcp_host_contract_is_fixed_and_paths_are_not_agent_arguments(self):
        path = self.root / "untrusted"
        tools, replies = self.mcp(["--report-contract", self.contract],
                                  ("physics_report_plan", {}),
                                  ("physics_report_plan", dict(CONTRACT, tasks=["inspect"])),
                                  ("physics_plan", dict(goal="gauge", inputs={})),
                                  ("physics_run", dict(task="gauge", inputs={})),
                                  ("physics_report_validate", {}),
                                  ("physics_report_generate", {"directory": str(path)}),
                                  ("physics_report_generate", {}))
        self.assertEqual(tools["physics_report_plan"]["properties"], {})
        self.assertEqual([r["result"]["isError"] for r in replies],
                         [False, True, False, False, False, True, False])
        plan, _, ready, run, check, _, report = [r["result"]["structuredContent"] for r in replies]
        self.assertEqual(ready["missing"], [])
        self.assertEqual(report["contract"], plan["contract"])
        self.assertEqual(report["contract"]["tasks"], ["gauge"])
        self.assertEqual(report["findings"][0]["id"], run["evidence_id"])
        self.assertEqual(report["research_status"], "completed")
        self.assertEqual(check["issues"], [])
        self.assertEqual(check["report_id"], report["report_id"])
        self.assertFalse(path.exists())
