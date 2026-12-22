# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Presentation checks with synthetic evidence only."""
from copy import deepcopy
from html.parser import HTMLParser
import unittest

from physics_dispatch.reporting.render import render_html, render_markdown


def fixture():
    return {
        "contract": {"objective": "Check the model", "model_id": "model-A", "contract_id": "contract-A",
                     "model": {"name": "Example", "fields": [{"id": "phi", "spin": "scalar"}]},
                     "budget": {"max_runs": 5}},
        "report_status": "complete", "research_status": "partial", "stop_reason": "needs_input",
        "questions": [{"task": "spectrum", "zh": "质量？", "en": "Masses?",
                       "status": "needs_input", "missing": ["breaking"]}],
        "findings": [{"id": "E2", "task": "test", "control_of": "E1",
                      "reason": "A second check", "test": "Turn off the coupling",
                      "execution": "complete", "verdict": "failed",
                      "stages": [{"stage": "field", "status": "passed", "result_id": "result-A"}],
                      "input_id": "inputs-A", "receipt_id": "receipt-A",
                      "limits": [{"zh": "只检验了局部曲率。", "en": "Local curvature only."}],
                      "diagnostics": ["Negative eigenvalue"],
                      "observations": [{"path": "/summary/min_m2", "value": -3.125, "unit": "GeV²"}]}],
        "notes": [{"kind": "interpretation", "zh": "可能不稳定。", "en": "Possibly unstable.",
                   "evidence": ["E2"]}],
    }


class _Tags(HTMLParser):
    def __init__(self):
        super().__init__()
        self.tags = []

    def handle_starttag(self, tag, attrs):
        self.tags.append(tag)


class RenderTests(unittest.TestCase):
    def test_english_is_the_default_and_user_input_is_preserved(self):
        report = fixture()
        report.update(review_required=True, review_reasons=["open_questions"])
        report["findings"][0]["observations"][0].update(label_en="Mass squared", label_zh="质量平方")
        for render in (render_markdown, render_html):
            default = render(report)
            self.assertEqual(default, render(report, language="en"))
            self.assertNotRegex(default, r"[\u4e00-\u9fff]")
            for phrase in ("Physics research report", "Masses?", "Local curvature only.",
                           "Mass squared", "Possibly unstable.", "Scientific review required"):
                self.assertIn(phrase, default)
            chinese = render(report, language="zh")
            self.assertIn("可能不稳定。", chinese)
            self.assertNotIn("Possibly unstable.", chinese)
            with self.assertRaises(ValueError):
                render(report, language="invalid")
        self.assertIn('<html lang="en">', render_html(report))
        self.assertIn('<html lang="zh">', render_html(report, language="zh"))
        report["contract"]["objective"] = "原始问题 / User input"
        self.assertIn("原始问题 / User input", render_markdown(report))

    def test_markdown_tables_have_literal_delimiters_and_escaped_cells(self):
        report = fixture()
        report["contract"]["objective"] = "A | B"
        output = render_markdown(report)
        self.assertIn(r"A \| B", output)
        tables = [b.splitlines() for b in output.split("\n\n") if b.startswith("| ")]
        self.assertGreater(len(tables), 1)
        for header, delimiter, *_ in tables:
            self.assertEqual(delimiter, "| " + " | ".join(["---"] * (header.count("|") - 1)) + " |")

    def test_shared_evidence_and_distinct_decisions(self):
        report = fixture()
        before = deepcopy(report)
        for render in (render_markdown, render_html):
            doc = render(report, language="both")
            self.assertEqual(doc, render(report, language="both"))
            self.assertEqual(report, before)
            for value in ("phi", "scalar", "partial", "complete", "failed", "needs_input", "breaking",
                          "E1", "evidence/E2.json", "inputs-A", "result-A", "receipt-A", "contract-A",
                          "A second check", "Turn off the coupling", "Negative eigenvalue",
                          "/summary/min_m2", "-3.125", "GeV²", "Interpretation"):
                self.assertIn(value, doc)
            self.assertLess(doc.index("只检验了局部曲率。"), doc.index("Local curvature only."))
            self.assertLess(doc.index("Agent commentary"), doc.index("可能不稳定。"))
            self.assertLess(doc.index("可能不稳定。"), doc.index("Possibly unstable."))

    def test_missing_evidence_and_warnings(self):
        empty = {"contract": {}, "issues": ["data missing"], "report_status": "invalid"}
        for render in (render_markdown, render_html):
            doc = render(empty)
            self.assertIn("data missing", doc)
            self.assertIn("invalid", doc)
            self.assertIn("No calculation results", doc)
            self.assertNotIn("evidence/E1", doc)

    def test_obligations_and_optional_research_remain_separate(self):
        report = fixture()
        report["contract"].update(tasks=["spectrum", "lagrangian"],
                                  inputs={"spectrum": {"example": "synthetic-demo"}})
        report.update(execution_status="stopped", usage={"runs": 2})
        report["questions"].append({"task": "classify-cp", "required": False,
                                    "status": "suggested", "missing": ["config"]})
        report["findings"][0]["changes"] = ["/config/initial/yN"]
        for render in (render_markdown, render_html):
            doc = render(report)
            self.assertLess(doc.index("Required questions"), doc.index("spectrum"))
            self.assertLess(doc.index("lagrangian"), doc.index("Optional questions"))
            self.assertLess(doc.index("Optional questions"), doc.index("classify-cp"))
            for token in ("unreported", "synthetic-demo", "stopped", "runs", "suggested",
                          "config", "/config/initial/yN", "Completed 0/2 required questions",
                          "Open questions include spectrum, lagrangian."):
                self.assertIn(token, doc)

    def test_scope_is_visible_in_questions_evidence_and_agent_citations(self):
        report = fixture()
        report["contract"]["model"]["symmetries"] = {"discrete": ["Z2"]}
        report["questions"] = [
            dict(task="inspect", scope="model", status="complete", evidence=["E1"]),
            dict(task="events", scope="independent", status="undetermined", evidence=["E2"]),
            dict(task="spectrum", scope="model", status="needs_input", required=False),
        ]
        report["findings"] = [
            dict(id="E1", task="inspect", scope="model", execution="complete", verdict="computed"),
            dict(id="E2", task="events", scope="independent", execution="stopped", verdict="undetermined"),
        ]
        report["notes"][0]["evidence"] = ["E1", "E2"]
        for render in (render_markdown, render_html):
            doc = render(report, language="both")
            for text in ("独立计算只检验各自的输入", "no direct evidence", "对称性 / Symmetries", "Z2",
                         "Completed 1/2 required questions", "Open questions include events.",
                         "E1 · inspect · 本模型 / Model", "E2 · events · 独立计算 / Independent",
                         "Interpretation · E1, E2 (独立计算 / Independent)"):
                self.assertIn(text, doc)
            coverage = doc[doc.index("Required questions"):doc.index("Evidence and limitations")]
            self.assertIn("本模型 / Model", coverage)
            self.assertIn("独立计算 / Independent", coverage)

    def test_unrun_independent_question_is_disclosed_without_assuming_a_model_link(self):
        report = {"contract": {}, "questions": [
            dict(task="events", scope="independent", status="needs_input", missing=["system"])]}
        for render in (render_markdown, render_html):
            doc = render(report, language="both")
            self.assertIn("Independent calculations", doc)
            self.assertIn("独立计算 / Independent", doc)
            self.assertIn("system", doc)
            self.assertNotIn("本模型 / Model", doc)
            self.assertNotIn("Independent calculations", render(fixture()))

    def test_control_obligations_and_reasons_for_scientific_review(self):
        report = {
            "contract": {"tasks": ["events", "running"], "required_controls": ["running"]},
            "questions": [dict(task="events", status="needs_control", requires_control=True)],
            "review_required": True, "review_reasons": ["conditional_evidence", "open_questions"],
        }
        for render in (render_markdown, render_html):
            doc = render(report, language="both")
            for text in ("需科学审阅", "Scientific review required", "Conditional findings",
                         "尚未解决的约定问题", "仍缺完整对照", "baseline and control runs for events, running",
                         "needs_control", "Completed 0/2 required questions"):
                self.assertIn(text, doc)

    def test_untrusted_prose_is_literal_data(self):
        report = fixture()
        payload = '<img src=x onerror=bad>\n# Forged header ![leak](https://example.org) | `x`'
        report["notes"][0]["zh"] = payload
        report["contract"]["model"]["name"] = "</title><script>bad()</script>"
        report["issues"] = [payload]
        html = render_html(report)
        parsed = _Tags()
        parsed.feed(html)
        self.assertTrue({"script", "img", "a", "iframe"}.isdisjoint(parsed.tags))
        self.assertIn("default-src 'none'", html)
        self.assertIn("&lt;img", html)
        md = render_markdown(report)
        for bad in ("<script>", "<img", "![leak]", "\n# Forged", "`x`"):
            self.assertNotIn(bad, md)

    def test_abbreviations_never_hide_diagnostics(self):
        report = fixture()
        report["findings"][0]["observations"] = [
            {"path": f"/samples/{i}", "value": "x" * 700} for i in range(51)]
        for render in (render_markdown, render_html):
            doc = render(report)
            self.assertIn("48/51", doc)
            self.assertIn("48 abbreviated values", doc)
            self.assertNotIn("x" * 700, doc)
            self.assertIn("Negative eigenvalue", doc)
            self.assertIn("evidence/E2.json", doc)
