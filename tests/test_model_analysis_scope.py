# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Scope regression tests. Never run a process-specific backend."""
import contextlib
import io
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

from model_analysis import __version__, native
from model_analysis.__main__ import main
from model_analysis.analysis import analyze
from model_analysis.scope import analysis_scope
from model_analysis.symmetries import analyze_symmetries


def cli(*args):
    out, err = io.StringIO(), io.StringIO()
    with mock.patch.object(sys, "argv", ["model-analysis", "--backend", "python", *map(str, args)]), \
            contextlib.redirect_stdout(out), contextlib.redirect_stderr(err), \
            mock.patch("subprocess.Popen", side_effect=AssertionError("unexpected external task")), \
            mock.patch.object(native, "_mode", "python"):
        try:
            code = main()
        except SystemExit as exc:
            code = exc.code
    return code, out.getvalue(), err.getvalue()


class AnalysisOnlyTests(unittest.TestCase):
    def test_scope_is_explicit_and_read_only(self):
        with mock.patch.object(native, "configure", side_effect=AssertionError("unexpected backend")):
            code, out, err = cli("scope")
        self.assertEqual((code, err), (0, ""))
        info = json.loads(out)
        self.assertEqual(info, {"version": __version__, **analysis_scope()})
        self.assertEqual(info["mode"], "model_analysis_only")
        self.assertIs(info["phenomenology_enabled"], False)
        self.assertIs(info["external_task_fallback"], False)
        self.assertCountEqual(info["model_tasks"], ("group", "finite", "tensors", "analyze", "lagrangian",
                                                   "break", "spectrum", "chains", "anomalies", "symmetries", "flavour", "strata", "equivalence", "cp", "multistrata", "search-cp", "search-equivalence",
               "parameter-count", "spurions", "protection", "classify-cp", "vacuum-stability", "export-rge", "inert-vacuum", "component-vacuum"))
        self.assertCountEqual(info["utilities"], ("scope", "backend", "uvbuilder-interface"))
        analysis_scope()["model_tasks"].append("derive")
        self.assertNotIn("derive", analysis_scope()["model_tasks"])

    def test_non_model_commands_or_flags_fail_before_backend_selection(self):
        with tempfile.TemporaryDirectory() as folder, \
                mock.patch.object(native, "configure", side_effect=AssertionError("unexpected backend")):
            for args in [("derive",), ("model-report",), ("majorana",), ("matching",), ("decay",),
                         ("analyze", "--model", "unused", "--task", "full"),
                         ("analyze", "--model", "unused", "--engine", "legacy"),
                         ("analyze", "--model", "unused", "--max-loop", "1")]:
                with self.subTest(args=args):
                    code, out, err = cli(*args, "--output-dir", folder)
                    self.assertEqual((code, out), (2, ""))
                    self.assertIn("error:", err)
                    self.assertEqual(list(Path(folder).iterdir()), [])

    def test_explicit_phenomenology_inputs_rejected_at_api_boundary(self):
        for model in ({"fields": []}, {"groups": [], "fields": []}):
            for name in ("task", "phenomenology", "observables", "max_loop"):
                with self.subTest(name=name, legacy="groups" not in model):
                    with self.assertRaisesRegex(ValueError, name):
                        analyze({**model, name: "derive"})
        with self.assertRaisesRegex(ValueError, "decay"):
            analyze_symmetries({"groups": [], "fields": []}, {"decay": "example"})

    def test_tensor_file_cannot_request_a_process(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder, "input.json")
            path.write_text('{"dimensions":[1],"generators":[],"task":"matching"}', encoding="utf-8")
            code, out, err = cli("tensors", "--input", path)
            self.assertEqual((code, out), (2, ""))
            self.assertIn("task", err)
        example = Path(__file__).resolve().parents[1] / "model_analysis/examples/su2_tensor.json"
        code, out, err = cli("tensors", "--input", example)
        self.assertEqual((code, err), (0, ""))
        self.assertTrue(json.loads(out))

    def test_schema_one_only_translates_fields_and_reports_scope(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder, "fields.json")
            path.write_text(json.dumps({"fields": [{"id": "S", "spin": "scalar", "su2": 1, "y": 0}],
                                        "metadata": {"task": "derive"}}), encoding="utf-8")
            code, out, err = cli("analyze", "--model", path, "--output-dir", folder)
            self.assertEqual((code, err), (0, ""))
            files = json.loads(out)
            report = json.loads(Path(files["report_json"]).read_text(encoding="utf-8"))
            self.assertIs(report["scope"]["phenomenology_enabled"], False)
            self.assertIs(report["scope"]["external_task_fallback"], False)
            self.assertNotIn("model_agent", report["scope"]["physics"])
            self.assertEqual(report["structured_input"]["metadata"]["task"], "derive")
            self.assertEqual(report["structured_input"]["schema"], 2)
            self.assertTrue(report["interactions"]["operators"])
            self.assertNotIn("field_majorana", report)
            html = Path(files["report_html"]).read_text(encoding="utf-8")
            self.assertIn('<html lang="en">', html)
            self.assertIn("This report covers model structure only.", html)
