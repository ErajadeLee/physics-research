# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Keep the README's worked example and distributed preview reproducible."""
import json
from pathlib import Path
import tempfile
import unittest

from physics_dispatch.reporting.bundle import run_local, verify_directory


class ReleaseExampleTest(unittest.TestCase):
    def test_eta_study_matches_the_published_preview(self):
        examples = Path(__file__).resolve().parents[1] / "examples"
        contract = json.loads((examples / "eta-study.json").read_bytes())
        plan = run_local(contract, plan_only=True)
        self.assertEqual(plan["usage"]["runs"], 0)
        self.assertEqual([row["task"] for row in plan["planned_actions"]], ["gauge"])
        self.assertEqual(plan["contract"]["scope_mode"], "strict")
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp) / "eta"
            self.assertEqual(run_local(contract, directory=dest)["status"], "complete")
            self.assertEqual(verify_directory(dest)["status"], "complete")
            receipt = json.loads((dest / "evidence/E1.json").read_bytes())
            self.assertEqual(receipt["summary"]["coefficients"], {"color": "-7", "weak": "-3", "Y": "7"})
            self.assertEqual((dest / "report.md").read_text(encoding="utf8"),
                             (examples / "eta-report.md").read_text(encoding="utf8"))
