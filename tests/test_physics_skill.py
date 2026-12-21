"""Exercise the standalone Codex skill outside its source tree, with no PYTHONPATH."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
import zipfile

from tools.package_physics_skill import build


class SkillTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        folder = TemporaryDirectory()
        cls.addClassCleanup(folder.cleanup)
        cls.work = Path(folder.name)
        archive = cls.work / "skill.zip"
        build(archive)
        with zipfile.ZipFile(archive) as packaged:
            cls.names = set(packaged.namelist())
            packaged.extractall(cls.work / "isolated package")
        cls.home = cls.work / "isolated package" / "physics-research"
        cls.script = cls.home / "scripts" / "physics.py"
        cls.suite = cls.script.parent / "suite"

    def launch(self, *args, wire=b"", expected=0):
        result = subprocess.run([sys.executable, "-I", "-B", "-X", "utf8", str(self.script), *args],
                                cwd=self.work, input=wire, capture_output=True, timeout=60)
        self.assertEqual(result.returncode, expected, (result.stderr or result.stdout).decode("utf8", "replace"))
        return result.stdout.decode("utf8")

    def test_clean_layout_dependencies_and_catalog(self):
        self.assertIn("physics-research/SKILL.md", self.names)
        self.assertIn("physics-research/agents/openai.yaml", self.names)
        self.assertTrue(all(name.startswith("physics-research/") for name in self.names))
        for path in self.names:
            self.assertFalse({"..", ".codex", "_build", "runs", "__pycache__"} & set(Path(path).parts))
            self.assertNotIn(Path(path).suffix, (".dll", ".exe", ".pyc"))
        doc = json.loads(self.launch("doctor"))
        self.assertEqual(Path(doc["suite"]), self.suite)
        self.assertEqual(doc["missing"], [])
        self.assertEqual(len(doc["report_tools"]), 8)
        self.assertEqual((doc["tasks"], doc["examples"]), (33, 18))
        self.assertFalse(any("BundledFiniteGroups.json" in path or "/dependencies/" in path
                             for path in self.names))
        for name in ("requirements.txt", "LICENSING.md", "THIRD_PARTY.md", "physics_core/data/StandardModel.json"):
            self.assertTrue((self.suite / name).is_file())
        from physics_dispatch.release import VERSION, code_digest
        self.assertEqual(doc["environment"]["distribution"], VERSION)
        self.assertEqual(doc["environment"]["code_sha256"], code_digest())

    def test_bundled_operator_examples(self):
        example = json.loads(self.launch("example", "sm-evidence"))
        self.assertEqual(example["inputs"]["config"]["currents"]["target"], ["uc", "dc", "dc"] * 2)
        for model in ("ma", "st"):
            for analysis in ("symmetry", "spurion"):
                path = self.suite / "model_analysis/examples" / f"{model}_{analysis}_config.json"
                with self.subTest(config=path.name):
                    self.assertEqual(json.loads(path.read_bytes())["targets"], [
                        {"id": "scalar_sextic", "factors": ["~eta", "~eta", "Phi", "Phi", "~Phi", "Phi"]}
                    ])

    def test_plan_report_and_verify_in_callers_workspace(self):
        table = self.suite / "model_analysis/examples/sm_fields.json"
        plan = json.loads(self.launch("report", "--model", str(table), "--plan-only"))
        self.assertEqual(plan["usage"]["runs"], 0)
        self.assertIn("anomalies", plan["open_tasks"])
        settings = dict(model=json.loads(table.read_bytes()), tasks=["gauge"], require_interpretation=True,
                        actions=[dict(task="gauge"), dict(note=dict(kind="interpretation", evidence=["E1"],
                                 zh="规范系数仅计算到一圈。", en="Gauge coefficients are evaluated at one loop."))])
        (self.work / "config.json").write_text(json.dumps(settings), encoding="utf8")
        result = json.loads(self.launch("report", "--inputs", "config.json", "--out", "new output"))
        self.assertEqual(result["research_status"], "completed")
        self.assertTrue((self.work / "new output/report.html").is_file())
        self.assertEqual(json.loads(self.launch("report-verify", "new output"))["report_id"], result["report_id"])
        env_file = self.work / "new output/environment.json"
        manifest = json.loads(env_file.read_bytes())
        self.assertEqual(manifest["report_id"], result["report_id"])
        self.assertIn("numpy", manifest["environment"]["dependencies"])
        manifest["environment"]["python"] = "changed"
        env_file.write_text(json.dumps(manifest), encoding="utf8")
        self.launch("report-verify", "new output", expected=2)
        self.launch("report", "--inputs", "config.json", "--out", "new output", expected=2)
        symbolic = json.loads(self.launch("run", "real-solve", "--example", "real-system"))
        self.assertEqual(symbolic["status"], "complete")

    def test_mcp_report_transport(self):
        snippet = self.launch("mcp-config")
        self.assertIn("[mcp_servers.physics]", snippet)
        args = json.loads(next(line[7:] for line in snippet.splitlines() if line.startswith("args = ")))
        self.assertEqual(args[-3:], [str(self.script), "mcp", "--report"])
        calls = [dict(id=1, method="initialize", params={"protocolVersion": "2025-06-18"}),
                 dict(method="notifications/initialized"), dict(id=2, method="tools/list"),
                 dict(id=3, method="tools/call", params=dict(name="physics_report_plan", arguments={})) ]
        wire = b"".join(json.dumps(dict(jsonrpc="2.0", **c)).encode() + b"\n" for c in calls)
        reply = subprocess.run([sys.executable, *args], input=wire, cwd=self.work, capture_output=True, timeout=30)
        self.assertEqual(reply.returncode, 0, reply.stderr)
        records = {row["id"]: row["result"] for row in map(json.loads, reply.stdout.splitlines())}
        self.assertEqual(len(records[2]["tools"]), 8)
        self.assertEqual(records[3]["structuredContent"]["missing"], ["model"])
