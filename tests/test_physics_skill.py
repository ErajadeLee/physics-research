# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exercise the standalone Codex skill outside its source tree, with no PYTHONPATH."""
import json
import os
from pathlib import Path
import shutil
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
        # Match the launcher's canonical path on macOS (/private/var) and Windows (8.3 aliases).
        cls.work = Path(folder.name).resolve()
        archive = cls.work / "skill.zip"
        build(archive)
        with zipfile.ZipFile(archive) as packaged:
            cls.names = set(packaged.namelist())
            packaged.extractall(cls.work / "isolated package")
        cls.home = cls.work / "isolated package" / "physics-research"
        cls.script = cls.home / "scripts" / "physics.py"
        cls.suite = cls.script.parent / "suite"

    def launch(self, *args, wire=b"", expected=0, catalog=""):
        result = subprocess.run([sys.executable, "-I", "-B", "-X", "utf8", str(self.script), *args],
                                cwd=self.work, input=wire, capture_output=True, timeout=60,
                                env={**os.environ, "PHYSICS_FINITE_GROUPS": str(catalog)})
        self.assertEqual(result.returncode, expected, (result.stderr or result.stdout).decode("utf8", "replace"))
        return result.stdout.decode("utf8")

    def test_clean_layout_dependencies_and_catalog(self):
        self.assertIn("physics-research/README.md", self.names)
        self.assertIn("physics-research/SKILL.md", self.names)
        self.assertIn("physics-research/agents/openai.yaml", self.names)
        self.assertTrue(all(name.startswith("physics-research/") for name in self.names))
        for path in self.names:
            self.assertFalse({"..", ".codex", "_build", "runs", "__pycache__"} & set(Path(path).parts))
            self.assertNotIn(Path(path).suffix, (".dll", ".exe", ".pyc"))
        doc = json.loads(self.launch("doctor"))
        self.assertEqual(Path(doc["suite"]), self.suite)
        self.assertEqual(doc["missing"], [])
        self.assertEqual(doc["status"], "ready")
        self.assertEqual(doc["dependency_sources"], {"numpy": "host", "sympy": "bundled", "mpmath": "bundled"})
        for name, version in (("sympy", "1.14.0"), ("mpmath", "1.3.0")):
            self.assertEqual(doc["versions"][name], version)
            self.assertEqual(doc["environment"]["dependencies"][name], version)
        self.assertEqual(len(doc["report_tools"]), 8)
        self.assertEqual((doc["tasks"], doc["examples"]), (33, 18))
        self.assertFalse(any("/dependencies/" in path for path in self.names))
        self.assertEqual((doc["finite_catalog"], doc["finite_catalog_source"], doc["finite_group_count"]),
                         ("verified", "bundled", 312))
        from tools.package_physics_skill import CATALOG
        self.assertEqual([n for n in self.names if n.endswith("BundledFiniteGroups.json")],
                         ["physics-research/scripts/suite/" + CATALOG])
        for name in ("requirements.txt", "physics_core/data/StandardModel.json"):
            self.assertTrue((self.suite / name).is_file())
        from physics_dispatch.release import VERSION, code_digest
        self.assertEqual(doc["environment"]["distribution"], VERSION)
        self.assertEqual(doc["environment"]["code_sha256"], code_digest())

    def test_skill_vendor_integrity(self):
        from tools.skill_vendor import VENDOR, verify_vendor
        prefix = "physics-research/" + VENDOR
        with zipfile.ZipFile(self.work / "skill.zip") as z:
            entries = {n[len(prefix):]: z.read(n) for n in self.names if n.startswith(prefix)}
        verify_vendor(entries)
        self.assertIn("sympy-1.14.0.dist-info/licenses/AUTHORS", entries)
        self.assertIn("sympy/parsing/latex/LICENSE.txt", entries)
        self.assertIn("mpmath-1.3.0.dist-info/LICENSE", entries)
        self.assertFalse(any(name.startswith("numpy") for name in entries))
        with self.assertRaisesRegex(ValueError, "Unexpected bundled sympy"):
            verify_vendor({**entries, "sympy/__init__.py": b"changed"})
        with self.assertRaisesRegex(ValueError, "Unexpected vendor entry"):
            verify_vendor({**entries, "other.py": b""})
        del entries["mpmath-1.3.0.dist-info/LICENSE"]
        with self.assertRaisesRegex(ValueError, "Missing bundled mpmath notices"):
            verify_vendor(entries)

    def test_incomplete_zip_cannot_fall_back_to_installed_sympy(self):
        original = self.script.parent / "vendor/sympy/__init__.py"
        moved = original.with_suffix(".held")
        original.rename(moved)
        try:
            result = subprocess.run([sys.executable, "-I", "-B", str(self.script), "doctor"],
                                    cwd=self.work, capture_output=True, timeout=60)
            self.assertEqual(result.returncode, 2)
            self.assertIn("Missing bundled sympy", json.loads(result.stderr)["message"])
        finally:
            moved.rename(original)

    def platform_launch(self, scripts, action, env):
        if os.name == "nt":
            shell = shutil.which("pwsh.exe") or "powershell.exe"
            command = [shell, "-NoProfile", "-NonInteractive", "-File", str(scripts / "physics.ps1")]
        else:
            command = ["sh", str(scripts / "physics.sh")]
        result = subprocess.run([*command, action], cwd=self.work, input=b"", capture_output=True,
                                timeout=60, env=env)
        if os.name == "nt" and (b"PSSecurityException" in result.stderr
                                or b"FullyQualifiedErrorId : UnauthorizedAccess" in result.stderr):
            self.skipTest("Local PowerShell policy blocks running scripts")
        return result

    def test_platform_launcher(self):
        scripts = self.script.parent
        self.assertTrue((scripts / "physics.ps1").is_file())
        self.assertTrue((scripts / "physics.sh").is_file())
        env = {**os.environ, "PHYSICS_PYTHON": sys.executable, "PHYSICS_FINITE_GROUPS": ""}
        result = self.platform_launch(scripts, "doctor", env)
        self.assertEqual(result.returncode, 0, result.stderr)
        doc = json.loads(result.stdout)
        self.assertEqual(doc["dependency_sources"]["sympy"], "bundled")
        self.assertEqual(doc["status"], "ready")

    def test_automatic_interpreter_selection(self):
        import venv

        # Isolate a Codex-like runtime. Only the version probe runs against these stubs.
        home = self.work / "test home"
        runtime = home / ".cache/codex-runtimes/codex-primary-runtime/dependencies/python"
        prefix = runtime.parent if os.name == "nt" else runtime
        venv.EnvBuilder(with_pip=False, symlinks=os.name != "nt").create(prefix)
        if os.name == "nt":
            runtime.mkdir()
            python = runtime / "python.exe"
            shutil.copyfile(prefix / "Scripts/python.exe", python)
        else:
            python = runtime / "bin/python3"
        site = Path(subprocess.check_output([str(python), "-I", "-B", "-X", "utf8", "-c",
                                            "import sysconfig; print(sysconfig.get_path('purelib'))"],
                                           timeout=30).decode("utf8").strip()).resolve()
        self.assertTrue(site.is_relative_to(home))
        (site / "numpy.py").write_text("__version__ = '1.24.0'\n", encoding="utf8")
        source = Path(__file__).resolve().parents[1] / "skills/physics-research/scripts"
        env = {**os.environ, "HOME": str(home), "USERPROFILE": str(home), "PHYSICS_PYTHON": "",
               "VIRTUAL_ENV": str(prefix), "PATH": str(Path(sys.executable).parent) + os.pathsep + os.environ["PATH"]}

        def selected(scripts):
            result = self.platform_launch(scripts, "mcp-config", env)
            self.assertEqual(result.returncode, 0, result.stderr)
            command = next(line for line in result.stdout.decode("utf8").splitlines() if line.startswith("command = "))
            return Path(json.loads(command.removeprefix("command = "))).parent

        self.assertEqual(selected(self.script.parent), python.parent)
        self.assertTrue(selected(source).samefile(Path(sys.executable).parent))
        env["PHYSICS_PYTHON"] = str(python)
        failure = self.platform_launch(source, "mcp-config", env)
        self.assertEqual(failure.returncode, 2)
        for name in (b"PHYSICS_PYTHON", b"SymPy", b"mpmath"):
            self.assertIn(name, failure.stderr)
        env["PHYSICS_PYTHON"] = str(sys.executable)
        self.assertTrue(selected(self.script.parent).samefile(Path(sys.executable).parent))
        env.update(PHYSICS_PYTHON="", VIRTUAL_ENV=sys.prefix)
        for package, version in (("sympy", "1.14.0"), ("mpmath", "1.3.0")):
            (site / (package + ".py")).write_text(f"__version__ = '{version}'\n", encoding="utf8")
        self.assertTrue(selected(source).samefile(Path(sys.executable).parent))

    def test_catalog_integrity_and_override(self):
        from tools.check_release import safe
        from tools.package_physics_skill import CATALOG
        bundled = self.suite / CATALOG
        data = bundled.read_bytes()
        safe(CATALOG, data)
        with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
            safe(CATALOG, data + b" ")
        with self.assertRaisesRegex(ValueError, "Duplicate catalog"):
            safe("examples/copy.json", data)
        alternate = self.work / "reference.json"
        alternate.write_bytes(data)
        doc = json.loads(self.launch("doctor", catalog=alternate))
        self.assertEqual((doc["finite_catalog_source"], doc["finite_group_count"]), ("environment", 312))
        alternate.write_bytes(b"{}")
        doc = json.loads(self.launch("doctor", catalog=alternate, expected=1))
        self.assertEqual(doc["status"], "invalid_catalog")
        self.assertIn("SHA-256 mismatch", doc["finite_catalog_error"])

    def test_distribution_documents(self):
        root = Path(__file__).resolve().parents[1]
        for name in ("LICENSE", "NOTICE", "LICENSING.md", "THIRD_PARTY.md", "CITATION.cff",
                     "LicenseRef-UVBuilder-Snapshot.txt"):
            with self.subTest(name=name):
                self.assertEqual((self.suite / name).read_text(encoding="utf8"),
                                 (root / name).read_text(encoding="utf8"))
        self.assertIn("Copyright 2026 Shi-Yu Li", (self.suite / "NOTICE").read_text(encoding="utf8"))

    def test_packaged_quickstart_uses_english_by_default(self):
        example = self.suite / "examples" / "sm-check.json"
        plan = json.loads(self.launch("report", "--inputs", str(example), "--plan-only"))
        self.assertEqual(plan["usage"]["runs"], 0)
        self.assertEqual([a["task"] for a in plan["planned_actions"]], ["anomalies", "gauge"])
        result = json.loads(self.launch("report", "--inputs", str(example), "--out", "quickstart"))
        self.assertEqual(result["status"], "complete")
        for view in ("report.html", "report.md"):
            text = (self.work / "quickstart" / view).read_text(encoding="utf8")
            self.assertIn("Physics research report", text)
            self.assertNotRegex(text, r"[\u4e00-\u9fff]")

    def test_wheel_licensing_checks(self):
        from tools.check_release import VERSION, inspect

        info = f"physics_research_suite-{VERSION}.dist-info/"
        root = Path(__file__).resolve().parents[1]
        names = ("LICENSE", "NOTICE", "LICENSING.md", "THIRD_PARTY.md", "LicenseRef-UVBuilder-Snapshot.txt")
        expected = {info + "licenses/" + name: root / name for name in names}
        headers = ("Name: physics-research-suite\nRequires-Python: >=3.10\n"
                   f"Version: {VERSION}\nAuthor: Shi-Yu Li\n"
                   "License-Expression: Apache-2.0 AND LicenseRef-UVBuilder-Snapshot\n"
                   "Requires-Dist: numpy<3,>=1.24\nRequires-Dist: sympy<1.15,>=1.13\nRequires-Dist: mpmath<1.4,>=1.3\n"
                   + "".join(f"License-File: {name}\n" for name in names))
        readme = (root / "README.md").read_text(encoding="utf8")
        archive = self.work / "metadata-test.whl"

        def check(metadata, change_notice=False, description=readme):
            with zipfile.ZipFile(archive, "w") as z:
                z.writestr(info + "METADATA", metadata + "\n" + description)
                for path, source in expected.items():
                    data = b"changed" if change_notice and source.name == "NOTICE" else source.read_bytes()
                    z.writestr(path, data)
            inspect(archive, expected, info)

        check(headers)
        for item in headers.splitlines():
            with self.subTest(item=item), self.assertRaises(ValueError):
                check(headers.replace(item + "\n", ""))
        with self.assertRaisesRegex(ValueError, "License-Expression"):
            check(headers.replace(" AND LicenseRef-UVBuilder-Snapshot", ""))
        with self.assertRaisesRegex(ValueError, "License-File"):
            check(headers + "License-File: NOTICE\n")
        with self.assertRaisesRegex(ValueError, "Wheel description"):
            check(headers, description="old description")
        with self.assertRaisesRegex(ValueError, "Stale archive entry"):
            check(headers, change_notice=True)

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
