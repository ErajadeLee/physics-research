# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Check the documented field-table example offline. Prompt interpretation is assessed manually."""
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
import json
from pathlib import Path
import re
from tempfile import TemporaryDirectory
import unittest

from physics_core import Model
from physics_dispatch import invoke
from physics_dispatch.__main__ import main


GUIDE = Path(__file__).resolve().parents[1] / "skills" / "physics-research" / "README.md"


class SkillFieldPromptTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        text = GUIDE.read_text(encoding="utf8")
        examples = re.findall(r"^```json\n(.*?)\n```$", text, re.M | re.S)
        cls.table, cls.inputs = map(json.loads, examples[:2])

    def test_eta_prompt_matches_normalized_fields(self):
        self.assertEqual(self.inputs, {"model": self.table})
        self.assertTrue(self.table["include_sm"])
        self.assertEqual(len(self.table["fields"]), 1)
        model = Model(self.table).to_document()
        groups = model["groups"]
        self.assertEqual([g["id"] for g in groups], ["color", "weak", "Y", "Z2"])
        self.assertEqual((groups[-1]["role"], groups[-1]["order"]), ("global", 2))
        fields = {f["id"]: f for f in model["fields"]}
        eta = fields.pop("eta")
        self.assertEqual(eta["representations"], {"color": [0, 0], "weak": [1], "Y": "1/2", "Z2": 1})
        self.assertEqual((eta["lorentz"], eta["reality"], eta["flavours"]), (["0", "0"], "complex", 1))
        self.assertEqual(set(fields), {"Phi", "L", "ec", "Q", "uc", "dc"})
        for name, field in fields.items():
            self.assertEqual(field["representations"]["Z2"], 0)
            if name != "Phi":
                self.assertEqual((field["lorentz"], field["flavours"]), (["1/2", "0"], 3))

    def test_readme_commands_use_the_right_json_shape(self):
        def cli(*args):
            out, err = StringIO(), StringIO()
            with redirect_stdout(out), redirect_stderr(err):
                code = main(list(args))
            self.assertEqual(code, 0, err.getvalue())
            return json.loads(out.getvalue())

        with TemporaryDirectory() as directory:
            raw = Path(directory) / "fields.json"
            task = Path(directory) / "gauge.json"
            raw.write_text(json.dumps(self.table), encoding="utf8")
            task.write_text(json.dumps(self.inputs), encoding="utf8")
            preview = cli("report", "--model", str(raw), "--plan-only")
            self.assertEqual(preview["usage"]["runs"], 0)
            inspected = cli("run", "inspect", "--inputs", str(task))
            self.assertEqual(inspected["summary"]["model"], Model(self.table).to_document())
            plan = cli("plan", "gauge", "--inputs", str(task))
            self.assertEqual(plan["status"], "ready")
            result = cli("run", "gauge", "--inputs", str(task))
            self.assertEqual(result["status"], "complete")
            self.assertEqual(result["input_id"], plan["input_id"])
            self.assertEqual(result["summary"]["model_id"], preview["contract"]["model_id"])
            self.assertEqual(result["summary"]["coefficients"], {"color": "-7", "weak": "-3", "Y": "7"})

    def test_gauge_coefficients_cannot_identify_the_model(self):
        eta = self.table["fields"][0]
        changes = {
            "sign": [dict(eta, y="-1/2")],
            "parity": [dict(eta, z2=0)],
            "extra singlet": [eta, {"id": "S", "spin": "scalar", "su2": 1, "y": 0}],
        }
        reference = Model(self.table)
        for change, fields in changes.items():
            with self.subTest(change=change):
                table = dict(self.table, fields=fields, symmetries={"discrete": ["Z2"]})
                candidate = Model(table)
                self.assertNotEqual(candidate.model_id, reference.model_id)
                result = invoke("physics_run", {"task": "gauge", "inputs": {"model": table}})
                self.assertEqual(result["summary"]["coefficients"], {"color": "-7", "weak": "-3", "Y": "7"})

    def test_legacy_parity_uses_integer_charges(self):
        eta = self.table["fields"][0]
        with self.assertRaisesRegex(ValueError, "Z2 parity"):
            Model(dict(self.table, fields=[dict(eta, z2=-1)]))
