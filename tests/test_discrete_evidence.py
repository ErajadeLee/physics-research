# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Keep discrete counterexamples visible without promoting incomplete coverage."""
from contextlib import redirect_stdout
from io import StringIO
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from physics_core import read_model_document, source_digest
from physics_dispatch import invoke
from physics_dispatch.reporting import ReportSession, validate_report
from physics_dispatch.reporting.bundle import verify_directory
from physics_dispatch.reporting.evidence import evaluate
from physics_dispatch.reporting.validation import assemble
from quantum_analysis.__main__ import main
from quantum_analysis.evidence import analyze_evidence


EXAMPLES = Path(__file__).resolve().parents[1] / "quantum_analysis" / "examples"


def example(stem):
    return read_model_document(EXAMPLES / (stem + ".json"))


def run(model, factors, detail="full"):
    return invoke("physics_run", dict(task="evidence", detail=detail,
                                      inputs=dict(model=model, config={"discrete": factors})))


def session():
    return ReportSession(example("spin_z3_triplet"), tasks=["evidence"],
                         inputs={"evidence": {"config": {"discrete": ["Z3"]}}})


class DiscreteEvidenceTests(unittest.TestCase):
    def check_triplet(self, result):
        self.assertEqual((result["status"], result["complete"]), ("partial", False))
        self.assertEqual(result["discrete_status"], {"Z3": "failed"})
        self.assertEqual(result["discrete_channel_count"], 2)
        cubic, gravity = result["discrete_residues"]
        self.assertEqual(cubic, dict(factor="Z3", role="gauge", kind="Zn_cubic", factors=["Z3"],
                                     numerator="60", value="6", modulus=18, phase_turns="1/3", status="failed"))
        self.assertEqual((gravity["kind"], gravity["value"], gravity["modulus"]), ("gravity2_Zn", "0", 3))

    def test_summary_and_complete_receipt_show_the_same_obstruction(self):
        m = example("spin_z3_triplet")
        short, full = run(m, ["Z3"], "summary"), run(m, ["Z3"])
        self.assertNotIn("reports", short)
        self.assertEqual(short["summary"], full["summary"])
        self.check_triplet(short["summary"])
        data = full["reports"]["quantum.evidence"]
        self.check_triplet(data)
        self.assertNotIn("were not tested for", json.dumps(full))
        self.assertTrue(data["discrete"]["Z3"]["complete"])
        self.assertEqual(data["discrete"]["Z3"]["checks"][0]["value"], "6")

    def test_report_records_a_refutation_and_keeps_coverage_open(self):
        s = session()
        self.check_triplet(s.invoke("physics_run", {"task": "evidence", "inputs": {}})["summary"])
        finding = s.generate()["findings"][0]
        self.assertEqual((finding["execution"], finding["verdict"]), ("partial", "refuted"))
        self.assertIn("evidence", s.validate()["open_tasks"])
        with TemporaryDirectory() as tmp:
            for language in ("en", "zh", "both"):
                root = Path(tmp) / language
                s.export(root, language=language)
                self.assertEqual(verify_directory(root)["issues"], [])
                for name in ("report.md", "report.html"):
                    text = (root / name).read_text(encoding="utf-8")
                    for token in ("Zn_cubic (Z3)", "mod 18", "1/3", "failed", "refuted"):
                        self.assertIn(token, text)
                    self.assertNotIn("were not tested for", text)

    def test_standalone_cli_summary_and_markdown(self):
        with TemporaryDirectory() as tmp:
            cfg = Path(tmp) / "config.json"
            cfg.write_text(json.dumps({"discrete": ["Z3"]}), encoding="utf-8")
            with redirect_stdout(StringIO()) as stream:
                code = main(["--backend", "python", "evidence", "--config", str(cfg),
                             "--model", str(EXAMPLES / "spin_z3_triplet.json"), "--output-dir", tmp])
            self.assertEqual(code, 0)
            output = json.loads(stream.getvalue())
            self.check_triplet(output)
            self.check_triplet(read_model_document(output["report_json"]))
            text = Path(output["report_markdown"]).read_text(encoding="utf-8")
            self.assertIn("Zn_cubic (Z3) | 6 mod 18 | 1/3 | failed", text)

    def test_unchecked_factors_and_passing_subtests_are_not_full_coverage(self):
        for stem, factors, expected in (("spin_z3_triplet", [], {}),
                                        ("spin_z3", ["Z3"], {"Z3": "passed"}),
                                        ("joint_z3", ["A", "B"], {"A": "partial", "B": "partial"})):
            with self.subTest(stem=stem):
                receipt = run(example(stem), factors)
                self.assertEqual(receipt["summary"]["discrete_status"], expected)
                finding = evaluate(receipt)
                self.assertEqual((finding["execution"], finding["verdict"]), ("partial", "undetermined"))
        with self.assertRaises(ValueError):
            analyze_evidence(example("joint_z3"), {"joint": ["A", "B"]})

    def test_nonzero_check_with_missing_joint_coverage_survives_abbreviation(self):
        m = example("spin_z3_triplet")
        extra = ["P" + str(i) for i in range(7)]
        m["groups"].extend(dict(kind="cyclic", role="gauge", order=2, id=g) for g in extra)
        receipt = run(m, extra + ["Z3"])
        result = receipt["summary"]
        self.assertEqual(result["discrete_channel_count"], 16)
        self.assertEqual(len(result["discrete_residues"]), 12)
        self.assertEqual(result["discrete_residues"][0]["status"], "failed")
        self.assertEqual(result["discrete_residues"][0]["value"], "6")
        self.assertFalse(receipt["reports"]["quantum.evidence"]["discrete"]["Z3"]["complete"])
        self.assertEqual(evaluate(receipt)["verdict"], "refuted")

    def test_unknown_residues_do_not_turn_into_zeros(self):
        m = example("spin_z3_triplet")
        del m["fields"][0]["spin"]
        m["fields"][0].update(lorentz=["1", "1/2"], canonical_dimension="3/2")
        receipt = run(m, ["Z3"])
        self.assertEqual(receipt["summary"]["discrete_status"], {"Z3": "partial"})
        self.assertEqual([r["value"] for r in receipt["summary"]["discrete_residues"]], [None, None])
        self.assertEqual(evaluate(receipt)["verdict"], "undetermined")

    def test_continuous_counterexample_is_preserved_despite_a_discrete_gap(self):
        m = example("witten_doublet")
        m["groups"].append(dict(kind="cyclic", role="gauge", order=2, id="P"))
        receipt = run(m, [])
        self.assertEqual(receipt["summary"]["anomaly_status"], "failed")
        finding = evaluate(receipt)
        self.assertEqual((finding["execution"], finding["verdict"]), ("partial", "refuted"))

    def test_global_symmetry_with_no_continuous_checks_has_no_positive_counterweight(self):
        m = example("spin_z3_triplet")
        m["groups"][0]["role"] = "global"
        receipt = run(m, ["Z3"])
        self.assertEqual(receipt["summary"]["discrete_residues"][0]["role"], "global")
        finding = evaluate(receipt)
        self.assertEqual((finding["execution"], finding["verdict"]), ("complete", "refuted"))
        self.assertTrue(any("Global Zn_cubic" in row["label_en"] for row in finding["observations"]))

    def test_rc6_receipt_reproduces_the_previously_exported_report(self):
        # Restore the earlier field layout and original diagnostic. This digest
        # was recorded from the same inputs before adding the residue view.
        s = session()
        s.invoke("physics_run", {"task": "evidence", "inputs": {}})
        receipt = s.receipts()["E1"]
        summary, stage = receipt["summary"], receipt["reports"]["quantum.evidence"]
        for data in (summary, stage):
            del data["discrete_residues"], data["discrete_channel_count"]
        del summary["discrete_status"]
        receipt["versions"] = dict(physics_core="0.7.0", model_analysis="0.19.0",
                                   quantum_analysis="0.7.0", physics_rge="0.3.0")
        receipt["dispatcher_version"] = "0.19.0"
        summary["version"] = stage["version"] = stage["anomalies"]["version"] = "0.7.0"
        stage["discrete"]["Z3"]["version"] = "0.7.0"
        message = ("Discrete gauge anomalies were not tested for: Z3. "
                   "Use discrete --factor ID separately for an independent cyclic factor.")
        stage["anomalies"]["diagnostics"] = [message]
        stage["diagnostics"] = summary["diagnostics"] = ["anomalies: " + message]
        receipt["trace"][0]["result_id"] = source_digest(stage)
        receipt["receipt_id"] = source_digest({k: v for k, v in receipt.items()
                                               if k not in ("receipt_id", "reports", "inputs")})
        report = assemble(s.generate()["contract"], [({"id": "E1"}, receipt)], [], "requested")
        self.assertEqual(report["report_id"], "573398ef481936287217aee89d907f233cc24901f7b50e1c16106320cfd7cd3d")
        self.assertEqual(validate_report(report, {"E1": receipt})["issues"], [])


if __name__ == "__main__":
    unittest.main()
