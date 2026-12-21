"""Independent checks of the Spin x Z_n invariants and product backgrounds."""
import cmath
from contextlib import redirect_stderr, redirect_stdout
from fractions import Fraction
from io import StringIO
import json
from math import pi
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import unittest
from unittest.mock import patch

from physics_core import Model, native, read_model_document
from quantum_analysis import analyze_anomalies, analyze_discrete
from quantum_analysis.__main__ import main


EXAMPLES = Path(__file__).resolve().parents[1] / "quantum_analysis" / "examples"


def example(name):
    return read_model_document(EXAMPLES / f"{name}.json")


def cyclic(n, *charges):
    return {"groups": [{"id": "Z", "kind": "cyclic", "order": n, "role": "gauge"}],
            "fields": [{"id": f"f{i}", "spin": "weyl", "representations": {"Z": s}}
                       for i, s in enumerate(charges)]}


def check(report, kind, *factors):
    return next(row for row in report["checks"]
                if row["kind"] == kind and (not factors or row["factors"] == list(factors)))


class DiscreteTests(unittest.TestCase):
    def setUp(self):
        mode = patch.object(native, "_mode", "python")
        mode.start()
        self.addCleanup(mode.stop)

    def test_pure_spin_invariants_and_charges_mod_n(self):
        # A single unit charge, using the two Spin x Z_n invariants.
        for n, cubic, linear in [(1, "0", "0"), (2, "0", "0"), (3, "1/9", "2/3"),
                                  (4, "1/4", "1/2"), (5, "2/5", "2/5"), (6, "5/9", "1/3")]:
            with self.subTest(n=n):
                r = analyze_discrete(cyclic(n, 1), "Z")
                self.assertEqual([x["phase_turns"] for x in r["checks"]], [cubic, linear])
                self.assertEqual(r["checks"], analyze_discrete(cyclic(n, 1 - 3*n), "Z")["checks"])
                self.assertTrue(r["complete"])
                self.assertEqual(analyze_discrete(cyclic(n, 1, -1), "Z")["status"], "passed")

    def test_cubic_and_gravitational_obstructions_can_differ(self):
        result = analyze_discrete(example("spin_z3_triplet"), "Z3")
        cube = check(result, "Zn_cubic")
        self.assertEqual((cube["numerator"], cube["modulus"], cube["value"]), ("60", 18, "6"))
        self.assertEqual(check(result, "gravity2_Zn")["value"], "0")
        self.assertEqual(result["status"], "failed")
        self.assertEqual(analyze_discrete(cyclic(3, *([1]*9)), "Z")["status"], "passed")
        other = analyze_discrete(cyclic(5, 1, 1, 2), "Z")
        self.assertEqual(check(other, "Zn_cubic")["value"], "0")
        self.assertEqual(check(other, "gravity2_Zn")["value"], "3")

    def test_single_factor_check_does_not_change_general_anomaly_scope(self):
        m = Model.from_document(example("spin_z3"))
        r = analyze_discrete(m, "Z3")
        self.assertEqual(r["model_id"], m.model_id)
        self.assertEqual(r["source_model_sha256"], m.source_model_sha256)
        self.assertEqual((r["status"], len(r["checks"])), ("passed", 5))
        self.assertEqual([x["s"] for x in r["fermions"]], [1, 2])
        self.assertEqual([x["Q"] for x in r["fermions"]], [{"Y": 1}, {"Y": -1}])
        self.assertEqual([x["value"] for x in check(r, "G2_Zn")["contributions"]], ["1", "2"])
        standard = analyze_anomalies(m)
        self.assertEqual(standard["status"], "partial")
        self.assertEqual(standard["scope"]["discrete_anomalies"], "not_tested")
        self.assertIn("discrete --factor", standard["diagnostics"][0])

    def test_right_handed_global_and_scalar(self):
        m = cyclic(7, 2, 2)
        m["groups"][0]["role"] = "global"
        m["fields"][1]["spin"] = "right_weyl"
        m["fields"].append({"id": "H", "spin": "scalar", "representations": {"Z": 1}})
        r = analyze_discrete(m, "Z")
        self.assertEqual(r["role"], "global")
        self.assertEqual(r["status"], "passed")
        self.assertEqual([f["sign"] for f in r["fermions"]], [1, -1])
        self.assertEqual(check(r, "Zn_cubic")["numerator"], "0")

    def test_su5_instanton_includes_flavours_and_other_factor(self):
        m = cyclic(5, 2)
        m["groups"].extend([{"id": "G", "kind": "lie", "family": "A", "rank": 4},
                            {"id": "H", "kind": "lie", "family": "A", "rank": 1, "role": "global"}])
        m["fields"][0]["representations"].update(G=[0, 1, 0, 0], H=[1])
        m["fields"][0]["flavours"] = 2
        r = analyze_discrete(m, "Z")
        # The 10 of SU(5) has 2T=3. There are two flavours and two spectator components.
        self.assertEqual(r["fermions"][0]["copies"], 40)
        self.assertEqual(len(r["checks"]), 3)
        self.assertEqual(check(r, "G2_Zn", "G", "Z")["numerator"], "24")
        self.assertEqual(check(r, "G2_Zn")["value"], "4")
        self.assertEqual(check(r, "Zn_cubic")["value"], "0")

    def test_independent_abelian_units_and_cross_term(self):
        m = cyclic(5, 3)
        m["groups"].extend([{"id": "A", "kind": "u1", "charge_unit": "1/6"},
                            {"id": "B", "kind": "u1", "charge_unit": "2/3"}])
        m["fields"][0]["representations"].update(A="1/3", B="-2/3")
        r = analyze_discrete(m, "Z")
        self.assertEqual(r["fermions"][0]["Q"], {"A": 2, "B": -1})
        self.assertEqual([x["value"] for x in r["checks"] if x["kind"] == "U1_U1_Zn"], ["2", "4", "3"])
        self.assertEqual(check(r, "U1_U1_Zn", "A", "B", "Z")["numerator"], "-6")
        self.assertEqual(check(r, "U1_Zn2", "B", "Z")["value"], "4")
        del m["groups"][1]["charge_unit"]
        inferred = analyze_discrete(m, "Z")
        self.assertEqual(inferred["scope"]["u1_charge_units"]["A"], "1/3")
        self.assertEqual(inferred["fermions"][0]["Q"]["A"], 1)

    def test_z2_mixed_lens_phase_survives_linear_flux_check(self):
        r = analyze_discrete(example("spin_z2_flux"), "Z2")
        self.assertEqual([(x["kind"], x["phase_turns"]) for x in r["checks"] if x["value"] != "0"],
                         [("U1_Zn2", "1/2")])
        self.assertEqual(r["status"], "failed")

    def test_lens_space_relative_eta_against_direct_root_sum(self):
        # Independent finite root-of-unity calculation for both even and odd orders.
        for n in range(2, 14):
            roots = [cmath.exp(2j*pi*k/n) for k in range(1, n)]
            for s in range(n):
                with self.subTest(n=n, s=s):
                    m = cyclic(n, s)
                    m["groups"].append({"id": "Q", "kind": "u1", "charge_unit": 1})
                    m["fields"][0]["representations"]["Q"] = 1
                    phase = check(analyze_discrete(m, "Z"), "U1_Zn2")["phase_turns"]
                    eta = sum((t**s - 1)*t / (1-t)**2 for t in roots) / n
                    self.assertAlmostEqual(eta.imag, 0.0, places=11)
                    self.assertAlmostEqual(cmath.exp(2j*pi*eta),
                                           cmath.exp(2j*pi*float(Fraction(phase))), places=10)

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_unsupported_finite_or_joint_factors(self):
        m = cyclic(3, 1, -1)
        m["groups"].append({"id": "A4", "kind": "finite", "order": 12, "catalog_id": 3})
        unsupported = analyze_discrete(m, "A4")
        self.assertEqual((unsupported["status"], unsupported["checks"]), ("partial", []))
        self.assertEqual(analyze_discrete(m, "Z")["status"], "partial")
        m["fields"].pop()
        obstructed = analyze_discrete(m, "Z")
        self.assertFalse(obstructed["complete"])
        self.assertEqual(obstructed["status"], "failed")

    def test_quotient_bundles(self):
        for form in ({"global_form": "SO(3)"}, {"center_quotient_order": 2}):
            m = cyclic(3, 1, -1)
            m["groups"].append({"id": "G", "kind": "lie", "family": "A", "rank": 1, **form})
            for f in m["fields"]:
                f["representations"]["G"] = [2]
            r = analyze_discrete(m, "Z")
            self.assertEqual((r["status"], r["complete"]), ("partial", False))
            self.assertEqual(check(r, "G2_Zn")["value"], "0")
            self.assertIn("liftable", r["diagnostics"][0])

    def test_unsupported_spin_is_unknown_and_wrong_factor_is_rejected(self):
        m = cyclic(3, 1)
        m["fields"][0].pop("spin")
        m["fields"][0].update(lorentz=["1", "1/2"], canonical_dimension="3/2")
        report = analyze_discrete(m, "Z")
        self.assertEqual(report["status"], "partial")
        for row in report["checks"]:
            self.assertIsNone(row["value"])
            self.assertIsNone(row["phase_turns"])
        for factor in (None, "unknown", "Y"):
            with self.assertRaises(ValueError):
                analyze_discrete(example("spin_z3"), factor)

    def test_discrete_cli_reads_a_verified_report_and_outputs_markdown(self):
        with TemporaryDirectory() as tmp:
            def run(*args):
                out, err = StringIO(), StringIO()
                with redirect_stdout(out), redirect_stderr(err):
                    code = main(["--backend", "python", "discrete", "--factor", "Z3",
                                 "--output-dir", tmp, *map(str, args)])
                self.assertEqual(code, 0, err.getvalue())
                return json.loads(out.getvalue())

            a = run("--model", EXAMPLES / "spin_z3.json")
            b = run("--report", a["report_json"])
            self.assertEqual(a["model_id"], b["model_id"])
            self.assertEqual((b["task"], b["status"]), ("discrete", "passed"))
            r = read_model_document(b["report_json"])
            self.assertTrue(r["input_report"]["model_id_verified"])
            self.assertEqual(r["checks"], read_model_document(a["report_json"])["checks"])
            md = Path(b["report_markdown"]).read_text(encoding="utf-8")
            for term in ("模数", "相位", "必要条件", "电荷单位", "1808.02881", "1808.00009"):
                self.assertIn(term, md)


if __name__ == "__main__":
    unittest.main()
