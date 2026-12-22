# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Independent checks of cyclic restriction, spin-charge parity and UV-to-IR matching."""
import json
from contextlib import redirect_stderr, redirect_stdout
from fractions import Fraction
from io import StringIO
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from physics_core import CyclicEmbedding, Model, read_model_document
from quantum_analysis import analyze_discrete, analyze_joint, analyze_twisted, match_discrete
from quantum_analysis.__main__ import main


EXAMPLES = Path(__file__).resolve().parents[1] / "quantum_analysis" / "examples"


def example(name):
    return read_model_document(EXAMPLES / (name+".json"))


def spectrum(orders, *assignments):
    groups = [{"id": k, "kind": "cyclic", "order": n} for k, n in orders.items()]
    fields = [{"id": "f"+str(i), "spin": "weyl", "reps": dict(zip(orders, q))}
              for i, q in enumerate(assignments)]
    return dict(groups=groups, fields=fields)


class JointTests(unittest.TestCase):
    def test_two_good_factors_but_anomalous_diagonal(self):
        r = analyze_joint(example("joint_z3"), ["A", "B"])
        self.assertEqual(r["status"], "failed")
        self.assertEqual(r["subgroups_tested"], 4)
        self.assertTrue(r["complete"] and r["enumeration_complete"])
        self.assertFalse(r["scope"]["full_classification"])
        self.assertEqual(r["failed_subgroups"], 1)
        bad, = [c for c in r["subgroups"] if c["status"] == "failed"]
        self.assertEqual(bad["generator"], {"A": 1, "B": 1})
        self.assertEqual(bad["charges"], {"u": 2, "v": 2, "w": 2})
        self.assertEqual(bad["checks"][0]["phase_turns"], "2/3")

    def test_joint_flux_mixed_obstruction_even_when_all_pure_pass(self):
        m = spectrum({"A": 2, "B": 2}, (1, 1), (1, 0), (0, 1), (0, 0))
        m["groups"].append({"id": "Q", "kind": "u1"})
        for field, q in zip(m["fields"], (1, -1, -1, 1)):
            field["reps"]["Q"] = q
        r = analyze_joint(m, ["A", "B"])
        bad, = [(row, c) for row in r["subgroups"] for c in row["checks"] if c["status"] != "passed"]
        self.assertTrue(bad[0]["diagonal"])
        self.assertEqual((bad[1]["kind"], bad[1]["phase_turns"]), ("U1_Zn2", "1/2"))

    def test_exhaustive_subgroups_and_character_projection(self):
        for orders in ((2, 4), (4, 6), (3, 5), (2, 3, 4), (2, 2, 2), (3, 3, 3)):
            with self.subTest(orders=orders):
                factors = dict(zip("ABC", orders))
                q = tuple(range(1, len(orders)+1))
                m = spectrum(factors, q, tuple(-x for x in q))
                result = analyze_joint(m, list(factors))
                self.assertEqual(result["status"], "passed")
                # Generate additive subgroups by repeated addition, independently of the unit-orbit algorithm.
                zero = tuple(0 for _ in orders)
                def orbit(g):
                    x, visit = zero, set()
                    while x not in visit:
                        visit.add(x)
                        x = tuple((a+b) % n for a,b,n in zip(x, g, orders))
                    return frozenset(visit)
                expected = {orbit(g) for g in product(*map(range, orders)) if g != zero}
                observed = []
                for row in result["subgroups"]:
                    g = tuple(row["generator"][k] for k in factors)
                    observed.append(orbit(g))
                    self.assertEqual(row["order"], len(observed[-1]))
                    phase = sum(Fraction(a*b,n) for a,b,n in zip(q,g,orders)) % 1
                    self.assertEqual(phase, Fraction(row["charges"]["f0"], row["order"]))
                self.assertEqual(set(observed), expected)
                self.assertEqual(len(observed), len(expected))

    def test_budgets_never_turn_unchecked_or_failed_into_pass(self):
        model = example("joint_z3")
        r = analyze_joint(model, ["A","B"], max_elements=8)
        self.assertFalse(r["complete"] or r["enumeration_complete"])
        self.assertEqual(r["status"], "partial")
        self.assertEqual(r["subgroups"], [])
        r = analyze_joint(model, ["A","B"], max_checks=12)
        self.assertEqual(r["status"], "partial")
        self.assertEqual(r["subgroups_tested"], 2)
        r = analyze_joint(model, ["A","B"], max_checks=18)
        self.assertEqual(r["status"], "failed")
        self.assertFalse(r["complete"])
        self.assertEqual(r["checks_used"], 18)
        for bad in ([], ["A"], ["A","A"], ["A","C"], "AB"):
            with self.assertRaises(ValueError):
                analyze_joint(model, bad)
        with self.assertRaises(ValueError):
            analyze_joint(model, ["A","B"], max_checks=True)


class TwistedTests(unittest.TestCase):
    def test_z4_distinguishes_standard_and_twisted_spin(self):
        m = example("twisted_z4")
        r = analyze_twisted(m, "R")
        self.assertEqual([c["phase_turns"] for c in r["checks"]], ["1/16","3/4"])
        self.assertTrue(r["spin_charge_verified"])
        self.assertEqual(r["status"], "failed")
        m["fields"][0]["flavours"] = 4
        self.assertEqual(analyze_discrete(m, "R")["status"], "passed")
        self.assertEqual(analyze_twisted(m, "R")["checks"][0]["phase_turns"], "1/4")
        m["fields"][0]["flavours"] = 16
        self.assertEqual(analyze_twisted(m, "R")["status"], "passed")

    def test_spin_charge_check_also_verifies_bosons(self):
        for i, charge in ((0, 0), (0, 2), (1, 3)):
            doc = example("twisted_z4")
            doc["fields"][i]["representations"]["R"] = charge
            with self.assertRaisesRegex(ValueError, "parity"):
                analyze_twisted(doc, "R")
        with self.assertRaisesRegex(ValueError, "even cyclic"):
            analyze_twisted(example("joint_z3"), "A")

    def test_spin_lifts_conjugates_and_multiplicities(self):
        for n in range(2, 20, 2):
            for charge in range(1, n, 2):
                with self.subTest(order=n, charge=charge):
                    pair = spectrum({"R":n}, (charge,), (-charge,))
                    self.assertEqual(analyze_twisted(pair, "R")["status"], "passed")
        m = spectrum({"R":4}, (1,))
        m["groups"].append({"kind":"lie","id":"color","family":"A","rank":2})
        m["fields"][0].update(chirality="right", flavours=2)
        m["fields"][0]["reps"]["color"] = [1,0]
        r = analyze_twisted(m, "R")
        self.assertEqual(r["fermions"][0]["copies"], 6)
        self.assertEqual(r["checks"][0]["phase_turns"], "5/8")
        self.assertEqual(r["scope"]["spectators"], ["color"])

    def test_non_weyl_chiral_field_is_partial(self):
        m = spectrum({"R":4}, (1,))
        del m["fields"][0]["spin"]
        m["fields"][0].update(lorentz=["3/2",0], canonical_dimension="5/2")
        result = analyze_twisted(m, "R")
        self.assertEqual(result["status"], "partial")
        self.assertIsNone(result["checks"][0]["phase_turns"])


class MatchingTests(unittest.TestCase):
    def test_anomalous_spectra_can_match(self):
        uv, ir = Model(example("match_uv")), Model(example("match_ir"))
        image = CyclicEmbedding(uv, ir, example("match_embedding"))
        r = match_discrete(uv, ir, image)
        self.assertEqual(r, match_discrete(uv, ir, image.to_report()))
        self.assertEqual(r["status"], "matched")
        self.assertEqual(r["embedding_id"], image.embedding_id)
        self.assertEqual((r["uv_model_id"],r["ir_model_id"]), (uv.model_id, ir.model_id))
        self.assertEqual([v["uv_phase_turns"] for v in r["checks"]], ["1/9","2/3"])
        self.assertTrue(all(v["difference_turns"] == "0" for v in r["checks"]))
        tampered = dict(r["embedding"], embedding_id="wrong")
        with self.assertRaises(ValueError):
            match_discrete(uv, ir, tampered)
        with self.assertRaises(ValueError):
            match_discrete(uv, spectrum({"H":3}, (1,)), image)

    def test_generator_orientation_and_mismatch(self):
        uv, ir = example("match_uv"), example("match_ir")
        e = example("match_embedding")
        e["uv_generator"]["A"] = 4
        r = match_discrete(uv, ir, e)
        self.assertEqual(r["status"], "mismatched")
        self.assertEqual(r["checks"][0]["difference_turns"], "7/9")
        for bad in (True, 0, 1, 3, -1, 6):
            e["uv_generator"]["A"] = bad
            with self.assertRaises(ValueError):
                match_discrete(uv, ir, e)

    def test_diagonal_embedding_and_twisted_restriction(self):
        uv = example("joint_z3")
        ir = spectrum({"H":3}, (2,), (2,), (2,))
        e = {"uv_generator":{"A":1,"B":1},"ir_factor":"H"}
        r = match_discrete(uv,ir,e)
        self.assertEqual(r["status"], "matched")
        self.assertEqual(r["checks"][0]["uv_phase_turns"], "2/3")
        with self.assertRaises(ValueError):
            match_discrete(uv, ir, e, structure="twisted")
        uv, ir = spectrum({"A":8}, (1,)), spectrum({"H":4}, (1,))
        e = {"uv_generator":{"A":2},"ir_factor":"H"}
        r = match_discrete(uv,ir,e,structure="twisted")
        self.assertEqual(r["status"], "matched")
        self.assertEqual(r["checks"][0]["uv_phase_turns"], "1/16")
        self.assertEqual(r, match_discrete(uv,ir,dict(e, structure="twisted")))
        ir["fields"][0]["reps"]["H"] = 0
        with self.assertRaisesRegex(ValueError, "parity"):
            match_discrete(uv,ir,e,structure="twisted")

    def test_mixed_continuous_channels_and_incompatible_lattices(self):
        uv, ir = spectrum({"A":6}, (1,)), spectrum({"H":3}, (1,))
        for table, key in ((uv,"X"), (ir,"Y")):
            table["groups"].append({"kind":"u1","id":key,"charge_unit":"1/2"})
            table["fields"][0]["reps"][key] = "1/2"
        e = {"uv_generator":{"A":2},"ir_factor":"H"}
        self.assertEqual(match_discrete(uv,ir,e)["status"], "partial")
        e["gauge_map"] = {"X":"Y"}
        r = match_discrete(uv,ir,e)
        self.assertEqual(r["status"], "matched")
        self.assertEqual(len(r["checks"]), 4)
        ir["fields"][0]["reps"]["Y"] = 1
        r = match_discrete(uv,ir,e)
        self.assertEqual(r["status"], "mismatched")
        self.assertEqual([c["kind"] for c in r["checks"] if c["status"] == "mismatched"], ["U1_Zn2"])
        ir["groups"][1]["charge_unit"] = 1
        r = match_discrete(uv,ir,e)
        self.assertEqual(r["status"], "partial")
        self.assertEqual(len(r["checks"]), 2)

    def test_cli_reports_and_validated_model_exchange(self):
        with TemporaryDirectory() as tmp:
            for task, name, opts, expected in [
                ("joint","joint_z3",["--factors","A","B"],"failed"),
                ("twisted","twisted_z4",["--factor","R"],"failed"),
                ("match","match_uv",["--ir-model", str(EXAMPLES/"match_ir.json"),
                                     "--embedding", str(EXAMPLES/"match_embedding.json")],"matched")]:
                point = Model(example(name))
                path = Path(tmp)/"source.json"
                path.write_text(json.dumps(point.to_report()), encoding="utf8")
                args = ["--backend","python",task,"--report",str(path),"--output-dir",tmp,*opts]
                with redirect_stdout(StringIO()) as out:
                    self.assertEqual(main(args), 0)
                info = json.loads(out.getvalue())
                self.assertEqual(info["status"], expected)
                r = read_model_document(info["report_json"])
                self.assertTrue(r["input_report"]["model_id_verified"])
                self.assertEqual(Model.from_report(r).model_id, point.model_id)
                self.assertIn(point.model_id, Path(info["report_markdown"]).read_text(encoding="utf8"))
                path.write_text(json.dumps(dict(point.to_report(), model_id="wrong")), encoding="utf8")
                with redirect_stderr(StringIO()):
                    self.assertEqual(main(args+["--allow-unverified-report"]), 2)


if __name__ == "__main__":
    unittest.main()
