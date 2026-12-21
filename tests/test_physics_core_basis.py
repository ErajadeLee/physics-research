"""Semantic contracts at the three-program boundary."""
import io
import json
from contextlib import redirect_stdout
from pathlib import Path
from tempfile import TemporaryDirectory
import os
import unittest
from unittest.mock import patch

from physics_core import Basis, Model, ParameterPoint, ResourceLimit, TensorIndex, read_model_document, rename_fields
from model_analysis import AnalysisSession
from model_analysis.__main__ import main
from quantum_analysis import analyze_discrete


ROOT = Path(__file__).resolve().parents[1]
MA = ROOT/"model_analysis"/"examples"
QA = ROOT/"quantum_analysis"/"examples"


def example(name):
    return read_model_document(MA/(name+".json"))


class BasisTests(unittest.TestCase):
    def test_conjugate_weyl_layout_and_named_indices(self):
        basis = Basis({"include_sm": True, "fields": []})
        left = basis.tensor_index("Q")
        right = basis.tensor_index("~Q")
        self.assertEqual(left.shape, (3, 2, 1, 3, 2, 1))
        self.assertEqual(right.shape, (3, 1, 2, 3, 2, 1))
        self.assertEqual(left.size, 36)
        for offset in range(left.size):
            idx = left.unflatten(offset)
            self.assertEqual(left.flatten(dict(zip(left.axes, idx))), offset)
            self.assertEqual(left.component(offset), ["Q", *idx])
        self.assertEqual(left.component(35), ["Q", 2, 1, 0, 2, 1, 0])
        self.assertEqual(Basis.from_report(basis.to_report()), basis)

    def test_component_layout_matches_compiled_action(self):
        s = AnalysisSession(example("st_symmetry_fields"))
        b = Basis(s.model)
        labels = {}
        for term in s.lagrangian()["local_terms"]:
            for monomial in term["polynomial"]:
                for component in monomial["components"]:
                    species, *indices = component
                    if species not in labels:
                        labels[species] = b.tensor_index(species)
                    idx = labels[species]
                    self.assertEqual(idx.component(idx.flatten(indices)), list(component))
        self.assertIn("Sigma", labels)
        self.assertIn("Phi", labels)

    def test_invalid_shapes_and_overflow(self):
        b = Basis(example("flavour_pair"))
        idx = b.tensor_index("S")
        for bad in (True, -1, idx.size, "1"):
            with self.assertRaises(ValueError):
                idx.unflatten(bad)
        for bad in ([1], [0, True, 0, 0], [2, 0, 0, 0], {"left": 0}):
            with self.assertRaises(ValueError):
                idx.flatten(bad)
        with self.assertRaises(ValueError):
            TensorIndex("id", "S", ("x", "x"), (1, 1))
        with self.assertRaises(ResourceLimit):
            Basis(example("flavour_pair"), max_generators=3)
        report = b.to_report()
        report["basis_id"] = "wrong"
        with self.assertRaises(ValueError):
            Basis.from_report(report)

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_real_field_and_abelian_character(self):
        b = Basis(example("a4_triplet"))
        self.assertEqual(b.tensor_index("Phi").shape, (1, 1, 1, 3))
        self.assertEqual(b.blocks[0]["group"], "O(1)")
        with self.assertRaises(ValueError):
            b.transform({"Phi": [["I"]]})
        self.assertEqual(b.transform({"Phi": [[-1]]}).bilinear([[5]])[0, 0], 5)

    def test_block_rotation_both_kinds_of_bilinear_and_inverse(self):
        import sympy as sp
        basis = Basis(example("equivalence_left"))
        u = basis.transform(example("equivalence_config")["rotations"])
        m = [[1, 0], [0, 3]]
        changed = u.bilinear(m)
        self.assertEqual(changed, sp.Matrix([[2, -sp.I], [sp.I, 2]]))
        self.assertEqual(u.inverse().bilinear(changed), sp.diag(1, 3))
        self.assertEqual(u.inverse().vector(u.vector([1, "I"])), sp.Matrix([1, sp.I]))
        self.assertEqual(u.then(u.inverse()).matrix, sp.eye(2))
        self.assertNotEqual(changed, u.bilinear(m, conjugated=False))
        self.assertEqual(u.inverse().bilinear(u.bilinear(m, conjugated=False), conjugated=False), sp.diag(1, 3))
        with self.assertRaises(ValueError):
            u.then(Basis(example("equivalence_right")).transform({}))
        with self.assertRaises(ValueError):
            u.bilinear([[1, 0], [0, 1.3]])
        with self.assertRaises(ValueError):
            basis.transform({"S": [[1, 1], [0, 1]]})

    def test_rename_dirac_and_quantum_consistency(self):
        m = Model.from_file(QA/"spin_z3.json")
        new = rename_fields(m, {"psi": "chi"})
        self.assertNotEqual(m.model_id, new.model_id)
        fields = new.to_document()["fields"]
        self.assertEqual(fields[0]["dirac_pair"], "chi_Rc")
        self.assertEqual(fields[1]["origin_field"], "chi")
        self.assertEqual(rename_fields(new, {"chi": "psi"}).model_id, m.model_id)
        self.assertEqual(analyze_discrete(new, "Z3")["status"], "passed")
        self.assertEqual(AnalysisSession(m).equivalence(new)["verdict"], "equivalent")
        with self.assertRaises(ValueError):
            rename_fields(m, {"psi_L": "bad"})

    def test_rename_simultaneous_and_bound_references(self):
        source = {"fields": [{"id": k, "spin": "scalar"} for k in "ST"], "groups": [],
                  "interactions": [["S", "~T"], {"factors": ["T", "S"]}]}
        m = Model(source)
        swapped = rename_fields(m, {"S": "T", "T": "S"})
        self.assertEqual(swapped.to_document()["interactions"], [["T", "~S"], {"factors": ["S", "T"]}])
        self.assertEqual(m.source_document(), source)
        self.assertEqual(AnalysisSession(m).equivalence(swapped)["verdict"], "equivalent")
        for bad in ({"S": "T"}, {"Q": "X"}, {"S": "3"}):
            with self.assertRaises(ValueError):
                rename_fields(m, bad)


class PointTests(unittest.TestCase):
    def test_point_replay_and_background(self):
        model = Model(example("flavour_pair"))
        cfg = example("strata_pair")
        point = ParameterPoint(model, cfg)
        cfg["matrices"][0]["matrix"][0][0] = 42
        self.assertNotEqual(point.point_id, ParameterPoint(model, cfg).point_id)
        same = ParameterPoint(model, dict(point.to_document(), vevs=[]))
        self.assertEqual(same.point_id, point.point_id)
        self.assertNotEqual(same.background_id, point.background_id)
        s = AnalysisSession(model)
        report = s.flavour(point)
        self.assertEqual(ParameterPoint.from_report(report), point)
        self.assertEqual(ParameterPoint.from_report(same.to_report()), same)
        self.assertEqual(s.strata(point.to_document())["family_id"], point.point_id)
        with self.assertRaises(ValueError):
            AnalysisSession(example("cp_pair")).flavour(point)

    def test_point_report_tampering(self):
        point = ParameterPoint(example("flavour_pair"), example("strata_pair"))
        for key in ("model_id", "basis_id", "point_id", "configuration_sha256", "background_id"):
            report = point.to_report()
            report[key] = "altered"
            with self.assertRaises(ValueError):
                ParameterPoint.from_report(report)
        report = point.to_report()
        report["configuration"]["parameters"] = {"c_V_1": 2}
        with self.assertRaises(ValueError):
            ParameterPoint.from_report(report)

    def test_invalid_bindings(self):
        m = Model(example("flavour_pair"))
        for c in ({"parameters": {"x": True}}, {"parameters": {"x": 1.2}},
                  {"matrices": [{"factors":["S","~S"],"matrix":[[1]]}]},
                  {"matrices":[{"factors":["S","A"], "matrix":[]}]},
                  {"vevs":[{"field":"S","flavour":3,"value":1}]},
                  {"rotations":{"bad":[[1]]}}, {"real_symbols":["t","t"]}):
            with self.assertRaises(ValueError):
                ParameterPoint(m, c)

    def test_cli_structural_reports(self):
        with TemporaryDirectory() as tmp:
            cases = [
                ("cp", "cp_pair", "cp_pair_config", []),
                ("strata", "flavour_pair", "strata_pair", []),
                ("equivalence", "equivalence_left", "equivalence_config",
                 ["--right-model", str(MA/"equivalence_right.json")])]
            for name, model, config, extra in cases:
                args = ["ma", name, "--model", str(MA/(model+".json")), "--"+name+"-config",
                        str(MA/(config+".json")), "--output-dir", tmp, *extra]
                with patch("sys.argv", args), redirect_stdout(io.StringIO()) as out:
                    self.assertEqual(main(), 0)
                result = json.loads(out.getvalue())
                report = read_model_document(result["report_json"])
                self.assertEqual(report["status"], "complete")
                self.assertEqual(result["model_id"], report["model_id"])
                self.assertIn(report["model_id"], Path(result["report_markdown"]).read_text(encoding="utf-8"))
                if name == "cp":
                    self.assertTrue(result["cp_invariant"])
                    self.assertFalse(result["canonical_cp_invariant"])
                    self.assertEqual(ParameterPoint.from_report(report).model_id, report["model_id"])


if __name__ == "__main__":
    unittest.main()
