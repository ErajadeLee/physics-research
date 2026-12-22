# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Full-action regression tests for CP and continuous basis searches."""
from pathlib import Path
import unittest

import sympy as sp

from physics_core import Basis, ParameterPoint, read_model_document
from model_analysis import AnalysisSession
from model_analysis.basis_search import search_cp, search_equivalence
from model_analysis.equivalence import compare_models
from model_analysis.generalized_cp import analyze_cp


def example(name):
    return read_model_document(Path(__file__).resolve().parents[1]/"model_analysis"/"examples"/(name+".json"))


class BasisSearchTests(unittest.TestCase):
    def test_automatic_phase_with_background(self):
        m = example("cp_pair")
        cfg = example("search_cp")
        s = AnalysisSession(m)
        r = search_cp(s, ParameterPoint(m, cfg))
        self.assertEqual((r["status"], r["verdict"]), ("complete", "found"))
        self.assertFalse(r["canonical_cp_invariant"])
        self.assertEqual(r["method"], "phases")
        self.assertTrue(r["verification"]["vacuum_invariant"])
        self.assertTrue(analyze_cp(m, cfg, X=r["witness"]["X"])["cp_invariant"])
        self.assertEqual(s.cache_info()["lagrangian"]["misses"], 1)

    def test_automatic_non_diagonal_cp_quartic(self):
        m, cfg = example("cp_pair"), example("search_cp_quartic")
        report = search_cp(m, cfg)
        self.assertEqual(report["verdict"], "found")
        self.assertEqual(report["method"], "intertwiner")
        self.assertFalse(report["canonical_cp_invariant"])
        x = Basis(m).transform(report["witness"]["X"]).matrix
        self.assertNotEqual(x[0, 1], 0)
        self.assertNotEqual(x[0, 0], 0)
        self.assertTrue(report["verification"]["cp_square"]["iteration_verified"])
        checked = analyze_cp(m, cfg, X=report["witness"]["X"])
        self.assertTrue(checked["cp_invariant"])
        self.assertEqual(checked["component_monomials"], 13)

    def test_mass_agreement_is_insufficient(self):
        m, cfg = example("cp_pair"), example("search_cp_quartic")
        cfg["parameters"]["c_V_9"] = "1/5"
        report = search_cp(m, cfg)
        self.assertEqual(report["verdict"], "undetermined")
        self.assertIsNone(report["witness"])
        self.assertTrue(any(t["method"] == "intertwiner" and not t["verified"]
                            for t in report["search"]["attempts"]))

    def test_rephase_weyl_yukawa(self):
        cfg = example("cp_sm_rephase_config")
        cfg.pop("X")
        result = search_cp(example("sm_fields"), cfg)
        self.assertEqual(result["verdict"], "found")
        self.assertFalse(result["canonical_cp_invariant"])
        self.assertTrue(result["verification"]["cp_invariant"])
        self.assertTrue(result["verification"]["vacuum_invariant"])

    def test_imaginary_majorana_mass_and_cp_square(self):
        m = {"groups": [], "fields": [{"id": "N", "spin": "weyl"}]}
        result = search_cp(m, {"unspecified": "zero", "parameters": {"c_M_1": "I"}})
        self.assertEqual(result["verdict"], "found")
        self.assertFalse(result["canonical_cp_invariant"])
        self.assertIn(result["witness"]["X"]["N"][0][0], ("I", "-I"))
        self.assertEqual(result["verification"]["cp_square"]["including_spin"], [["-1"]])

    def test_scalar_quartic_phase(self):
        m = {"groups": [], "fields": [{"id": "S", "spin": "scalar"}]}
        cfg = {"unspecified": "zero", "parameters": {"c_V_6": "I"}}
        result = search_cp(m, cfg)
        self.assertEqual(result["verdict"], "found")
        x = Basis(m).transform(result["witness"]["X"]).matrix[0, 0]
        self.assertEqual(sp.simplify(x**4), -1)

    def test_quartic_basis_change(self):
        s = AnalysisSession(example("cp_pair"))
        cfg = example("search_equivalence_quartic")
        point = ParameterPoint(s.model, cfg["left"])
        r = search_equivalence(s, s, dict(cfg, left=point))
        self.assertEqual(r["verdict"], "found")
        self.assertEqual(r["point_id"], point.point_id)
        self.assertEqual(r["witness"]["matched_monomials"], 13)
        u = Basis(s.model).transform(r["witness"]["rotations"]).matrix
        self.assertNotEqual(u[0, 1]*u[0, 0], 0)
        verified = compare_models(s, s, dict(cfg, rotations=r["witness"]["rotations"]))
        self.assertEqual(verified["verdict"], "equivalent")
        self.assertEqual(s.cache_info()["lagrangian"]["misses"], 1)

    def test_automatic_continuous_mapping_across_names(self):
        a, b = example("equivalence_left"), example("equivalence_right")
        cfg = example("search_equivalence")
        r = search_equivalence(a, b, cfg)
        self.assertEqual(r["verdict"], "found")
        self.assertEqual(r["witness"]["field_map"], {"S": "T"})
        self.assertEqual(r["witness"]["group_map"], {"Q": "Y"})
        m = Basis(a).transform(r["witness"]["rotations"]).bilinear([[1, 0], [0, 3]])
        self.assertEqual(m, sp.Matrix([[2, -sp.I], [sp.I, 2]]))

    def test_real_orthogonal_mass_rotation(self):
        m = {"groups": [], "fields": [{"id": "R", "spin": "scalar", "reality": "real", "flavours": 2}]}
        def values(matrix):
            return {"unspecified": "zero", "matrices": [{"factors": ["R", "R"], "matrix": matrix}]}
        r = search_equivalence(m, m, {"left": values([[1,0],[0,3]]), "right":values([[2,1],[1,2]])})
        self.assertEqual(r["verdict"], "found")
        self.assertTrue(all(z.is_real for z in Basis(m).transform(r["witness"]["rotations"]).matrix))

    def test_two_blocks(self):
        m = example("cp_pair")
        m["fields"].append({"id": "T", "spin": "scalar", "flavours": 2, "reps": {"Q": 2}})
        def point(matrix):
            return {"unspecified": "zero", "matrices": [
                {"factors": ["~"+k, k], "matrix": matrix} for k in ("S", "T")]}
        r = search_equivalence(m, m, {"left": point([[1,0],[0,3]]), "right": point([[2,1],[1,2]])})
        self.assertEqual(r["verdict"], "found")
        self.assertEqual(set(r["witness"]["rotations"]), {"S", "T"})

    def test_certified_negative_by_norm(self):
        cfg = example("search_equivalence")
        cfg["right"]["matrices"][0]["matrix"][0][0] = 7
        r = search_equivalence(example("equivalence_left"), example("equivalence_right"), cfg)
        self.assertEqual(r["verdict"], "inequivalent")
        self.assertEqual(r["reason"], "different_invariant_degree_norm")

    def test_partial_and_bad_inputs(self):
        m = example("cp_pair")
        for kwargs in (dict(max_candidates=1), dict(max_operations=1), dict(max_monomials=1)):
            r = search_cp(m, example("search_cp"), **kwargs)
            self.assertEqual((r["status"], r["verdict"]), ("partial", "undetermined"))
            self.assertTrue(r["diagnostics"])
        with self.assertRaises(ValueError):
            search_cp(m, example("cp_pair_config"))
        with self.assertRaises(ValueError):
            search_equivalence(m, m, {"left": {}})
        with self.assertRaises(ValueError):
            search_cp(m, ParameterPoint(example("sm_fields"), {}))
        with self.assertRaises(ValueError):
            search_equivalence(m, m, example("search_equivalence"), max_trials=0)


if __name__ == "__main__":
    unittest.main()
