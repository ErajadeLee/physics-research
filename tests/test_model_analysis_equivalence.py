# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact model comparisons. Structural-only tests need no symbolic backend."""
from copy import deepcopy
import json
from pathlib import Path
import unittest

from model_analysis import AnalysisSession
from model_analysis.equivalence import compare_models
from physics_core import Basis, Model, ParameterPoint, rename_fields


def example(suffix):
    root = Path(__file__).resolve().parents[1] / "model_analysis" / "examples"
    return json.loads((root / ("equivalence_" + suffix + ".json")).read_text(encoding="utf-8"))


def point(coefficient, value):
    return {"parameters": {coefficient: value}, "unspecified": "zero"}


class StructureTests(unittest.TestCase):
    def test_structural_renaming(self):
        left, right = example("left"), example("right")
        right["description"] = "Documentation only"
        right["interactions"] = [["T", "~T"]]
        report = compare_models(left, right)
        self.assertEqual(report["status"], "complete")
        self.assertEqual(report["mode"], "structure")
        self.assertEqual(report["verdict"], "equivalent")
        self.assertNotEqual(report["model_id"], report["right_model_id"])
        self.assertEqual(Model.from_report(report).model_id, report["model_id"])
        self.assertEqual(report["witness"], {"group_map": {"Q": "Y"}, "field_map": {"S": "T"}})

    def test_normalized_legacy_and_dirac(self):
        model = Model({"include_sm": True, "fields": []})
        shuffled = model.to_document()
        shuffled["groups"].reverse()
        shuffled["fields"].reverse()
        self.assertEqual(compare_models(model, shuffled)["verdict"], "equivalent")
        pair = Model({"groups": [], "fields": [{"id": "N", "kind": "dirac"}]})
        renamed = rename_fields(pair, {"N": "F"})
        self.assertEqual(compare_models(pair, renamed)["verdict"], "equivalent")

    def test_inequivalence_of_different_declarations(self):
        left = example("left")
        for field in (dict(flavours=1), dict(spin="weyl"), dict(reps={"Q": -1})):
            with self.subTest(field=field):
                right = deepcopy(left)
                right["fields"][0].update(field)
                self.assertEqual(compare_models(left, right)["verdict"], "inequivalent")
        right = deepcopy(left)
        right["groups"][0]["role"] = "global"
        self.assertEqual(compare_models(left, right)["verdict"], "inequivalent")
        left = {"groups": [], "fields": [{"id": "f", "spin": "weyl", "chirality": "left"}]}
        right = deepcopy(left)
        right["fields"][0]["chirality"] = "right"
        self.assertEqual(compare_models(left, right)["verdict"], "inequivalent")

    def test_group_search_budget_and_rejected_assignment(self):
        groups = [{"id": label, "kind": "cyclic", "order": 3} for label in ("P", "Q")]
        left = {"groups": groups, "fields": [{"id": "X", "spin": "scalar", "reps": {"P": 1}}]}
        right = deepcopy(left)
        right["fields"][0]["reps"] = {"Q": 1}
        stopped = compare_models(left, right, max_mappings=1)
        self.assertEqual(stopped["status"], "partial")
        self.assertEqual(stopped["verdict"], "undetermined")
        pinned = compare_models(left, right, {"group_map": {"P": "P", "Q": "Q"}})
        self.assertEqual(pinned["reason"], "specified_map_incompatible")
        self.assertEqual(pinned["verdict"], "undetermined")
        allowed = compare_models(left, right)
        self.assertEqual(allowed["witness"]["group_map"], {"P": "Q", "Q": "P"})

    def test_unambiguous_configuration(self):
        a, b = example("left"), example("right")
        for config in ({"left": {}}, {"field_map": {"S": "X"}}, {"field_map": None},
                       {"group_map": {}}, {"rotations": {}}, {"unknown": True}):
            with self.subTest(config=config), self.assertRaises(ValueError):
                compare_models(a, b, config)
        with self.assertRaises(ValueError):
            compare_models(a, b, max_mappings=True)
        self.assertEqual(compare_models(a, b, max_operations=1)["status"], "partial")


class ActionTests(unittest.TestCase):
    def test_complex_unitary_rotation_and_parameter_ids(self):
        left, right = AnalysisSession(example("left")), AnalysisSession(example("right"))
        config = example("config")
        result = compare_models(left, right, config)
        self.assertEqual(result["status"], "complete")
        self.assertEqual(result["verdict"], "equivalent")
        self.assertEqual(result["witness"]["matched_monomials"], 4)
        self.assertEqual(result["degree_norms"], [{"degree": 2, "left": "10", "right": "10"}])
        rotation = Basis(left.model).transform(config["rotations"])
        self.assertEqual(result["transform_id"], rotation.transform_id)
        config["left"] = ParameterPoint(left.model, config["left"])
        config["right"] = ParameterPoint(right.model, config["right"])
        self.assertEqual(compare_models(left, right, config)["point_id"], result["point_id"])
        self.assertEqual(left.cache_info()["lagrangian"]["hits"], 1)
        self.assertEqual(right.cache_info()["lagrangian"]["hits"], 1)
        with self.assertRaises(ValueError):
            compare_models(right, left, config)
        json.dumps(result)

    def test_undetermined_without_correct_transformation(self):
        conf = example("config")
        del conf["rotations"]
        result = compare_models(example("left"), example("right"), conf)
        self.assertEqual(result["status"], "complete")
        self.assertEqual(result["verdict"], "undetermined")
        self.assertTrue(result["search"]["exhausted"])
        self.assertIn("right_minus_left", result["first_rejection"])

    def test_automatic_flavour_search(self):
        conf = example("config")
        del conf["rotations"]
        conf["right"]["matrices"][0]["matrix"] = [[3, 0], [0, 1]]
        a, b = example("left"), example("right")
        stopped = compare_models(a, b, conf, max_mappings=1)
        self.assertEqual(stopped["status"], "partial")
        self.assertEqual(stopped["verdict"], "undetermined")
        solved = compare_models(a, b, conf)
        self.assertEqual(solved["verdict"], "equivalent")
        self.assertEqual(solved["witness"]["flavour_map"], {"S": [1, 0]})

    def test_invariant_norm_and_boson_factorial(self):
        field = {"groups": [], "fields": [{"id": "X", "spin": "scalar",
                                          "reality": "real", "flavours": 2}]}
        config = example("config")
        for key, matrix in (("left", [[1, 0], [0, 3]]), ("right", [[2, -1], [-1, 2]])):
            config[key] = {"matrices": [{"factors": ["X", "X"], "matrix": matrix}],
                           "unspecified": "zero"}
        config["rotations"] = {"X": [["1/sqrt(2)", "1/sqrt(2)"], ["1/sqrt(2)", "-1/sqrt(2)"]]}
        result = compare_models(field, field, config)
        self.assertEqual(result["verdict"], "equivalent")
        self.assertEqual(result["degree_norms"], [{"degree": 2, "left": "5", "right": "5"}])
        config["right"]["matrices"][0]["matrix"] = [[2, 0], [0, 2]]
        result = compare_models(field, field, config)
        self.assertEqual(result["verdict"], "inequivalent")
        self.assertEqual(result["reason"], "different_invariant_degree_norm")

    def test_weyl_sign_and_nontrivial_tensor_axis_permutation(self):
        groups = [{"id": "W", "kind": "lie", "family": "A", "rank": 1},
                  {"id": "p", "kind": "cyclic", "order": 2}]
        fields = [{"id": label, "spin": "weyl", "reps": {"W": [1], "p": 1}}
                  for label in ("a", "b")]
        a = AnalysisSession(dict(groups=groups, fields=fields))
        b = AnalysisSession(dict(groups=groups[::-1], fields=fields[::-1]))
        cfg = {"left": point("c_M_1", 1), "right": point("c_M_1", -1),
               "field_map": {"a": "b", "b": "a"}}
        # Two doublets contracted via the antisymmetric SU(2) tensor.
        self.assertEqual(compare_models(a, b, cfg)["verdict"], "equivalent")
        cfg["right"] = point("c_M_1", 1)
        self.assertEqual(compare_models(a, b, cfg)["verdict"], "undetermined")
        cfg["right"] = point("c_M_1", -1)
        del cfg["field_map"]
        self.assertEqual(compare_models(a, b, cfg)["witness"]["field_map"], {"a": "b", "b": "a"})

    def test_no_claim_with_partial_compilation_and_generator_limits(self):
        for option in ({"max_monomials": 1}, {"max_flavour_generators": 1}, {"max_operations": 20}):
            with self.subTest(option=option):
                report = compare_models(example("left"), example("right"), example("config"), **option)
                self.assertEqual(report["verdict"], "undetermined")
                self.assertEqual(report["status"], "partial")
                self.assertTrue(report["diagnostics"])

    def test_reject_indeterminate_coefficients_and_nonunitary_basis(self):
        a, b = example("left"), example("right")
        for val in ({"unspecified": "independent"}, {}, {"parameters": {"bad": 1}}):
            with self.subTest(val=val), self.assertRaises(ValueError):
                compare_models(a, b, {"left": val, "right": val})
        conf = example("config")
        conf["rotations"]["S"] = [[1, 1], [1, 1]]
        with self.assertRaisesRegex(ValueError, "unitary"):
            compare_models(a, b, conf)


if __name__ == "__main__":
    unittest.main()
