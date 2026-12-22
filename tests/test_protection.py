# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Cross-package cases keep mathematical, classical and supplied-RG claims separate."""
from copy import deepcopy
from importlib.resources import files
import json
import unittest

import physics_core as pc
import model_analysis as ma
import quantum_analysis as qa


def example(name, package=ma):
    path = files(package).joinpath("examples", name+".json")
    return json.loads(path.read_text(encoding="utf8"))


class ProtectionTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.model = ma.AnalysisSession(example("strata_triplet_model"))

    def assess(self, *relations, **kw):
        config = example("protection_equal")
        config["relations"] = list(relations)
        report = self.model.protection(config, **kw)
        json.dumps(report, allow_nan=False)
        return report

    def test_what_the_symmetry_demands(self):
        eq = self.assess("x-y")
        self.assertEqual(eq["verdict"], "protected")
        self.assertEqual(eq["enforced_relations"], ["x - y"])
        self.assertEqual(eq["dimension_gain"], 2)
        fixed = self.assess("x-y", "x-2")
        self.assertEqual(fixed["verdict"], "partly_protected")
        self.assertEqual([x["protected"] for x in fixed["checks"]], [True, False])
        self.assertEqual(fixed["enforced_relations"], ["x - y"])
        self.assertEqual(self.assess("x+y")["verdict"], "not_established")
        self.assertEqual(self.assess("x-x")["verdict"], "identity")

    def test_polynomial_locus_common_vs_pointwise(self):
        curve = self.assess("x*y-1")
        self.assertEqual(curve["dimension_gain"], 0)
        self.assertEqual(curve["verdict"], "not_established")
        self.assertEqual(self.assess("x", "y")["enforced_relations"], ["x","y"])
        self.assertEqual(self.assess("x-y", "x**2-y**2")["verdict"], "protected")
        # No radicalization. A failure to certify cannot establish lack of a symmetry.
        self.assertEqual(self.assess("(x-y)**2")["verdict"], "not_established")
        self.assertEqual(self.assess("x**2+1")["verdict"], "empty")

    def test_cross_process_record(self):
        r = self.assess("x-y")
        record = json.loads(json.dumps(r["relation_record"]))
        self.assertEqual(record, pc.relation_record(r))
        for flow, status in [("equal", "closed"), ("split", "violated")]:
            equations = pc.attach_relations(example("rg_demo_"+flow, qa), record)
            result = qa.analyze_rg_stability(equations)
            self.assertEqual(result["status"], status)
            self.assertEqual(result["relations_id"], r["relations_id"])
            self.assertEqual(result["model_id"], self.model.model.model_id)
            self.assertEqual(result["family_id"], r["family_id"])

    def test_mismatched_input_rejected(self):
        record = self.assess("x-y")["relation_record"]
        for k, v in [("real_symbols", ["y","x"]), ("model_id","other"),
                     ("family_id","other"), ("relations", ["x+y"]), ("relations_id","other")]:
            with self.subTest(k=k), self.assertRaises(ValueError):
                pc.attach_relations({k:v}, record)
            with self.subTest(k=k), self.assertRaises(ValueError):
                pc.attach_relations({}, {**record, k:v})
        with self.assertRaises(ValueError):
            pc.attach_relations({"relations":[True]}, pc.relation_record(dict(real_symbols=["x"], relations=[1])))
        with self.assertRaises(ValueError):
            pc.attach_relations({}, {k:v for k,v in record.items() if k!="relations_id"})

    def test_ma_full_handoff(self):
        ma_session = ma.AnalysisSession(example("ma_symmetry_fields"))
        classic = ma_session.protection(example("protection_ma"))
        self.assertEqual(classic["verdict"], "protected")
        self.assertEqual(classic["enforced_relations"], ["lambda5"])
        self.assertEqual(classic["relation_record"], pc.relation_record(classic))
        equations = pc.attach_relations(example("rg_ma_lambda5", qa), classic["relation_record"])
        quantum = qa.analyze_rg_stability(equations)
        self.assertEqual(quantum["status"], "closed")
        self.assertEqual(quantum["checks"][0]["remainder"], "0")
        with self.assertRaises(ValueError):
            pc.attach_relations(example("rg_ma_lambda4", qa), classic["relation_record"])

    def test_st_common_action(self):
        session = ma.AnalysisSession(example("st_symmetry_fields"))
        r = session.protection(example("protection_st"))
        self.assertEqual(r["verdict"], "protected")
        self.assertEqual(r["dimension_gain"], 1)
        self.assertEqual(len(r["independent_symbols"]), 84)
        self.assertEqual(r["enforced_relations"], ["x","y"])
        t = session.spurions(example("st_spurion_config"))["targets"][0]
        self.assertEqual(t["vacuum"]["monomials"], [{"~lambda5":1}])

    def test_validation_limits_and_copy(self):
        c = example("protection_equal")
        before = deepcopy(c)
        self.model.protection(c)
        self.assertEqual(c, before)
        for options in [{"spectators":["x"]}, {"relations":[]}, {"relations":["z"]},
                        {"real_symbols":["x","y","a"]}, {"independent_mode":"all"},
                        {"spectators":["z"], "relations":["x*z"]}, {"relations":["x/0"]}]:
            with self.subTest(options=options), self.assertRaises(ValueError):
                self.model.protection({**c, **options})
        for budget in ["max_monomials","max_operations","max_terms","max_entries"]:
            result = self.assess("x-y", **{budget:1})
            self.assertEqual(result["status"], "partial")
            self.assertEqual(result["verdict"], "undetermined")
            self.assertNotIn("relation_record", result)

    def test_high_degree_radical_stops_before_joint_field_construction(self):
        c = example("protection_equal")
        c["matrices"][0]["matrix"][0][0] = "x+sqrt(2)+sqrt(3)+sqrt(5)+sqrt(7)"
        r = self.model.protection(c, max_degree=2)
        self.assertEqual(r["status"], "partial")
        self.assertEqual(r["verdict"], "undetermined")
        self.assertIn("max_degree", r["diagnostics"][0])

    def test_common_basis_two_field_ids(self):
        model = example("flavour_pair")
        model["fields"] = [dict(model["fields"][0], id=name, flavours=1) for name in ("A", "B")]
        r = ma.AnalysisSession(model).parameter_count({"operator_dimensions":[2]})
        self.assertEqual(r["physical_parameters"], 2)
        empty = ma.analyze_parameter_count(example("sm_fields"), {"kinds":["yukawa"],"fields":["Q","uc","dc"]})
        self.assertTrue(any("No local terms" in item for item in empty["diagnostics"]))


if __name__ == "__main__":
    unittest.main()
