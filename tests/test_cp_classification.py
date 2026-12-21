"""Exact CP obstruction certificates, gauge orbits and qualified vacuum conclusions."""
from pathlib import Path
import json
import os
import unittest

from physics_core import Model, ParameterPoint, read_model_document
from model_analysis import AnalysisSession
from model_analysis.cp_classification import classify_cp


def example(name):
    return read_model_document(Path(__file__).resolve().parents[1] / "model_analysis" / "examples" / (name + ".json"))


class CPClassificationTests(unittest.TestCase):
    def setUp(self):
        self.pair = AnalysisSession(Model(example("cp_pair")))
        self.single = {"groups":[{"id":"q", "kind":"cyclic", "order":2}],
                       "fields":[{"id":"S", "spin":"scalar", "reps":{"q":1}}]}

    def test_explicit_obstruction(self):
        result = classify_cp(self.pair, example("classify_cp_explicit"), max_candidates=1)
        self.assertEqual(result["verdict"], "explicit_cp_violation")
        self.assertEqual(result["status"], "complete")
        self.assertIs(result["action_cp_invariant"], False)
        self.assertIsNone(result["vacuum_cp_invariant"])
        self.assertEqual(result["certificate"]["action"]["oriented_volume"], "-3/16")
        self.assertEqual(result["search"], [])

    def test_global_spontaneous(self):
        result = classify_cp(self.pair, example("classify_cp_spontaneous"))
        self.assertEqual(result["verdict"], "spontaneous_cp_violation")
        self.assertEqual(result["witness_scope"], "action")
        self.assertIs(result["vacuum_cp_invariant"], False)
        proof = result["certificate"]
        self.assertEqual(proof["action"]["span_rank"], 2)
        self.assertEqual(proof["background"]["span_rank"], 3)
        self.assertEqual(proof["K"], ["2","1","sqrt(3)","0"])
        self.assertEqual(result["minimum"]["value"], "-4")
        self.assertEqual(len(result["minimum"]["shifted_principal_minors"]), 15)

    def test_doublet_full_cone(self):
        result = classify_cp(example("classify_cp_doublet_model"), example("classify_cp_doublet"))
        self.assertEqual(result["verdict"], "spontaneous_cp_violation")
        self.assertEqual(result["certificate"]["internal_dimension"], 2)
        self.assertEqual(result["minimum"]["multiplier"], "1/2")
        self.assertEqual(result["minimum"]["value"], "-4")

    def test_gauge_compensation(self):
        result = classify_cp(self.pair, example("classify_cp_gauge"))
        self.assertIs(result["candidate"]["vacuum_invariant"], False)
        self.assertEqual(result["verdict"], "cp_conserving")
        self.assertEqual(result["witness_scope"], "action_and_background")
        self.assertEqual(result["gauge_compensation"]["phase_on_vevs"], "I")
        self.assertEqual(result["minimum"]["status"], "global_minimum")

    def test_nonstationary(self):
        config = example("classify_cp_spontaneous")
        config["vevs"][0]["value"] = 2
        result = classify_cp(self.pair, config)
        self.assertEqual(result["minimum"]["status"], "nonstationary")
        self.assertEqual(result["status"], "partial")
        self.assertEqual(result["verdict"], "cp_breaking_background")

    def test_diagonal_obstruction(self):
        result = classify_cp(example("classify_cp_z5_model"), example("classify_cp_z5"))
        self.assertEqual(result["verdict"], "explicit_cp_violation")
        self.assertEqual(result["certificate"]["method"], "diagonal_phases")
        self.assertEqual(result["certificate"]["action"]["residual_phase"], "-1")

    def test_phase_existence_without_candidate(self):
        point = {"unspecified":"zero", "parameters":{"c_V_3":"3+4*I","c_V_4":1,"c_V_5":"3+4*I"}}
        result = classify_cp(example("classify_cp_z5_model"), point, max_trials=1, max_candidates=1)
        self.assertEqual(result["verdict"], "action_cp_conserving")
        self.assertTrue(result["certificate"]["action"]["compatible"])
        self.assertFalse(result["candidate"]["cp_invariant"])

    def test_one_complex_field(self):
        config = {"unspecified":"zero", "parameters":{"c_V_1":1,"c_V_3":"I","c_V_5":4}}
        self.assertEqual(classify_cp(self.single, config)["verdict"], "explicit_cp_violation")
        config.update(parameters={"c_V_1":3,"c_V_2":-10,"c_V_3":"1/4","c_V_5":"3/2"},
                      vevs=[{"field":"S","value":"1+2*I"}])
        result = classify_cp(self.single, config)
        self.assertEqual(result["verdict"], "spontaneous_cp_violation")
        self.assertEqual(result["minimum"]["method"], "vacuum_stability")
        self.assertEqual(result["minimum"]["value"], "-34")
        config["vevs"][0]["value"] = "1+I"
        result = classify_cp(self.single, config)
        self.assertEqual(result["verdict"], "cp_breaking_background")
        self.assertEqual(result["minimum"]["status"], "above_global_minimum")

    def test_point_round_trip(self):
        result = classify_cp(self.pair, example("cp_pair_config"))
        self.assertFalse(result["candidate"]["canonical_cp_invariant"])
        self.assertEqual(result["verdict"], "cp_conserving")
        point = ParameterPoint.from_report(json.loads(json.dumps(result)))
        self.assertEqual(point.point_id, result["point_id"])
        self.assertEqual(classify_cp(self.pair, point)["verdict"], "cp_conserving")

    def test_no_false_exclusion(self):
        config = example("classify_cp_explicit")
        for result in (
            classify_cp(self.pair, config, max_operations=1),
            classify_cp(self.pair, config, max_monomials=1),
            classify_cp(self.pair, dict(config, unspecified="independent"), max_candidates=1)
        ):
            self.assertIsNone(result["action_cp_invariant"])
            self.assertEqual(result["status"], "partial")
            self.assertEqual(result["verdict"], "undetermined")
            self.assertTrue(result["diagnostics"])

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_no_false_exclusion_for_a4(self):
        result = classify_cp(example("a4_triplet"), {})
        self.assertIsNone(result["action_cp_invariant"])
        self.assertEqual(result["status"], "partial")
        self.assertEqual(result["verdict"], "undetermined")
        self.assertTrue(result["diagnostics"])

    def test_syntax_errors(self):
        with self.assertRaises(ValueError):
            classify_cp(self.pair, {"assume_global_minimum":True})
        with self.assertRaises(ValueError):
            classify_cp(self.pair, {}, max_trials=0)


if __name__ == "__main__":
    unittest.main()
