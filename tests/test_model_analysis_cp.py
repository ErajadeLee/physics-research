"""Independent fixed-X tests in component, matrix and background coordinates."""
from pathlib import Path
import json
import os
import unittest

from model_analysis import AnalysisSession
from model_analysis.generalized_cp import analyze_cp
from physics_core import Model, Basis, ParameterPoint, read_model_document


EXAMPLES = Path(__file__).resolve().parents[1] / "model_analysis" / "examples"


def example(name):
    return read_model_document(EXAMPLES / (name + ".json"))


class CPTests(unittest.TestCase):
    def setUp(self):
        self.pair = Model(example("cp_pair"))
        self.config = example("cp_pair_config")

    def test_swap_not_canonical_cp_shared_point(self):
        s = AnalysisSession(self.pair)
        result = analyze_cp(s, self.config)
        self.assertEqual(result["status"], "complete")
        self.assertTrue(result["cp_invariant"])
        self.assertFalse(result["canonical_cp_invariant"])
        self.assertEqual(result["canonical_test"]["mismatches"], 2)
        self.assertTrue(result["vacuum_invariant"])
        self.assertTrue(result["cp_square"]["flavour_identity"])
        self.assertEqual(result["topological_couplings_set_to_zero"], ["theta_self_Q"])
        point = ParameterPoint.from_report(json.loads(json.dumps(result)))
        self.assertEqual(point.point_id, result["point_id"])
        self.assertEqual(point.background_id, result["background_id"])
        canonical = analyze_cp(s, point)
        self.assertFalse(canonical["cp_invariant"])
        self.assertEqual(canonical["point_id"], result["point_id"])
        self.assertNotEqual(canonical["cp_configuration_sha256"], result["cp_configuration_sha256"])
        self.assertEqual(analyze_cp(s, point, X=self.config["X"]), result)
        self.assertEqual(s.cache_info()["lagrangian"]["hits"], 2)

    def test_basis_covariance_complex_change_of_basis(self):
        # old S = diag(i,1) new S. M' = U^dagger M U,
        # X' = U^dagger X U*, v' = U^dagger v.
        config = self.config
        config["X"]["S"] = [[0, "-I"], ["-I", 0]]
        config["matrices"][0]["matrix"] = [[2, 1], [1, 2]]
        config["vevs"][0]["value"] = "1-I"
        result = analyze_cp(self.pair, config)
        self.assertTrue(result["canonical_cp_invariant"])
        self.assertTrue(result["cp_invariant"])
        self.assertTrue(result["vacuum_invariant"])
        self.assertTrue(result["cp_square"]["iteration_verified"])
        self.assertEqual(result["linear_transform_id"],
                         Basis(self.pair).transform(config["X"]).transform_id)

    def test_quartic_breaks_swap_but_not_its_square(self):
        self.config["parameters"] = {"c_V_5": 1}
        report = analyze_cp(self.pair, self.config)
        self.assertFalse(report["cp_invariant"])
        mismatch = report["test"]["first_mismatch"]
        self.assertEqual(len(mismatch["components"]), 4)
        self.assertTrue(report["cp_square"]["action_invariant"])

    def test_direct_background_distinct_from_action(self):
        self.config["vevs"].pop()
        report = analyze_cp(self.pair, self.config)
        self.assertTrue(report["cp_invariant"])
        self.assertFalse(report["vacuum_invariant"])
        self.assertEqual(len(report["background"]["mismatches"]), 2)

    def test_fourth_order_map_on_components(self):
        self.config["X"]["S"] = [[0, 1], [-1, 0]]
        self.config["matrices"][0]["matrix"] = [[2, 0], [0, 2]]
        report = analyze_cp(self.pair, self.config)
        self.assertTrue(report["cp_invariant"])
        self.assertFalse(report["vacuum_invariant"])
        self.assertFalse(report["cp_square"]["flavour_identity"])
        self.assertEqual(report["cp_square"]["flavour"], [["-1", "0"], ["0", "-1"]])

    def test_real_rotations_and_affine_subspace(self):
        doc = {"groups": [], "fields": [{"id": "R", "spin": "scalar", "reality": "real", "flavours": 2}]}
        x = {"R": [["1/sqrt(2)", "1/sqrt(2)"], ["-1/sqrt(2)", "1/sqrt(2)"]]}
        config = {"real_symbols": ["m"], "unspecified": "zero", "X": x,
                  "matrices": [{"factors": ["R", "R"], "matrix": [["m", 0], [0, "m"]]}]}
        result = analyze_cp(doc, config)
        self.assertTrue(result["cp_invariant"])
        self.assertEqual(result["interpretation"], "common_identity")
        self.assertEqual(result["cp_square"]["flavour"], [["0", "1"], ["-1", "0"]])
        config["matrices"][0]["matrix"][0][0] = "2*m"
        result = analyze_cp(doc, config)
        self.assertFalse(result["cp_invariant"])
        self.assertFalse(result["cp_square"]["action_invariant"])
        self.assertTrue(result["cp_square"]["iteration_verified"])
        with self.assertRaisesRegex(ValueError, "real orthogonal"):
            analyze_cp(doc, X={"R": [["I", 0], [0, 1]]})

    def test_real_triplet_needs_its_weight_basis_reality_map(self):
        doc = {"groups": [{"id": "weak", "kind": "lie", "family": "A", "rank": 1},
                          {"id": "Y", "kind": "u1"}],
               "fields": [{"id": "H", "spin": "scalar", "reps": {"weak": [1], "Y": "1/2"}},
                          {"id": "T", "spin": "scalar", "reps": {"weak": [2], "Y": 0}, "reality": "real"}]}
        config = {"X": {"T": [[-1]]}, "vevs": [{"field": "T", "indices": [1, 0], "value": "I"}]}
        result = analyze_cp(doc, config)
        self.assertTrue(result["cp_invariant"])
        self.assertFalse(result["canonical_cp_invariant"])
        self.assertTrue(result["vacuum_invariant"])
        self.assertEqual(result["compact_generator_signs"]["weak"], {"K0": -1, "R0": 1, "I0": -1})
        config["vevs"][0]["value"] = 1
        with self.assertRaisesRegex(ValueError, "reality"):
            analyze_cp(doc, config)

    def test_cyclic_cubic_requires_a_phase(self):
        doc = {"groups": [{"id": "Z3", "kind": "cyclic", "order": 3, "role": "global"}],
               "fields": [{"id": "S", "spin": "scalar", "reps": {"Z3": 1}}]}
        report = analyze_cp(doc, {"parameters": {"c_V_2": "I"}, "X": {"S": [[-1]]}})
        self.assertTrue(report["cp_invariant"])
        self.assertFalse(report["canonical_cp_invariant"])

    def test_weyl_phase_and_fermion_parity(self):
        doc = {"groups": [], "fields": [{"id": "N", "spin": "weyl"}]}
        report = analyze_cp(doc, {"parameters": {"c_M_1": "I"}, "X": {"N": [["I"]]}})
        self.assertTrue(report["cp_invariant"])
        self.assertFalse(report["canonical_cp_invariant"])
        self.assertEqual(report["cp_square"]["flavour"], [["1"]])
        self.assertEqual(report["cp_square"]["including_spin"], [["-1"]])
        doc["fields"].append({"id": "R", "spin": "weyl", "chirality": "right"})
        report = analyze_cp(doc, {"parameters": {"c_M_1": 1, "c_M_2": 1, "c_M_3": 1}})
        self.assertTrue(report["cp_invariant"])
        self.assertTrue(report["cp_square"]["iteration_verified"])

    def test_sm_complex_yukawa_has_rephasing_cp(self):
        config = example("cp_sm_rephase_config")
        report = analyze_cp(example("sm_fields"), config)
        self.assertTrue(report["cp_invariant"])
        self.assertFalse(report["canonical_cp_invariant"])
        self.assertTrue(report["vacuum_invariant"])
        self.assertEqual(report["free_symbols"], ["c_V_1", "c_V_2"])

    def test_partial_or_unknown_cannot_claim_cp(self):
        for doc, limits in [(self.pair, {"max_operations": 1}), (self.pair, {"max_monomials": 1}),
                            (self.pair, {"max_flavour_generators": 1})]:
            with self.subTest(limits=limits):
                report = analyze_cp(doc, **limits)
                self.assertEqual(report["status"], "partial")
                self.assertIsNone(report["cp_invariant"])
                self.assertIsNone(report["canonical_cp_invariant"])
                self.assertTrue(report["diagnostics"])

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_a4_cp_unknown(self):
        report = analyze_cp(example("a4_triplet"))
        self.assertEqual(report["status"], "partial")
        self.assertIsNone(report["cp_invariant"])
        self.assertIsNone(report["canonical_cp_invariant"])
        self.assertTrue(report["diagnostics"])

    def test_invalid_configuration(self):
        for bad in [{"X": {"S": [[1, 0], [1, 0]]}}, {"X": {"S": [[1]]}}, {"X": {"H": [[1]]}},
                    {"X": {"S": [[0, 1.0], [1, 0]]}}, {"parameters": {"theta_self_Q": 1}},
                    {"rotations": {}}, {"vevs": [{"field": "unknown", "value": 1}]}]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                analyze_cp(self.pair, bad)
        with self.assertRaises(ValueError):
            analyze_cp(self.pair, self.config, X={})
        with self.assertRaises(ValueError):
            analyze_cp(self.pair, max_operations=False)
        with self.assertRaises(ValueError):
            analyze_cp(self.pair, ParameterPoint(example("sm_fields")))


if __name__ == "__main__":
    unittest.main()
