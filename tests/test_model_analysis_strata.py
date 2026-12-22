# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact univariate flavour rank certificates and their failure boundaries."""
from copy import deepcopy
import json
from pathlib import Path
import unittest

import sympy as sp

from physics_core import Basis, Model, ParameterPoint
from model_analysis.session import AnalysisSession
from model_analysis.strata import analyze_strata


def example(name):
    path = Path(__file__).resolve().parents[1] / "model_analysis" / "examples" / (name + ".json")
    return json.loads(path.read_text(encoding="utf8"))


def line(matrix):
    config = example("strata_pair")
    config["matrices"][0]["matrix"] = matrix
    return config


class StrataTests(unittest.TestCase):
    def setUp(self):
        self.doc = example("flavour_pair")
        self.config = example("strata_pair")
        self.session = AnalysisSession(self.doc)

    def assertCertified(self, report):
        self.assertEqual(report["status"], "complete", report["diagnostics"])
        self.assertTrue(report["certificate"]["all_candidates_checked"])
        self.assertTrue(report["common"]["kernel_verified"])
        self.assertNotIn("lie_algebra", report["generic"])
        self.assertEqual(report["generic"]["excluded_values"],
                         [r["value"] for r in report["special_points"]])
        self.assertEqual(Basis.from_report(report).basis_id, report["basis_id"])
        self.assertEqual(json.loads(json.dumps(report)), report)
        for point in report["special_points"]:
            self.assertTrue(point["kernel_verified"])
            self.assertTrue(point["action"]["closure_verified"])
            self.assertGreater(point["rank_drop"], 0)
            self.assertEqual(point["dimension"], report["generic"]["dimension"] + point["rank_drop"])

    def test_rank_drop_with_gauge_quotient_and_cross_check(self):
        model = self.session.model
        self.session.lagrangian()
        family = ParameterPoint.from_document(model, self.config)
        report = analyze_strata(self.session, family)
        self.assertCertified(report)
        self.assertEqual(report["model_id"], model.model_id)
        self.assertEqual(report["source_model_sha256"], model.source_model_sha256)
        self.assertEqual(report["family_id"], family.point_id)
        self.assertEqual(report["generic"]["gauge_dimension"], 1)
        self.assertEqual(report["generic"]["dimension"], 1)
        self.assertEqual(report["common"]["action"]["lie_algebra"], "u(1)")
        self.assertTrue(report["generic"]["coincides_with_common"])
        point, = report["special_points"]
        self.assertEqual((point["value"], point["multiplicity"]), ("1", 2))
        self.assertEqual(point["action"]["lie_algebra"], "su(2)")
        self.assertEqual(len(point["action"]["generators"]), 3)
        self.assertTrue(point["action"]["structure_constants"])
        self.assertNotEqual(point["point_id"], family.point_id)
        self.assertEqual(ParameterPoint(model, point["configuration"]).point_id, point["point_id"])
        replay = self.session.flavour(point["configuration"])
        self.assertEqual(replay["action"]["lie_algebra"], point["action"]["lie_algebra"])
        self.assertEqual(self.session.cache_info()["lagrangian"], dict(hits=2, misses=1, entries=1))

    def test_st_common_independent_coefficients_and_replay(self):
        session = AnalysisSession(example("st_symmetry_fields"))
        config = example("strata_st")
        report = session.strata(config)
        self.assertCertified(report)
        self.assertEqual(report["independent_mode"], "common")
        self.assertEqual(len(report["independent_symbols"]), 84)
        self.assertEqual(report["common"]["action"]["lie_algebra"], "u(1)")
        self.assertEqual(report["generic"]["dimension"], 1)
        self.assertEqual(report["generic"]["rank"], 47)
        point, = report["special_points"]
        self.assertEqual((point["value"], point["rank"], point["dimension"]), ("0", 46, 2))
        self.assertEqual(point["action"]["lie_algebra"], "u(1) + u(1)")
        self.assertEqual(point["configuration"],
                         {"parameters": {"c_V_10": "0"}, "unspecified": "independent"})
        replay = session.flavour(point["configuration"])
        self.assertEqual(replay["action"]["lie_algebra"], point["action"]["lie_algebra"])
        self.assertEqual(session.flavour({"parameters": {"c_V_10": "1"}})["action"]["dimension"], 1)
        config.pop("independent_mode")
        self.assertEqual(ParameterPoint(session.model, config).point_id, report["family_id"])
        self.assertEqual(session.strata(config)["status"], "partial")
        self.assertEqual(session.cache_info()["lagrangian"]["misses"], 1)

    def test_witness_reconstructs_maximal_minor(self):
        report = analyze_strata(Model(self.doc), self.config)
        self.assertCertified(report)
        proof = report["certificate"]
        t = sp.Symbol("t", real=True)
        matrix = sp.SparseMatrix(proof["rows"], proof["columns"],
                                 {(i, j): sp.sympify(v, locals={"t": t}) for i, j, v in proof["entries"]})
        self.assertEqual(matrix.rank(), proof["generic_rank"])
        minor = matrix.extract(proof["minor_rows"], proof["minor_columns"]).det()
        self.assertEqual(sp.expand(minor - sp.sympify(proof["minor"], locals={"t": t})), 0)
        self.assertEqual(matrix.subs(t, 1).rank(), 0)
        self.assertEqual(matrix.subs(t, 2).rank(), 2)

    def test_common_stabilizer_can_be_smaller_and_minor_zero_spurious(self):
        report = analyze_strata(Basis(self.doc), example("strata_rotating"))
        self.assertCertified(report)
        self.assertEqual(report["common"]["dimension"], 0)
        self.assertEqual(report["generic"]["dimension"], 1)
        self.assertFalse(report["generic"]["coincides_with_common"])
        self.assertEqual(report["special_points"], [])
        # This pencil admits different choices of minor. Every real zero
        # of the selected minor must have survived a full-matrix check.
        for candidate in report["certificate"]["candidates"]:
            self.assertEqual(candidate["rank_drop"], 0)
        varying = analyze_strata(self.session, line([["t", "t-1"], ["t-1", 0]]))
        self.assertCertified(varying)
        self.assertTrue(varying["certificate"]["candidates"])
        self.assertEqual(varying["special_points"], [])

    def test_conjugate_algebraic_points_from_rational_input(self):
        report = analyze_strata(example("strata_triplet_model"), example("strata_triplet"))
        self.assertCertified(report)
        self.assertEqual(report["generic"]["excluded_values"], ["-sqrt(2)", "sqrt(2)"])
        self.assertEqual(report["generic"]["dimension"], 2)
        for point in report["special_points"]:
            self.assertEqual(point["dimension"], 4)
            self.assertEqual(point["action"]["lie_algebra"], "u(1) + su(2)")

    def test_algebraic_coefficient_and_complex_hermitian_matrix(self):
        config = line([[1, "I*(t-sqrt(2))"], ["-I*(t-sqrt(2))", 1]])
        report = analyze_strata(self.session, config)
        self.assertCertified(report)
        self.assertEqual(report["generic"]["excluded_values"], ["sqrt(2)"])
        self.assertEqual(report["special_points"][0]["action"]["lie_algebra"], "su(2)")

    def test_three_distinct_real_enhancements(self):
        triple = AnalysisSession(example("strata_triplet_model"))
        config = line([["t", 0, 0], [0, 1, 0], [0, 0, "-t"]])
        report = analyze_strata(triple, config)
        self.assertCertified(report)
        self.assertEqual(report["generic"]["excluded_values"], ["-1", "0", "1"])
        self.assertEqual(len({p["point_id"] for p in report["special_points"]}), 3)
        partial = analyze_strata(triple, config, max_candidates=2)
        self.assertEqual(partial["status"], "partial")
        self.assertFalse(partial["certificate"]["all_candidates_checked"])
        self.assertIsNone(partial["generic"])
        self.assertIn("max_candidates", partial["diagnostics"][0])

    def test_zero_rank_with_and_without_kinetic_generators(self):
        symmetric = analyze_strata(self.session, line([["t", 0], [0, "t"]]))
        self.assertCertified(symmetric)
        self.assertEqual(symmetric["certificate"]["minor"], "1")
        self.assertEqual(symmetric["generic"]["rank"], 0)
        self.assertEqual(symmetric["generic"]["dimension"], 3)
        config = {"real_symbols": ["t"], "unspecified": "zero", "parameters": {"c_V_1": "t"}}
        trivial = analyze_strata(example("spectrum_z2_fields"), config)
        self.assertCertified(trivial)
        self.assertEqual(trivial["certificate"]["columns"], 0)
        self.assertEqual(trivial["generic"]["dimension"], 0)
        self.assertEqual(trivial["special_points"], [])

    def test_incomplete_input_or_resource_limit_has_no_generic_claim(self):
        for options in ({"max_monomials": 1}, {"max_entries": 1}, {"max_operations": 1},
                        {"max_flavour_generators": 1}, {"max_degree": 1}):
            with self.subTest(options=options):
                report = analyze_strata(self.session, self.config, **options)
                self.assertEqual(report["status"], "partial")
                self.assertTrue(report["diagnostics"])
                self.assertIsNone(report["generic"])
        for config in (None, {"real_symbols": ["t", "u"]}, {"real_symbols": ["t"]}):
            report = analyze_strata(self.session, config)
            self.assertEqual(report["status"], "partial")
            self.assertTrue(report["diagnostics"])
            self.assertIsNone(report["generic"])

    def test_rejects_non_affine_ambiguous_or_invalid_requests(self):
        for config in (line([[1, 0], [0, "t*t"]]), line([[1, 0], [0, "1/t"]]),
                       line([[0.5, 0], [0, "t"]]), dict(self.config, rotations={}),
                       dict(self.config, independent_mode="generic")):
            with self.assertRaises(ValueError):
                analyze_strata(self.session, config)
        with self.assertRaises(ValueError):
            analyze_strata(self.session, self.config, max_degree=True)
        with self.assertRaises(ValueError):
            analyze_strata(self.session, self.config, max_candidates=0)
        unrelated = ParameterPoint(Model(example("strata_triplet_model")), example("strata_triplet"))
        with self.assertRaises(ValueError):
            analyze_strata(self.session, unrelated)

    def test_returned_configuration_and_generator_mutation_isolated(self):
        original = deepcopy(self.config)
        report = analyze_strata(self.session, self.config)
        report["configuration"]["matrices"].clear()
        report["special_points"][0]["action"]["generators"].clear()
        self.assertEqual(original, self.config)
        repeat = analyze_strata(self.session, self.config)
        self.assertEqual(len(repeat["special_points"][0]["action"]["generators"]), 3)


if __name__ == "__main__":
    unittest.main()
