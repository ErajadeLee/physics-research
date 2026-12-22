# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Generic quotient dimensions, affine slices and incomplete evidence."""
import json
from pathlib import Path
import unittest
from unittest.mock import patch

from physics_core import Basis, ParameterPoint
from model_analysis.parameter_count import analyze_parameter_count
from model_analysis.session import AnalysisSession


def example(name):
    file = Path(__file__).resolve().parents[1] / "model_analysis" / "examples" / (name + ".json")
    return json.loads(file.read_text(encoding="utf-8"))


class ParameterCountTests(unittest.TestCase):
    def assert_count(self, report, real, group, stabilizer, expected):
        self.assertEqual(report["status"], "complete", report["diagnostics"])
        self.assertEqual(report["real_parameters"], real)
        self.assertEqual(report["basis_dimension"], group)
        self.assertEqual(report["generic_stabilizer_dimension"], stabilizer)
        self.assertEqual(report["orbit_dimension"], group-stabilizer)
        self.assertEqual(report["physical_parameters"], expected)
        self.assertEqual(report["physical_parameters_bounds"], [expected, expected])
        json.dumps(report, allow_nan=False)

    def test_sm_yukawa_and_full(self):
        session = AnalysisSession(example("sm_fields"))
        quarks = example("count_sm_quarks")
        r = analyze_parameter_count(session, quarks)
        self.assert_count(r, 36, 27, 1, 10)
        self.assertEqual(r["coefficient_inventory"]["yukawa"], {"real": 0, "complex": 18})
        self.assertEqual(len(r["proof"]["witness"]), 36)
        self.assert_count(analyze_parameter_count(session, dict(quarks, basis_blocks=[])), 36, 0, 0, 36)
        leptons = {"fields": ["L", "ec", "Phi"], "kinds": ["yukawa"], "basis_blocks": ["L", "ec"]}
        r = analyze_parameter_count(session, leptons)
        self.assert_count(r, 18, 18, 3, 3)
        self.assertEqual(r["proof"]["common_stabilizer_dimension"], 1)
        self.assertEqual(r["proof"]["singular_value_bounds"][0]["singular_values"], 3)
        self.assert_count(analyze_parameter_count(session), 56, 46, 5, 15)

    def test_scotogenic_full_local(self):
        for model, real, dim, n in [("ma_symmetry_fields", 92, 56, 38),
                                     ("st_symmetry_fields", 86, 49, 39)]:
            with self.subTest(model=model):
                self.assert_count(analyze_parameter_count(example(model)), real, dim, 2, n)

    def test_symmetric_majorana_and_real_scalar(self):
        self.assert_count(analyze_parameter_count(example("flavour_neutral")), 12, 9, 0, 3)
        m = {"groups": [], "fields": [{"id": "R", "spin": "scalar", "reality": "real", "flavours": 3}]}
        self.assert_count(analyze_parameter_count(m, {"operator_dimensions": [2]}), 6, 3, 0, 3)
        self.assert_count(analyze_parameter_count({"groups": [], "fields": []}), 0, 0, 0, 0)

    def test_hermitian_matrices_and_gauge_fixed_slice(self):
        m = Basis(example("flavour_pair"))
        full = analyze_parameter_count(m, example("count_pair_general"))
        self.assert_count(full, 4, 4, 2, 2)
        self.assertEqual(full["proof"]["common_stabilizer_dimension"], 1)
        diagonal = analyze_parameter_count(m, example("count_pair_diagonal"))
        self.assert_count(diagonal, 2, 4, 2, 2)
        self.assertEqual(diagonal["saturation_dimension_bounds"], [4, 4])
        self.assert_count(analyze_parameter_count(m), 13, 4, 1, 10)
        for n in (2, 3):
            model = example("flavour_pair")
            model["fields"][0]["flavours"] = n
            with self.subTest(n=n):
                self.assert_count(analyze_parameter_count(model, {"operator_dimensions": [2]}), n*n, n*n, n, n)

    def test_constraint_dependencies_and_fixed_point(self):
        model = example("flavour_pair")
        c = example("count_pair_diagonal")
        c["matrices"][0]["matrix"] = [["x+y", 0], [0, "x+y"]]
        self.assert_count(analyze_parameter_count(model, c), 1, 4, 4, 1)
        c["matrices"][0]["matrix"] = [[1, 0], [0, 2]]
        basis = Basis(model)
        point = ParameterPoint(basis, c)
        self.assert_count(analyze_parameter_count(basis, point), 0, 4, 2, 0)
        with self.assertRaises(ValueError):
            analyze_parameter_count(example("flavour_neutral"), point)

    def test_field_filter_can_cut_across_a_mixing_block(self):
        m = example("flavour_pair")
        m["fields"] = [dict(m["fields"][0], id=name, flavours=1) for name in ("A", "B")]
        # The orbit of A†A leaves the one-species slice, so it does not remove
        # either of the mass and quartic magnitudes from that slice.
        self.assert_count(analyze_parameter_count(m, {"fields": ["A"]}), 2, 4, 2, 2)

    def test_degenerate_probe_not_a_generic_rank_claim(self):
        with patch("model_analysis.parameter_count.sha256") as fake:
            fake.return_value.hexdigest.return_value = "0003e7"  # force the origin
            m = example("flavour_pair")
            c = example("count_pair_diagonal")
            r = analyze_parameter_count(m, c)
            self.assert_count(r, 2, 4, 2, 2)
            self.assertEqual(r["proof"]["witness_orbit_dimension"], 0)
            self.assertEqual(r["proof"]["symbolic_ranks"]["orbit"], 2)
            m["fields"][0]["flavours"] = 3
            c["matrices"][0]["matrix"] = [["x", 0, 0], [0, "y", 0], [0, 0, 0]]
            r = analyze_parameter_count(m, c)
            self.assertEqual(r["status"], "partial")
            self.assertIsNone(r["physical_parameters"])
            self.assertIsNone(r["orbit_dimension"])
            self.assertEqual(r["orbit_dimension_bounds"], [0, 6])

    def test_validation_and_work_limits(self):
        m = example("flavour_pair")
        for cfg in [{"basis_blocks": ["N"]}, {"fields": ["S", "S"]}, {"fields": "S"},
                    {"operator_dimensions": [True]}, {"operator_dimensions": [5]}, {"kinds": ["mass"]},
                    {"vevs": []}, {"parameters": {"c_V_1": 0.2}}, {"max_loop": 2}]:
            with self.subTest(cfg=cfg), self.assertRaises(ValueError):
                analyze_parameter_count(m, cfg)
        for kw in [{"max_operations": 1}, {"max_flavour_generators": 2}, {"max_monomials": 1}]:
            with self.subTest(kw=kw):
                r = analyze_parameter_count(m, **kw)
                self.assertEqual(r["status"], "partial")
                self.assertIsNone(r["physical_parameters"])
                self.assertTrue(r["diagnostics"])
        with self.assertRaises(ValueError):
            analyze_parameter_count(m, max_entries=False)


if __name__ == "__main__":
    unittest.main()
