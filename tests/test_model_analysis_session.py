# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Public session contract and cross-stage cache isolation."""
from concurrent.futures import ThreadPoolExecutor
from copy import deepcopy
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from physics_core.model import Model
from model_analysis import breaking, lagrangian
from model_analysis.flavour import analyze_flavour
from model_analysis.session import AnalysisSession
from model_analysis.spectrum import spectrum_model


def example(name):
    path = Path(__file__).resolve().parents[1] / "model_analysis" / "examples" / (name + ".json")
    return json.loads(path.read_text(encoding="utf8"))


class SessionTests(unittest.TestCase):
    def setUp(self):
        self.document = example("spectrum_z2_fields")
        self.vev = example("spectrum_z2_vev")
        self.point = example("spectrum_z2_point")
        self.s = AnalysisSession(self.document)

    def test_shared_action_and_background_with_new_parameter_point(self):
        with patch.object(lagrangian, "compile_lagrangian", wraps=lagrangian.compile_lagrangian) as compile_action, \
             patch.object(breaking, "break_model", wraps=breaking.break_model) as shift:
            action = self.s.lagrangian()
            flavour = self.s.flavour()
            broken = self.s.break_model(self.vev)
            first = self.s.spectrum(self.vev, self.point)
            self.point["parameters"]["v"] = 4
            second = self.s.spectrum(self.vev, self.point)
            self.assertEqual(compile_action.call_count, 1)
            self.assertEqual(shift.call_count, 1)
        self.assertEqual(first["parameter_values"]["c_V_1"], "-2")
        self.assertEqual(second["parameter_values"]["c_V_1"], "-8")
        self.assertEqual(first["spectrum_configuration"]["parameters"]["v"], 2)
        for report in action, flavour, broken, first, second:
            self.assertEqual(report["status"], "complete")
            self.assertEqual(report["model_id"], self.s.model.model_id)
            self.assertEqual(report["source_model_sha256"], self.s.model.source_model_sha256)
        self.assertEqual(self.s.cache_info(), {
            "lagrangian": dict(hits=2, misses=1, entries=1),
            "breaking": dict(hits=2, misses=1, entries=1),
        })

    def test_standalone_calls_accept_common_model(self):
        model = Model.from_document(self.document)
        self.assertIs(AnalysisSession(model).model, model)
        for report in (lagrangian.compile_lagrangian(model), analyze_flavour(model),
                       breaking.break_model(model, self.vev), spectrum_model(model, self.vev, self.point)):
            self.assertEqual(report["model_id"], model.model_id)
            self.assertEqual(report["source_model_sha256"], model.source_model_sha256)
        self.assertEqual(Model.from_report(self.s.lagrangian()).model_id, model.model_id)

    def test_reports_and_constructor_input_cannot_mutate_cache(self):
        original = deepcopy(self.vev)
        self.document["fields"].clear()
        self.s.model.to_document()["fields"].clear()
        self.s.lagrangian()["local_terms"].clear()
        self.s.lagrangian()["structured_input"]["fields"].clear()
        self.s.break_model(self.vev)["breaking_input"].clear()
        self.s.break_model(self.vev)["broken_lagrangian"].clear()
        self.assertEqual(self.vev, original)
        self.assertTrue(self.s.lagrangian()["local_terms"])
        self.assertTrue(self.s.lagrangian()["structured_input"]["fields"])
        self.assertEqual(self.s.break_model(self.vev)["breaking_input"], original)
        self.assertTrue(self.s.break_model(self.vev)["broken_lagrangian"])
        self.s.cache_info()["lagrangian"]["entries"] = 99
        self.assertEqual(self.s.cache_info()["lagrangian"]["entries"], 1)
        with self.assertRaises(AttributeError):
            self.s.model = None

    def test_background_and_budgets_invalidate_only_matching_stage(self):
        self.s.lagrangian(max_monomials=20000)
        self.s.break_model(self.vev)
        self.vev["vevs"][0]["amplitude"] = "u"
        changed = self.s.break_model(self.vev)
        self.assertEqual(changed["vev_parameters"][0]["id"], "u")
        self.s.break_model(self.vev, max_candidates=10)
        self.s.break_model(self.vev, max_monomials=20001)
        self.assertEqual(self.s.cache_info(), {
            "lagrangian": dict(hits=3, misses=2, entries=2),
            "breaking": dict(hits=0, misses=4, entries=4),
        })
        with self.assertRaises(ValueError):
            self.s.break_model({"vevs": tuple(self.vev["vevs"])})
        for value in (True, 20000.0, 0):
            with self.assertRaises(ValueError):
                self.s.lagrangian(max_monomials=value)
        with self.assertRaises(TypeError):
            self.s.break_model(self.vev, max_monomial=99)

    def test_no_partial_action_or_broken_report_is_reused(self):
        for _ in range(2):
            self.assertEqual(self.s.lagrangian(max_monomials=1)["status"], "partial")
        self.assertEqual(self.s.cache_info()["lagrangian"], dict(hits=0, misses=2, entries=0))
        for _ in range(2):
            self.assertEqual(self.s.break_model(self.vev, max_discrete_elements=1)["status"], "partial")
        self.assertEqual(self.s.cache_info()["breaking"], dict(hits=0, misses=2, entries=0))
        self.assertEqual(self.s.break_model(self.vev)["status"], "complete")
        self.assertEqual(self.s.cache_info()["lagrangian"], dict(hits=2, misses=3, entries=1))

    def test_eviction_and_reset(self):
        session = AnalysisSession(self.s.model, capacity=2)
        for limit in [100, 101, 100, 102, 101]:
            session.lagrangian(max_monomials=limit)
        self.assertEqual(session.cache_info()["lagrangian"], dict(hits=1, misses=4, entries=2))
        session.clear_cache()
        self.assertEqual(session.cache_info(), self.s.cache_info())
        for capacity in (0, False, 1.5):
            with self.assertRaises(ValueError):
                AnalysisSession(self.document, capacity=capacity)

    def test_concurrent_requests_compile_once(self):
        with ThreadPoolExecutor(max_workers=3) as pool:
            reports = list(pool.map(self.s.break_model, [self.vev] * 4))
        self.assertEqual(self.s.cache_info()["breaking"], dict(hits=3, misses=1, entries=1))
        self.assertEqual(self.s.cache_info()["lagrangian"], dict(hits=0, misses=1, entries=1))
        self.assertEqual(reports[0], reports[-1])
        self.assertIsNot(reports[0]["vevs"], reports[-1]["vevs"])

    def test_chain_compiler_used_only_for_dynamics(self):
        uv = {"groups": [], "fields": [{"id": "S", "spin": "scalar", "reality": "real"}]}
        ir = Model({"groups": [], "fields": [{"id": "T", "spin": "scalar", "reality": "real"}]})
        session = AnalysisSession(uv)
        report = session.chains(ir)
        self.assertEqual(report["status"], "found")
        self.assertEqual(report["uv_model_id"], session.model.model_id)
        self.assertEqual(report["ir_model_id"], ir.model_id)
        self.assertEqual(session.cache_info()["lagrangian"]["misses"], 0)
        parameters = {row["coefficient"]: int(len(row["factors"]) == 1)
                      for row in session.lagrangian()["local_terms"] if row["kind"] == "scalar_potential"}
        report = session.chains(ir, {"dynamics": {"parameters": parameters}})
        self.assertEqual(report["solutions"][0]["dynamics"][0]["result"]["status"], "complete")
        self.assertEqual(session.cache_info()["lagrangian"], dict(hits=1, misses=1, entries=1))

    def test_external_finite_group_data_checked_before_cache_hit(self):
        with TemporaryDirectory() as root:
            source = Path(__file__).resolve().parents[1] / "physics_core" / "data" / "BundledFiniteGroups.json"
            path = Path(root) / "groups.json"
            path.write_bytes(source.read_bytes())
            document = example("a4_triplet")
            document["groups"][0]["data_file"] = str(path)
            session = AnalysisSession(document)
            model_id = session.lagrangian()["model_id"]
            self.assertEqual(session.cache_info()["lagrangian"]["entries"], 1)
            path.write_bytes(path.read_bytes() + b" ")
            with self.assertRaisesRegex(ValueError, "data changed"):
                session.lagrangian()
            self.assertEqual(session.cache_info()["lagrangian"]["hits"], 0)
            self.assertNotEqual(AnalysisSession(document).model.model_id, model_id)


if __name__ == "__main__":
    unittest.main()
