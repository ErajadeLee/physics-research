# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Background masses, multiplicities and signed tree curvature."""
from copy import deepcopy
from importlib.resources import files
import json
import unittest

import numpy as np

from physics_core import Model, source_digest
from physics_core.background import BackgroundAction, background_spectrum
from physics_core.component_action import component_action_id


def _action(**changes):
    model = Model(dict(symmetries={"gauge": ["U(1)_Y"]}, fields=[
        dict(id="H", spin="scalar", y=2), dict(id="A", spin="weyl", y=-1),
        dict(id="B", spin="weyl", y=1), dict(id="C", spin="weyl", y=0)]))
    c = dict(fields=["x", "y"], real_symbols=["m2", "lam", "M"],
             scalar_terms=[[[2, 0], "m2/2"], [[0, 2], "m2/2"], [[4, 0], "lam/4"],
                           [[2, 2], "lam/2"], [[0, 4], "lam/4"]],
             weyl_fields=["A", "B", "C"],
             weyl_entries=[[0, 0, "x", "y"], [0, 1, "M", "0"], [1, 1, "x", "-y"]],
             scalar_generators={"Y": [[[0, 1, "-2"], [1, 0, "2"]]]})
    c.update(changes)
    return dict(task="export-rge", status="complete", model_id=model.model_id,
                structured_input=model.to_document(), family_id="toy",
                action_id=component_action_id(model.model_id, "toy", c), components=c)


PARAMS = {"m2": -2, "lam": 0.5, "M": 2}
GAUGE = {"Y": 0.3}
POINT = dict(parameters=PARAMS, gauge=GAUGE, background=[3, 4])


class BackgroundTests(unittest.TestCase):
    def test_radial_tree_and_singular_values(self):
        action = _action()
        report = background_spectrum(action, POINT)
        self.assertEqual(report["action_id"], action["action_id"])
        self.assertEqual(report["configuration_sha256"], source_digest(POINT))
        self.assertEqual(report["status"], "complete")
        self.assertEqual(report["potential"], -25 + 625/8)
        np.testing.assert_allclose(report["gradient"], [31.5, 42])
        np.testing.assert_allclose(report["hessian"], [[19.5, 12], [12, 26.5]])
        np.testing.assert_allclose(report["scalar_m2"], [10.5, 35.5])
        # Singular values of [[3+4i,2],[2,3-4i]] are |5 +/- 2|.
        np.testing.assert_allclose(report["weyl_m2"], [0, 9, 49])
        np.testing.assert_allclose(report["vector_m2"], [9])
        json.dumps(report, allow_nan=False)

    def test_gauge_tangents_and_orbit(self):
        evaluator = BackgroundAction(_action(), PARAMS, GAUGE)
        np.testing.assert_allclose(evaluator.tangents([3, 4]), [[-8], [6]])
        for key, values in evaluator.spectrum([3, 4]).items():
            np.testing.assert_allclose(values, evaluator.spectrum([0, 5])[key])
        tangent = evaluator.tangents([0, 2])
        np.testing.assert_allclose(evaluator.hessian([0, 2]) @ tangent, [[0], [0]])
        decoupled = BackgroundAction(_action(), PARAMS, {"Y": 0})
        np.testing.assert_allclose(decoupled.tangents([0, 2]), tangent)
        self.assertEqual(decoupled.spectrum([0, 2])["vector_m2"], [0.])

    def test_negative_scalar_and_unbroken_gauge_at_origin(self):
        evaluator = BackgroundAction(_action(), PARAMS, GAUGE)
        self.assertEqual(evaluator.spectrum([0, 0]),
                         dict(scalar_m2=[-2., -2.], weyl_m2=[0., 4., 4.], vector_m2=[0.]))
        self.assertEqual(evaluator.potential([0, 0]), 0.)

    def test_empty_potential_and_mass_matrix(self):
        evaluator = BackgroundAction(_action(scalar_terms=[], weyl_entries=[]), PARAMS, GAUGE)
        self.assertEqual(evaluator.potential([2, -1]), 0)
        self.assertEqual(evaluator.spectrum([2, -1])["weyl_m2"], [0., 0., 0.])
        np.testing.assert_array_equal(evaluator.hessian([2, -1]), np.zeros((2, 2)))

    def test_tadpole_and_cubic_with_zero_coordinates(self):
        evaluator = BackgroundAction(_action(scalar_terms=[[[1, 0], "3"], [[2, 1], "M"]]), PARAMS, GAUGE)
        x = [2., 0.]
        self.assertEqual(evaluator.potential(x), 6)
        np.testing.assert_array_equal(evaluator.gradient(x), [3., 8.])
        np.testing.assert_array_equal(evaluator.hessian(x), [[0., 8.], [8., 0.]])

    def test_supplied_background_and_couplings(self):
        for bad in [dict(parameters={}), dict(parameters={**PARAMS, "a": 1}),
                    dict(parameters={**PARAMS, "M": True}), dict(gauge={"Y": float("nan")}),
                    dict(gauge={}), dict(background=[True, 0]), dict(background=[1, "1"]),
                    dict(background=[1]), dict(background=[1, float("inf")]), dict(extra="reject")]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                background_spectrum(_action(), {**POINT, **bad})

    def test_id_and_expressions(self):
        for key in ["model_id", "family_id", "action_id", "status"]:
            action = deepcopy(_action())
            action[key] = "altered"
            with self.subTest(key=key), self.assertRaises(ValueError):
                BackgroundAction(action, PARAMS, GAUGE)
        for bad in [
                dict(fields=["x", "M"]), dict(scalar_terms=[[[2, 0], "bad()"]]),
                dict(scalar_terms=[[[1, 0], "x*lam"]]), dict(scalar_terms=[[[5, 0], "1"]]),
                dict(scalar_terms=[[[1, 0], "M"], [[1, 0], "3"]]),
                dict(weyl_entries=[[0, 1, "(m2+2)*x**2", "0"]]),
                dict(weyl_entries=[[1, 0, "x", "0"]]),
                dict(weyl_entries=[[0, 1, "x", "0"], [0, 1, "M", "0"]]),
                dict(scalar_generators={"Y": [[[0, 1, "2"]]]}),
                dict(scalar_generators={"Y": [[], []]}), dict(scalar_generators={})]:
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                BackgroundAction(_action(**bad), PARAMS, GAUGE)

    def test_sm_top_export_with_massless_spectators(self):
        from model_analysis import AnalysisSession

        def example(name):
            return json.loads(files("model_analysis").joinpath("examples", name+".json").read_text("utf8"))

        action = AnalysisSession(example("sm_fields")).export_rge(example("rg_sm_top"))
        evaluator = BackgroundAction(action, {"m2": -25, "lam": .25, "yt": .8},
                                     {"weak": .6, "Y": .4, "color": 1.1})
        s = evaluator.spectrum([0, 10, 0, 0])
        np.testing.assert_allclose(s["scalar_m2"], [0]*3+[50], atol=1e-12)
        np.testing.assert_allclose(s["vector_m2"], [0]*9+[9, 9, 13], atol=1e-12)
        np.testing.assert_allclose(s["weyl_m2"], [0]*39+[32]*6, atol=1e-12)
        # Check the Ward identity and a finite gauge rotation away from the minimum.
        x = np.array([1., 2., 3., 4.])
        np.testing.assert_allclose(evaluator.hessian(x) @ evaluator.tangents(x),
                                   evaluator.tangents(evaluator.gradient(x)), atol=1e-12)
        generator = np.einsum("ijk,i->jk", evaluator.generators, np.arange(12)/10)
        w, u = np.linalg.eigh(1j*generator)
        rotation = ((u*np.exp(-1j*w)) @ u.T.conj()).real
        rotated = evaluator.spectrum(rotation @ x)
        for key, values in evaluator.spectrum(x).items():
            np.testing.assert_allclose(rotated[key], values, rtol=1e-12, atol=1e-12)
