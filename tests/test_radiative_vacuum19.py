# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Independent analytic checks of the fixed-scale one-loop search."""
from copy import deepcopy
import json
import math
import unittest

from physics_core import Model
from physics_core.component_action import component_action_id
from quantum_analysis.radiative_vacuum import radiative_vacuum


def toy(terms, n=1, charged=False):
    if charged:
        model = Model(dict(symmetries={"gauge": ["U(1)_Y"]},
                           fields=[dict(id="S", spin="scalar", y=1), dict(id="N", spin="weyl", y=0)]))
    else:
        model = Model(dict(schema=2, groups=[], fields=[
            dict(id=f"S{i}", spin="scalar", reality="real") for i in range(n)]))
    c = dict(fields=[f"phi{i}" for i in range(n)], real_symbols=[], scalar_terms=terms,
             weyl_fields=["N"] if charged else [], weyl_entries=[[0, 0, "3", "4"]] if charged else [],
             scalar_generators={"Y": [[[0, 1, "-1"], [1, 0, "1"]]]} if charged else {})
    return dict(task="export-rge", status="complete", model_id=model.model_id,
                structured_input=model.to_document(), family_id="toy",
                action_id=component_action_id(model.model_id, "toy", c), components=c)


def config(**kwargs):
    return {**dict(parameters={}, gauge={}, starts=[[1]], bounds=[[-2, 2]], scale=2), **kwargs}


class RadiativeVacuumTests(unittest.TestCase):
    def test_quartic_shift_and_analytic_stationarity(self):
        action = toy([[[2], "-1/2"], [[4], "1/4"]])
        inputs = config(starts=[[1], [-1]], tol=1e-9)
        old = deepcopy(inputs)
        r = radiative_vacuum(action, inputs)
        self.assertEqual(inputs, old)
        self.assertEqual(r["status"], "complete")
        self.assertEqual(r["scope"]["global_minimum"], "not_established")
        self.assertEqual(r["scope"]["parity"], "not_established")
        self.assertEqual(r["scheme"], "MS-bar")
        self.assertEqual(r["gauge"], "Landau")
        self.assertEqual(len(r["candidates"]), 2)
        self.assertLess(r["best"]["potential"], r["starts"][0]["potential"])
        for row in r["candidates"]:
            x, = row["background"]
            self.assertGreater(abs(x), 1)
            m2 = 3*x*x - 1
            L = math.log(m2/4)
            g = x**3-x + 6*x*m2*(L-1)/(32*math.pi**2)
            h = m2 + (6*m2*(L-1)+36*x*x*L)/(32*math.pi**2)
            self.assertAlmostEqual(g, 0., places=8)
            self.assertAlmostEqual(h, row["curvature_eigenvalues"][0], places=6)
            self.assertAlmostEqual(row["potential"], r["best"]["potential"], places=13)
            self.assertTrue(row["stable"])
        json.dumps(r, allow_nan=False)

    def test_frozen_tachyon_excluded_even_with_positive_slice_hessian(self):
        action = toy([[[2, 0], "1/2"], [[0, 2], "-1/2"]], 2)
        r = radiative_vacuum(action, config(starts=[[0, 0]], bounds=[[-1, 1], [0, 0]]))
        self.assertEqual(r["status"], "partial")
        self.assertIsNone(r["best"])
        p = r["best_real"]
        self.assertTrue(p["stationary"])
        self.assertFalse(p["stable"])
        self.assertTrue(r["scope"]["restricted"])
        self.assertEqual(r["varied_indices"], [0])
        self.assertEqual(p["tachyonic"], ["scalar_0"])
        self.assertAlmostEqual(p["loop_imag"], 1/(64*math.pi))
        self.assertAlmostEqual(p["curvature_eigenvalues"][0], 1.)

    def test_mixed_hessian(self):
        action = toy([[[2, 0], "2"], [[0, 2], "1"], [[1, 1], "1"]], 2)
        r = radiative_vacuum(action, config(starts=[[1, 1]], bounds=[[-2, 2]]*2))
        p = r["best"]
        for x in p["background"]:
            self.assertAlmostEqual(x, 0., places=6)
        a, b = p["curvature_eigenvalues"]
        self.assertAlmostEqual(a, 3-math.sqrt(2))
        self.assertAlmostEqual(b, 3+math.sqrt(2))
        self.assertFalse(r["scope"]["restricted"])

    def test_background_modes_and_constants(self):
        action = toy([[[2, 0], "1"], [[0, 2], "1"]], 2, charged=True)
        inputs = config(starts=[[2, 0]], bounds=[[-3, 3], [0, 0]], gauge={"Y": 0.5})
        r = radiative_vacuum(action, inputs)
        p = r["starts"][0]
        self.assertEqual([m["signed_dof"] for m in p["spectrum"]], [1, 1, -2, 3])
        self.assertEqual([m["m2"] for m in p["spectrum"]], [2, 2, 25, 1])
        total = (8*(math.log(.5)-1.5)-1250*(math.log(25/4)-1.5)+3*(math.log(.25)-5/6))
        self.assertAlmostEqual(p["potential"], 4+total/(64*math.pi**2))
        self.assertAlmostEqual(r["best"]["background"][0], 0., places=5)

    def test_boundary_flat_and_nonconvergence(self):
        edge = radiative_vacuum(toy([[[1], "-1"]]), config())
        self.assertIsNone(edge["best_real"])
        self.assertEqual(edge["candidates"][0]["boundary"], [0])
        self.assertFalse(edge["candidates"][0]["stationary"])
        flat = radiative_vacuum(toy([]), config())
        self.assertIsNone(flat["best"])
        self.assertEqual(flat["candidates"][0]["curvature_eigenvalues"], [0.])
        short = radiative_vacuum(toy([[[2], "-1/2"], [[4], "1/4"]]), config(max_iter=1))
        self.assertEqual(short["status"], "partial")
        self.assertFalse(short["candidates"][0]["converged"])

    def test_validation_and_identity(self):
        action = toy([[[2], "1/2"]])
        for bad in (dict(starts=[]), dict(starts=[[3]]), dict(bounds=[[1, 1]]),
                    dict(starts=[[True]]), dict(scale=0), dict(field_scale=-1),
                    dict(bounds=[[0, math.inf]]), dict(tol=False), dict(temperature=10),
                    dict(bounds=[[2, 0]]), dict(max_iter=0), dict(scale=math.nan)):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                radiative_vacuum(action, config(**bad))
        action["components"]["scalar_terms"] = []
        with self.assertRaises(ValueError):
            radiative_vacuum(action, config())
