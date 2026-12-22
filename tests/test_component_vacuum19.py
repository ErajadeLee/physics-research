# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Independent checks of scalar stationary points and gauge-orbit witnesses."""
from copy import deepcopy
from importlib.resources import files
import json
import unittest

import numpy as np

from model_analysis import AnalysisSession
from model_analysis.component_vacuum import component_vacuum
from physics_core.background import BackgroundAction


def example(name):
    return json.loads(files("model_analysis").joinpath("examples", name+".json").read_text("utf8"))


class ComponentVacuumTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.scalar = AnalysisSession(example("rg_scalar_fields")).export_rge(example("rg_scalar"))
        cls.doublets = AnalysisSession(example("ma_symmetry_fields")).export_rge(example("rg_ma_doublets"))
        cls.config = dict(parameters=dict(m2=-1, lam=6), gauge={}, bounds=[[-3, 3]],
                          starts=[[0], [.5], [-.5]], parity=[-1])
        cls.doublet_config = dict(
            gauge=dict(color=1, weak=.65, Y=.36), bounds=[[-4, 4]]*8,
            starts=[[0, 1, 0, 0, 0, 1, 0, 0]], parity=[1]*4+[-1]*4,
            parameters=dict(m1sq=-1, m2sq=-1, lambda1=2, lambda2=2,
                            lambda3=0, lambda4=0, lambda5=0))

    def test_double_well_and_unstable_stationary_point(self):
        result = component_vacuum(self.scalar, self.config)
        json.dumps(result, allow_nan=False)
        self.assertEqual(result["status"], "complete", result["diagnostics"])
        self.assertFalse(result["global_certified"])
        a, b, c = result["candidates"]
        self.assertAlmostEqual(a["potential"], -.25)
        self.assertAlmostEqual(a["scalar_m2"][0], 2.)
        self.assertAlmostEqual(a["background"][0], -b["background"][0])
        self.assertTrue(a["stable"])
        self.assertEqual(a["parity"], "broken")
        self.assertEqual(a["gauge_orbit_dimension"], 0)
        self.assertEqual(a["unbroken_gauge_dimension"], 0)
        self.assertEqual(c["parity"], "preserved")
        self.assertTrue(c["stationary"])
        self.assertFalse(c["stable"])

    def test_fixed_and_boundary_are_not_accepted_as_stationary(self):
        for bounds in ([[.5, .5]], [[0, .5]]):
            result = component_vacuum(self.scalar, dict(self.config, bounds=bounds, starts=[[.5]]))
            self.assertEqual(result["status"], "partial")
            self.assertIsNone(result["best"])
            self.assertFalse(result["candidates"][0]["stationary"])

    def test_flat_mode_flagged(self):
        result = component_vacuum(self.scalar, dict(self.config, parameters=dict(m2=0, lam=0)))
        self.assertEqual(result["best"]["non_gauge_zero_modes"], 1)

    def test_unrelated_heavy_field_cannot_hide_a_light_tachyon(self):
        cfg = deepcopy(self.doublet_config)
        cfg["starts"] = [[0]*8]
        cfg["parameters"]["m2sq"] = 1e12
        result = component_vacuum(self.doublets, cfg)
        self.assertIsNone(result["best"])
        row = result["candidates"][0]
        self.assertEqual(row["zero_modes"], 0)
        self.assertLess(row["mass_squared_tolerances"][0], 1.)

    def test_odd_bilinear_distinguishes_aligned_doublets(self):
        cfg = self.doublet_config
        result = component_vacuum(self.doublets, cfg)
        row = result["best"]
        self.assertEqual(row["gauge_orbit_dimension"], 3)
        self.assertEqual(row["unbroken_gauge_dimension"], 9)
        self.assertEqual(row["zero_modes"], 6)
        self.assertEqual(row["non_gauge_zero_modes"], 3)
        self.assertAlmostEqual(row["potential"], -.5)
        self.assertEqual(row["parity"], "broken")
        witness = row["parity_witness"]
        self.assertEqual(witness["kind"], "odd_gauge_invariant")
        b = BackgroundAction(self.doublets, cfg["parameters"], cfg["gauge"])
        w = np.asarray(witness["matrix"])
        for t in b.generators:
            self.assertTrue(np.allclose(t[4:, 4:] @ w, w @ np.pad(t[:4, :4], ((0, 1), (0, 1)))))

    def test_center_and_charged_orbits(self):
        for index in (0, None):
            cfg = deepcopy(self.doublet_config)
            cfg["starts"][0][1] = 0
            if index is None:
                cfg["parameters"]["m1sq"] = 1
            else:
                cfg["starts"][0][index] = 1
            row = component_vacuum(self.doublets, cfg)["best"]
            self.assertEqual(row["gauge_orbit_dimension"], 3 if index is None else 4)
            self.assertEqual(row["parity"], "preserved")
            self.assertEqual(row["parity_witness"]["kind"], "gauge_compensation")
            self.assertLess(row["parity_witness"]["residual"], 1e-12)

    def test_wrong_parity_and_bad_inputs(self):
        for changes in (dict(bounds=[]), dict(parity=[True]), dict(starts=[[float("nan")]]),
                        dict(unrecognized=0), dict(tol=0)):
            with self.assertRaises(ValueError):
                component_vacuum(self.scalar, dict(self.config, **changes))
        with self.assertRaises(ValueError):
            component_vacuum(self.doublets, dict(self.doublet_config, parity=[-1]+[1]*7))
        action = AnalysisSession(example("rg_scalar_fields")).export_rge(
            dict(parameters={"c_V_1": 1}, unspecified="zero"))
        with self.assertRaisesRegex(ValueError, "explicitly violated"):
            component_vacuum(action, dict(self.config, parameters={}))
        action = deepcopy(self.scalar)
        action["components"]["scalar_terms"][0][1] = "0"
        with self.assertRaises(ValueError):
            component_vacuum(action, self.config)
