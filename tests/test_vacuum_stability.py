# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Classical scalar potential, global certificate and witness checks."""
from importlib.resources import files
import json
import unittest

import sympy as sp

from model_analysis import AnalysisSession
from model_analysis.vacuum_stability import analyze_vacuum_stability, scalar_potential


def read(name):
    return json.loads(files("model_analysis").joinpath("examples",name+".json").read_text(encoding="utf8"))


class VacuumTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.pair = AnalysisSession(read("vacuum_pair_fields"))
        cls.sm = AnalysisSession(read("sm_fields"))
        single = read("vacuum_pair_fields")
        single["fields"] = single["fields"][:1]
        cls.single = AnalysisSession(single)

    def test_sm_full_higgs_space_and_order_parameter(self):
        r = analyze_vacuum_stability(self.sm, read("vacuum_sm"))
        self.assertEqual(r["status"],"complete")
        self.assertTrue(r["bounded_from_below"])
        self.assertEqual(r["quartic_status"],"positive")
        self.assertEqual(len(r["radial_groups"]),1)
        self.assertEqual(len(r["radial_groups"][0]),4)
        self.assertEqual(r["global_minimum"]["value"],"-1")
        self.assertTrue(r["point_check"]["global"])
        self.assertEqual(r["point_check"]["inertia"],dict(positive=1,negative=0,zero=3))
        self.assertEqual(r["stationary_points"][1]["angular_dimension"],3)
        json.dumps(r, allow_nan=False)

    def test_symbolic_export_retains_conventions(self):
        r = scalar_potential(self.sm.lagrangian(),dict(real_symbols=["m","lam"],
                             parameters={"c_V_1":"m","c_V_2":"lam"}))
        v = sum(x*x for x in r["coordinate_symbols"])/2
        m,lam = sp.symbols("m lam",real=True)
        self.assertEqual(sp.expand(r["potential"] - m*v - lam*v**2),0)
        self.assertEqual(r["kinetic_matrix"],sp.eye(4))

    def test_two_field_saddle_and_mixed_minimum(self):
        r = analyze_vacuum_stability(self.pair, read("vacuum_pair"))
        self.assertEqual(r["status"],"complete")
        self.assertEqual(r["point_check"]["classification"],"saddle")
        self.assertEqual(r["global_minimum"]["value"],"-4/3")
        mixed, = [row for row in r["stationary_points"] if row["global"]]
        self.assertEqual(mixed["squared_radii"],["2/3","2/3"])
        self.assertEqual(mixed["inertia"]["positive"],2)

    def test_flat_quartic_and_negative_quadratic(self):
        r = analyze_vacuum_stability(self.pair, read("vacuum_runaway"))
        self.assertFalse(r["bounded_from_below"])
        self.assertEqual(r["quartic_status"],"semidefinite")
        self.assertEqual(r["runaway"]["quadratic"],"-1")
        self.assertIsNone(r["global_minimum"])
        c = read("vacuum_runaway")
        c["parameters"]["c_V_5"] = 1
        s = analyze_vacuum_stability(self.pair,c)
        self.assertTrue(s["bounded_from_below"])
        self.assertEqual(s["global_minimum"]["value"],"-1/4")
        self.assertTrue(any(row["radial_dimension"]==1 for row in s["stationary_points"]))

    def test_negative_mixed_direction_and_local_minimum(self):
        cfg = read("vacuum_pair")
        cfg["parameters"].update(c_V_3=1,c_V_5=1,c_V_12=-3)
        cfg["point"] = {}
        r = analyze_vacuum_stability(self.pair,cfg)
        self.assertEqual(r["quartic_status"],"negative_direction")
        self.assertFalse(r["bounded_from_below"])
        self.assertEqual(r["point_check"]["classification"],"strict_local_minimum")
        self.assertFalse(r["point_check"]["global"])

    def test_odd_terms_and_nonstationary_probe(self):
        cfg = dict(parameters={"c_V_1":1,"c_V_2":1},unspecified="zero",point={})
        r = analyze_vacuum_stability(self.single,cfg)
        self.assertEqual(r["point_check"]["classification"],"not_stationary")
        self.assertEqual(r["global_minimum"]["value"],"-1/4")
        cfg["parameters"]["c_V_3"] = 1
        r = analyze_vacuum_stability(self.single,cfg)
        self.assertFalse(r["bounded_from_below"])
        self.assertEqual(r["runaway"]["leading_degree"],3)
        cfg = dict(parameters={"c_V_3":1,"c_V_4":1,"c_V_5":1,
                                "c_V_10":1,"c_V_14":1},unspecified="zero")
        r = analyze_vacuum_stability(self.pair,cfg)
        self.assertEqual(r["global_minimum"]["value"],"0")
        self.assertEqual(r["quartic_status"],"positive")

    def test_no_false_proof_along_a_curved_path(self):
        # V=(X-Y^2)^2-X is unbounded on X=Y^2 but grows along every fixed ray.
        cfg = dict(unspecified="zero",parameters={"c_V_1":-1,"c_V_3":1,"c_V_8":-2,"c_V_14":1})
        r = analyze_vacuum_stability(self.pair,cfg)
        self.assertEqual(r["status"],"partial")
        self.assertIsNone(r["bounded_from_below"])
        self.assertIsNone(r["global_minimum"])

    def test_missing_coefficients_invalid_inputs_and_limits(self):
        for cfg in [{}, {"parameters":{"c_V_2":1.5}}, {"unspecified":"independent"},
                    dict(read("vacuum_sm"),point={"z":1}), dict(read("vacuum_sm"),point={"s_Phi_0_0":"I"})]:
            with self.assertRaises(ValueError):
                analyze_vacuum_stability(self.sm,cfg)
        for extra in [{"max_operations":1},{"max_coordinates":2},{"max_degree":1}]:
            r = analyze_vacuum_stability(self.sm,read("vacuum_sm"),**extra)
            self.assertEqual(r["status"],"partial")
            self.assertIsNone(r["global_minimum"])
            self.assertTrue(r["diagnostics"])


if __name__ == "__main__":
    unittest.main()
