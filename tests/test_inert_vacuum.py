# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Check the doublet orbit reduction and exact two-coordinate extrema."""
from copy import deepcopy
from fractions import Fraction
from importlib.resources import files
from itertools import product
import json
import unittest

from model_analysis.inert_vacuum import analyze_inert_vacuum
from physics_core.orthant2 import minimize_orthant2


def example(name="mixed"):
    path = files("model_analysis").joinpath("examples","inert_"+name+".json")
    return json.loads(path.read_text(encoding="utf8"))


class InertVacuumTests(unittest.TestCase):
    def check(self, config, phase, parity, energy):
        snapshot = deepcopy(config)
        report = analyze_inert_vacuum(config)
        self.assertEqual(snapshot,config)
        self.assertEqual((report["phase"],report["parity"]),(phase,parity))
        self.assertAlmostEqual(report["minimum"],energy)
        self.assertEqual(json.loads(json.dumps(report,allow_nan=False)),report)
        return report

    def test_orbit_neutral_and_imaginary(self):
        for l5,orientation in ((-0.5,"real"),("1/2","imaginary"),(0,"any_phase")):
            config = dict(example(),lambda4=-1+abs(float(Fraction(l5))),lambda5=l5)
            report = self.check(config,"mixed","broken",-0.5)
            self.assertEqual(report["status"],"complete")
            self.assertEqual(report["continuum"],l5==0)
            m = report["minima"][0]
            self.assertEqual(m["orientation"],orientation)
            self.assertEqual(m["abs_Hdag_eta_sq"],0.25)
            self.assertFalse(m["charge_breaking"])

    def test_sign_of_b_alone_does_not_decide_parity(self):
        r = self.check(example("preserved"),"inert","preserved",-0.25)
        self.assertEqual(r["inert"]["charged_m2"],1.5)
        self.assertEqual(r["inert"]["neutral_real_m2"],1.)
        self.assertEqual(r["inert"]["neutral_imag_m2"],1.5)
        # Positive eta mass parameter, but negative portal overwhelms it.
        r = self.check(dict(example(),lambda3=0,m2sq="1/4"),"mixed","broken",-13/48)
        self.assertLess(r["inert"]["neutral_real_m2"],0)

    def test_orbits_with_a_single_nonzero_doublet_or_no_condensate(self):
        r = self.check(dict(example(),m1sq=1),"eta_only","preserved",-0.25)
        self.assertEqual(r["minima"][0]["gauge_compensation"],"SU(2) center")
        self.assertIsNone(r["inert"])
        self.check(dict(example(),m1sq=1,m2sq=1),"origin","preserved",0.)

    def test_charge_breaking_orthogonal_doublets(self):
        r = self.check(example("charged"),"mixed_charged","preserved",-1/3)
        m = r["minima"][0]
        self.assertTrue(m["charge_breaking"])
        self.assertEqual(m["abs_Hdag_eta_sq"],0)
        self.assertTrue(m["gauge_compensation"])

    def test_multiple_or_continuous_minima(self):
        r = self.check(dict(example(),lambda3=4),"degenerate","preserved",-0.25)
        self.assertEqual({m["phase"] for m in r["minima"]},{"inert","eta_only"})
        self.assertFalse(r["continuum"])
        for p,e in ((example("degenerate"),-1/3),(dict(example(),lambda3=3),-0.25)):
            r = self.check(p,"degenerate","undetermined",e)
            self.assertTrue(r["continuum"])
            self.assertEqual(r["status"],"partial")
            self.assertEqual({m["parity"] for m in r["minima"]},{"broken","preserved"})

    def test_tolerance_near_tie_and_orbit_boundary(self):
        for cfg in (dict(example(),lambda3=4,m2sq=-1+1e-13),
                    dict(example(),lambda4=0.5+1e-13)):
            r = analyze_inert_vacuum(cfg)
            self.assertEqual((r["status"],r["parity"]),("partial","undetermined"))
            t = analyze_inert_vacuum(dict(cfg,tolerance=0))
            self.assertEqual(t["status"],"complete")

    def test_escape_and_flat(self):
        p = example()
        for changes in (dict(lambda1=-1),dict(lambda2=-1),dict(lambda3=-2),
                        dict(lambda1=0,lambda3=0),dict(lambda3=-1),dict(lambda2=0)):
            r = analyze_inert_vacuum({**p,**changes})
            self.assertEqual(r["phase"],"unbounded")
            self.assertFalse(r["bounded_from_below"])
            self.assertIsNone(r["minimum"])
            self.assertIn(r["runaway"]["cause"],("quadratic","linear"))
        r = analyze_inert_vacuum(dict(p,lambda3=-1,m1sq=1,m2sq=1))
        self.assertIsNone(r["bounded_from_below"])
        self.assertEqual(r["parity"],"undetermined")
        self.assertFalse(r["strict_bfb"])

    def test_reject_bad_parameters(self):
        p = example()
        for changes in (dict(m2sq=True),dict(m1sq=float("nan")),dict(lambda3="1e9999999"),
                        dict(lambda4="sqrt(2)"),dict(lambda1="1/0"),dict(lambda5=[1,2]),
                        dict(unknown=0),dict(tolerance=1),dict(tolerance=-0.01)):
            with self.assertRaises(ValueError):
                analyze_inert_vacuum({**p,**changes})
        with self.assertRaises(ValueError):
            analyze_inert_vacuum({})

    def test_against_general_exact_orthant_solver(self):
        from physics_core.real_algebra import orthant_quadratic
        for a,b,k in product((-3,0,1),(-2,0,2),(-3,-1,0,1,3)):
            with self.subTest(a=a,b=b,k=k):
                fast = minimize_orthant2(a,b,2,3,k)
                exact = orthant_quadratic([[2,k],[k,3]],[a,b])
                self.assertEqual(fast["bounded_from_below"],exact["bounded"])
                if exact["bounded"]:
                    self.assertAlmostEqual(fast["minimum"],float(exact["minimum"]))

    def test_units_do_not_affect_phase(self):
        for unit in (1e-6,1,1e6):
            r = self.check(dict(example(),m1sq=-unit,m2sq=-unit),"mixed","broken",-unit**2/2)
            self.assertAlmostEqual(r["minima"][0]["x"]/unit,0.5)
