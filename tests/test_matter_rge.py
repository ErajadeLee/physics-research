# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Independent analytic results, missing directions and cross-package boundaries."""
from copy import deepcopy
from importlib.resources import files
import json
import unittest

import sympy as sp

from physics_core.algebra import polynomial_expression
from model_analysis import AnalysisSession
from physics_rge import generate_matter, attach_system, evolve, analyze_rg_stability
from quantum_analysis import analyze_evidence


def example(name, package="model_analysis"):
    return json.loads(files(package).joinpath("examples",name+".json").read_text("utf8"))


def rge(name):
    return example(name,"physics_rge")


def compare(test, report, expected):
    test.assertEqual(report["status"],"complete", report["diagnostics"])
    test.assertEqual(report["projection"]["unmatched"],0)
    test.assertEqual(set(expected),set(report["beta"]))
    for k,ref in expected.items():
        test.assertEqual(polynomial_expression(report["beta"][k],report["real_symbols"]),
                         polynomial_expression(ref,report["real_symbols"]), k)


class MatterTests(unittest.TestCase):
    def test_canonical_scalar_and_export(self):
        config = rge("matter_scalar")
        direct = generate_matter(config)
        session = AnalysisSession(example("rg_scalar_fields"))
        action = session.export_rge(example("rg_scalar"))
        exported = generate_matter(action=action)
        compare(self,direct,dict(lam="3*lam**2",m2="lam*m2"))
        self.assertEqual(exported["beta"],direct["beta"])
        self.assertEqual(exported["vacuum_energy_derivative"],"m2**2/2")
        self.assertEqual(exported["action_id"],action["action_id"])
        action["components"]["scalar_terms"][0][1] = "0"
        with self.assertRaises(ValueError):
            generate_matter(action=action)

    def test_cubic_and_tadpole(self):
        s = generate_matter(dict(fields=["s"],real_symbols=["a","m2","t","lam"],
                   potential="a*s+m2*s**2/2+t*s**3/6+lam*s**4/24"))
        compare(self,s,dict(a="m2*t",m2="lam*m2+t**2",t="3*lam*t",lam="3*lam**2"))

    def test_dirac_yukawa(self):
        d = generate_matter(rge("matter_yukawa"))
        compare(self,d,dict(y="5*y**3",lam="3*lam**2+8*lam*y**2-48*y**4",m2="(lam+4*y**2)*m2"))

    def test_complex_majorana_yukawa(self):
        c = rge("matter_scalar")
        c["real_symbols"] += ["u","v"]
        c["weyl_mass"] = [[["u*s","v*s"]]]
        d = generate_matter(c)
        compare(self,d,dict(u="4*u*(u**2+v**2)", v="4*v*(u**2+v**2)",
                      lam="3*lam**2+4*lam*(u**2+v**2)-24*(u**2+v**2)**2",
                      m2="(lam+2*(u**2+v**2))*m2"))

    def test_new_directions_have_no_flow(self):
        c = dict(fields=["s"],real_symbols=["m","y"],weyl_mass=[["m+y*s"]])
        result = generate_matter(c)
        self.assertEqual(result["status"],"partial")
        self.assertEqual(result["projection"]["unmatched"],4)
        self.assertIsNone(result["flow"])
        with self.assertRaises(ValueError):
            attach_system({},result)

    def test_redundant_or_bad_coordinates(self):
        c = rge("matter_scalar")
        c["real_symbols"].append("z")
        self.assertEqual(generate_matter(c)["status"],"partial")
        for bad in [dict(fields=["lam"]),dict(potential="s**5"),dict(potential="z**2*s**4"),
                    dict(weyl_mass=[[0,"z"],[0,0]]),dict(weyl_mass=[["s**2*z"]]),
                    dict(potential="bad()"),dict(couplings={"U":"g"})]:
            with self.assertRaises(ValueError):
                generate_matter({**c,**bad})

    def test_sm_top_and_running(self):
        session = AnalysisSession(example("sm_fields"))
        action = session.export_rge(example("rg_sm_top"))
        flow = generate_matter(action=action)
        compare(self,flow,dict(g_color="-7*g_color**3",g_weak="-19*g_weak**3/6",g_Y="41*g_Y**3/6",
              yt="yt*(9*yt**2/2-8*g_color**2-9*g_weak**2/4-17*g_Y**2/12)",
              m2="m2*(12*lam+6*yt**2-9*g_weak**2/2-3*g_Y**2/2)",
              lam="24*lam**2+lam*(12*yt**2-9*g_weak**2-3*g_Y**2)-6*yt**4+3/8*(2*g_weak**4+(g_weak**2+g_Y**2)**2)"))
        cfg = rge("run_sm_top")
        run = evolve(attach_system(cfg,flow))
        self.assertEqual(run["status"],"complete")
        self.assertLess(run["final"]["values"]["yt"],cfg["initial"]["yt"])
        back = dict(cfg,mu_start=cfg["mu_end"],mu_end=cfg["mu_start"],initial=run["final"]["values"])
        inverse = evolve(attach_system(back,flow))
        for k,v in cfg["initial"].items():
            self.assertAlmostEqual(inverse["final"]["values"][k],v,places=7)
        with self.assertRaises(ValueError):
            generate_matter({"couplings":{"weak":"yt"}},action=action)

    def test_scotogenic_active_slice_and_joint_evidence(self):
        # Merle & Platscher 1507.06314, Appendix A, in a one-entry Yukawa family.
        session = AnalysisSession(example("ma_symmetry_fields"))
        config = example("rg_ma_one")
        action = session.export_rge(config)
        flow = generate_matter(action=action)
        g = "3*(g_Y**2+3*g_weak**2)"
        a = "3/4*(g_Y**4+2*g_Y**2*g_weak**2+3*g_weak**4)"
        z = "(6*yt**2+2*yN**2-"+g+")"
        ref = dict(g_color="-7*g_color**3",g_weak="-3*g_weak**3",g_Y="7*g_Y**3",
            yt="yt*(9*yt**2/2-8*g_color**2-9*g_weak**2/4-17*g_Y**2/12)",
            yN="yN*(5*yN**2/2-9*g_weak**2/4-3*g_Y**2/4)",MN="2*MN*yN**2",
            m1sq=f"m1sq*(6*lambda1+6*yt**2-{g}/2)+2*(2*lambda3+lambda4)*m2sq",
            m2sq=f"m2sq*(6*lambda2+2*yN**2-{g}/2)+2*(2*lambda3+lambda4)*m1sq-4*MN**2*yN**2",
            lambda3=f"(lambda1+lambda2)*(6*lambda3+2*lambda4)+4*lambda3**2+2*lambda4**2+2*lambda5**2+{a}-3*g_Y**2*g_weak**2+lambda3*{z}",
            lambda4=f"lambda4*(2*(lambda1+lambda2)+8*lambda3+4*lambda4+{z})+8*lambda5**2+3*g_Y**2*g_weak**2",
            lambda5=f"lambda5*(2*(lambda1+lambda2)+8*lambda3+12*lambda4+{z})")
        for k,t,u in (("lambda1","3*yt**2","3*yt**4"),("lambda2","yN**2","yN**4")):
            ref[k]=f"12*{k}**2+2*lambda3**2+2*(lambda3+lambda4)**2+2*lambda5**2+{a}+{k}*(4*{t}-{g})-4*{u}"
        compare(self,flow,ref)
        for k,status in [("lambda5","closed"),("lambda4","violated")]:
            result = analyze_rg_stability(attach_system(rge("zero_"+k),flow))
            self.assertEqual(result["status"],status)
        prot = session.protection(example("protection_ma_one"))
        options = example("evidence_ma_one","quantum_analysis")
        report = analyze_evidence(session.model,options,classical=prot,system=flow)
        self.assertEqual((report["anomaly_status"],report["classical_status"],report["rg_status"]),
                         ("passed","protected","closed"))
        corrupt = deepcopy(flow)
        corrupt["flow"]["beta"]["lambda5"]="0"
        with self.assertRaises(ValueError):
            analyze_evidence(session.model,options,classical=prot,system=corrupt)
        with self.assertRaises(ValueError):
            analyze_evidence(session.model,options,classical=prot,
                             system=generate_matter(action=session.export_rge(example("rg_ma_doublets"))))

    def test_long_sum_limits(self):
        from physics_core import ResourceLimit
        x = sp.Symbol("x",real=True)
        expr = "x"+"+2*x-x**2"*60
        self.assertEqual(polynomial_expression(expr,["x"]),121*x-60*x*x)
        for invalid in ("x"+"*x"*100, "x"+"+x"*600, "x"+"+2*x"*70+"-("+("x*"*100)+"x)"):
            with self.assertRaises(ResourceLimit):
                polynomial_expression(invalid,["x"])
        with self.assertRaises(ResourceLimit):
            polynomial_expression(expr,["x"],max_operations=20)
        with self.assertRaises(ValueError):
            polynomial_expression(expr+"-bad()",["x"])

    def test_long_yukawa_flow_can_evolve(self):
        # Independent of the action exporter. Multiple small terms test the
        # generated flow -> polynomial reader -> initial value problem path.
        names = ["y"+str(k) for k in range(12)]
        beta = dict.fromkeys(names,"0")
        beta["lam"] = "3*lam**2"+"".join(f"+4*lam*{y}**2-24*{y}**4" for y in names)
        cfg = dict(real_symbols=list(beta),beta=beta,loop_order=1,
                   normalization="(4 pi)^2 d/d ln mu")
        d = analyze_rg_stability(dict(cfg,relations=["lam"]))
        self.assertEqual(d["status"],"violated")
        initial = {**dict.fromkeys(names,0.5),"lam":0.0}
        run = evolve(dict(cfg,mu_start=1,mu_end=2,initial=initial))
        self.assertEqual(run["status"],"complete")
        self.assertLess(run["final"]["values"]["lam"],0)
