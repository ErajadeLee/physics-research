# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Evidence separation, missing inputs and reproducibility through public tools."""
from copy import deepcopy
import json
import unittest

from physics_core import source_digest
from physics_dispatch import invoke, tools_catalog


def run(task,inputs,detail="summary"):
    return invoke("physics_run",dict(task=task,inputs=inputs,detail=detail))


class DispatchTest(unittest.TestCase):
    def test_offline_plans_without_symbolic_packages(self):
        from pathlib import Path
        import subprocess
        import sys
        check="""import sys
sys.path.insert(0, ".")
from physics_dispatch import invoke
assert invoke("physics_plan",{"goal":"ma-parity"})["status"]=="needs_input"
assert invoke("physics_plan",{"goal":"ma-parity","inputs":{"example":"ma-demo"}})["status"]=="ready"
assert invoke("physics_run",{"task":"gauge","inputs":{"example":"sm-gauge"}})["summary"]["coefficients"]["Y"]=="41/6"
assert "sympy" not in sys.modules
"""
        subprocess.run([sys.executable,"-B","-I","-S","-c",check],cwd=Path(__file__).resolve().parents[1],
                       check=True,timeout=60)

    def test_catalog_and_defensive_copies(self):
        self.assertEqual(len(tools_catalog()),4)
        c=invoke("physics_catalog",{})
        self.assertTrue({"lagrangian","inert-vacuum","coleman-weinberg","events","ma-parity"}<=set(c["tasks"]))
        c["tasks"]["gauge"]["steps"].clear()
        self.assertEqual(invoke("physics_plan",{"goal":"gauge"})["steps"],["rge.gauge"])
        with self.assertRaises(ValueError):
            invoke("physics_example",{"name":"../data"})

    def test_missing_no_assumptions(self):
        for d in ({},{"running":{}},{"running":{"initial":{"MN":1000}}}):
            r=run("ma-parity",d)
            self.assertEqual(r["status"],"needs_input")
            self.assertIn("yN",r["running_required"]["initial"])
            self.assertNotIn("trace",r)
        self.assertIn("running.initial.m2sq",r["missing"])
        r=invoke("physics_plan",dict(goal="running",inputs={"binding":{},"config":{"monitors":{}}}))
        self.assertEqual(r["steps"],["model.export_rge","rge.matter","rge.events"])
        self.assertEqual(r["missing"],["model"])

    def test_refuse_unavailable_or_conflicting_actions(self):
        for d in ({"example":"sm-gauge"},{"example":"ma-demo","running":{}},
                  {"file":"C:/file"},{"refine":999},{"cw":1},{"refine":float("nan")}):
            with self.assertRaises(ValueError):
                run("ma-parity",d)
        for k in ["shell","__import__","run",None]:
            with self.assertRaises(ValueError):
                invoke(k,{})
        with self.assertRaises(ValueError):
            run("spectrum",{"model":{},"output_dir":"X"})
        with self.assertRaises(ValueError):
            run("calc",{})

    def test_verified_system_exchange(self):
        flow=run("gauge",{"example":"sm-gauge"},"full")
        system=flow["reports"]["rge.gauge"]
        src=invoke("physics_example",{"name":"sm-top"})["inputs"]
        cfg=src["config"]
        cfg["initial"]={k:cfg["initial"][k] for k in system["real_symbols"]}
        self.assertEqual(run("evolve",dict(config=cfg,system=system))["status"],"complete")
        system["flow"]["beta"]["g_Y"]="0"
        self.assertEqual(run("evolve",dict(config=cfg,system=system))["status"],"error")

    def test_incomplete_flow_and_ambiguous_vacuum(self):
        r=run("ungauged",{"config":dict(fields=["s"],real_symbols=["m","y"],weyl_mass=[["m+s*y"]])})
        self.assertEqual(r["status"],"partial")
        self.assertEqual(r["summary"]["projection"]["unmatched"],4)
        self.assertNotIn("system_id",r["summary"])
        cfg=dict(m1sq=-1,m2sq=-1,lambda1=2,lambda2=2,lambda3=0,lambda4=0,lambda5=0)
        r=run("inert-vacuum",dict(config=cfg))
        self.assertEqual(r["summary"]["parity"],"undetermined")

    def test_gauge_anomaly_and_tree(self):
        model=invoke("physics_example",{"name":"sm-gauge"})["inputs"]["model"]
        self.assertEqual(run("anomalies",dict(model=model))["status"],"passed")
        action=run("lagrangian",dict(model=model))
        self.assertGreater(action["summary"]["local_terms_count"],1)
        self.assertEqual(run("inspect",dict(model=model))["summary"]["model_id"],action["summary"]["model_id"])

    def test_parity_workflow(self):
        full=run("ma-parity",{"example":"ma-demo"},"full")
        self.assertEqual(full["status"],"partial")
        json.dumps(full,allow_nan=False)
        for entry in full["trace"]:
            self.assertEqual(entry["result_id"],source_digest(full["reports"][entry["stage"]]))
        self.assertEqual(full["input_id"],source_digest(full["inputs"]))
        s=full["summary"]
        self.assertEqual(s["scope"]["physical_vacuum"],"not_established")
        self.assertEqual(s["scope"]["thermal_history"],"not_computed")
        self.assertEqual(s["lambda5_zero"]["one_loop"],"closed")
        self.assertFalse(s["lambda5_zero"]["satisfied_at_start"])
        self.assertEqual(s["lambda4_zero"]["one_loop"],"violated")
        v=s["scan"]
        self.assertEqual(v["refinement"],"complete")
        self.assertEqual(v["sampled_phases"],["inert","mixed","eta_only"])
        signs={e["name"]:e["mu"] for e in v["events"] if e["physical_branch_exists"]}
        axes=[e for e in v["events"] if e["name"]=="axes_equal_energy_numerator"]
        self.assertEqual([e["physical_branch_exists"] for e in axes],[False,True])
        self.assertAlmostEqual(signs["H_imag_times_lambda2"],39701.55,delta=.2)
        mroot=next(e for e in v["events"] if e["name"]=="m_eta_squared")
        self.assertEqual(mroot["tree_phase_at_estimate"],"inert")
        self.assertGreater(mroot["min_inert_odd_m2"],4900)
        self.assertAlmostEqual(signs["m_eta_squared"],8732.365,delta=.1)
        sign=signs["neutral_imag_times_lambda1"]
        self.assertAlmostEqual(sign,15903.72,delta=.1)
        self.assertLess(signs["m_eta_squared"],v["changes"][0]["bracket"][0])
        self.assertLess(v["changes"][0]["bracket"][0],sign)
        self.assertLess(sign,v["changes"][0]["bracket"][1])
        self.assertTrue(any(row["status"]=="partial" for row in v["cw"]))
        self.assertIn("model.refined",full["reports"])

    def test_turn_off_yukawa_control(self):
        d=invoke("physics_example",{"name":"ma-demo"})["inputs"]
        d["running"]["initial"]["yN"]=0.0
        d["cw"]=False
        orig=deepcopy(d)
        r=run("ma-parity",d)
        self.assertEqual(orig,d)
        self.assertEqual(r["status"],"complete")
        self.assertEqual(r["summary"]["scan"]["sampled_phases"],["inert"])
        self.assertEqual(r["summary"]["scan"]["cw"],[])
        self.assertGreater(r["summary"]["reached"]["values"]["m2sq"],0)
        self.assertFalse(any(e["stage"].startswith("quantum.cw") for e in r["trace"]))

    def test_wrong_family_and_early_stop(self):
        d=invoke("physics_example",{"name":"ma-demo"})["inputs"]
        d["running"]["initial"]["vOmega"]=1
        self.assertEqual(run("ma-parity",d)["status"],"error")
        del d["running"]["initial"]["vOmega"]
        d["running"]["max_abs"]={"yN":0.1}
        d["cw"]=False
        r=run("ma-parity",d)
        self.assertEqual(r["summary"]["running_status"],"stopped")
        self.assertEqual(r["status"],"partial")
        self.assertEqual(r["summary"]["scan"]["samples"],1)
        self.assertEqual(r["summary"]["reached"]["mu"],1000.)
