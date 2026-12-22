# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""One-loop normalizations and independent eight-real-field checks."""
from copy import deepcopy
from importlib.resources import files
import json
import math
import unittest

from quantum_analysis.effective_potential import analyze_cw, cw_markdown


def example(stem="cw_ma"):
    return json.loads(files("quantum_analysis").joinpath("examples",stem+".json").read_text("utf-8"))


def curvature(p, h, e, indices):
    # Build the actual gauge-invariant potential for two complex doublets.
    # Five samples give the exact directional second derivative of a quartic.
    def potential(t):
        q = [0,0,h,0, 0,0,e,0]
        for i in indices:
            q[i] += t
        u,v,x,y = (complex(q[j],q[j+1]) for j in range(0,8,2))
        a = (abs(u)**2+abs(v)**2)/2
        b = (abs(x)**2+abs(y)**2)/2
        z = (u.conjugate()*x+v.conjugate()*y)/2
        return (p["m1sq"]*a+p["m2sq"]*b+p["lambda1"]*a*a/2+p["lambda2"]*b*b/2
                +p["lambda3"]*a*b+p["lambda4"]*abs(z)**2+p["lambda5"]*(z*z).real)
    return (-potential(2)+16*potential(1)-30*potential(0)+16*potential(-1)-potential(-2))/12


class CWTests(unittest.TestCase):
    def test_explicit_spectrum(self):
        c = example("cw_spectrum")
        saved = deepcopy(c)
        r = analyze_cw(c)
        self.assertEqual(c,saved)
        self.assertTrue(r["complete"])
        p = r["points"][0]
        self.assertEqual([x["signed_dof"] for x in p["spectrum"]],[1,3,-2])
        self.assertAlmostEqual(p["loop_real"],-1/(4*math.pi**2))
        self.assertAlmostEqual(p["total_real"],-1-1/(4*math.pi**2))
        self.assertEqual(p["loop_imag"],0)
        self.assertIn("Coleman",cw_markdown(r))
        json.dumps(r,allow_nan=False)

    def test_zero_and_negative_curvature(self):
        c = example("cw_spectrum")
        c["spectrum"][0]["m2"]=-4
        c["spectrum"][1]["m2"]=0
        r = analyze_cw(c)
        self.assertEqual(r["status"],"partial")
        p = r["points"][0]
        self.assertEqual(p["tachyonic"],["S"])
        self.assertAlmostEqual(p["loop_imag"],1/(4*math.pi))
        self.assertEqual(p["spectrum"][1]["loop_real"],0)
        self.assertIsNone(p["spectrum"][1]["log_ratio"])
        self.assertIn("Negative scalar mass squared", cw_markdown(r))
        json.dumps(r,allow_nan=False)

    def test_inert_spectrum_and_symmetry(self):
        r = analyze_cw(example())
        self.assertEqual(r["status"],"complete")
        p,a,b,i = r["points"]
        self.assertEqual(p["tree"],-1)
        self.assertEqual(a["total_real"],b["total_real"])
        self.assertNotEqual(a["total_real"],i["total_real"])
        self.assertAlmostEqual(r["comparison"][0]["delta_total_real"],a["total_real"]-p["total_real"])
        masses = {m["name"]:m["m2"] for m in p["spectrum"]}
        self.assertEqual(sum(m["multiplicity"] for m in p["spectrum"]
                             if m["kind"]=="scalar" and m["m2"]==0),3)
        self.assertEqual(masses["radial_0"],2)
        self.assertEqual(masses["radial_1"],2.125)
        self.assertEqual(masses["phase_1"],2.375)
        self.assertEqual(masses["charged_1"],2.5)
        self.assertEqual(masses["neutral_fermion_0"],0)
        self.assertEqual(masses["neutral_fermion_1"],16)
        self.assertAlmostEqual(masses["W"],0.65**2)
        self.assertAlmostEqual(masses["Z"],0.65**2+0.36**2)
        self.assertAlmostEqual(masses["top"],2*0.94**2)
        self.assertEqual(r["scope"]["parity"],"not_established")

    def test_full_scalar_hessian(self):
        c = example()
        p = c["parameters"]
        p.update(m2sq=-0.51,lambda1=0.71,lambda2=0.58,lambda4=-0.67,lambda5=0.13)
        h,e = 1.71,1.3
        c["backgrounds"] = [dict(h=h,eta=e)]
        modes = analyze_cw(c)["points"][0]["spectrum"]
        for i,kind in enumerate(("charged","charged","radial","phase")):
            vals = [m["m2"] for m in modes if m["name"].startswith(kind)]
            aa = curvature(p,h,e,[i])
            bb = curvature(p,h,e,[i+4])
            ab = (curvature(p,h,e,[i,i+4])-aa-bb)/2
            self.assertAlmostEqual(sum(vals),aa+bb,places=11)
            self.assertAlmostEqual(math.prod(vals),aa*bb-ab**2,places=11)

    def test_fermion_determinant_at_large_mass_ratio(self):
        c = example()
        c["parameters"].update(MN=-1e12,yN=0.5)
        c["backgrounds"] = [dict(h=2,eta=2)]
        n = [m["m2"] for m in analyze_cw(c)["points"][0]["spectrum"]
             if m["name"].startswith("neutral_fermion")]
        self.assertGreater(n[0],0)
        self.assertAlmostEqual(math.prod(n),0.25)

    def test_rephase_and_goldstones(self):
        c = example()
        c["parameters"].update(m2sq=-1,lambda3=0.5,lambda4=-0.25,lambda5=-0.25)
        c["backgrounds"] = [dict(h=2,eta=2)]
        real = analyze_cw(c)["points"][0]
        self.assertEqual(sum(m["multiplicity"] for m in real["spectrum"]
                             if m["kind"]=="scalar" and abs(m["m2"])<1e-13),3)
        c["backgrounds"] = [dict(h=2,eta=0,eta_im=2)]
        c["parameters"]["lambda5"] = 0.25
        imag = analyze_cw(c)["points"][0]
        self.assertEqual(real["spectrum"],imag["spectrum"])
        self.assertEqual(real["total_real"],imag["total_real"])

    def test_comparison_withheld(self):
        c = example()
        c["backgrounds"].append(dict(h=0,eta=0))
        r = analyze_cw(c)
        self.assertEqual(r["status"],"partial")
        self.assertEqual(r["comparison"][-1]["status"],"tachyonic")
        self.assertIsNone(r["comparison"][-1]["delta_total_real"])
        self.assertEqual(r["comparison"][0]["status"],"evaluated")

    def test_scale_derivative(self):
        c = example()
        p = analyze_cw(c)["points"][1]
        c["mu"] *= math.e
        q = analyze_cw(c)["points"][1]
        trace = sum(m["signed_dof"]*m["m2"]**2 for m in p["spectrum"])
        self.assertAlmostEqual(q["loop_real"]-p["loop_real"],-trace/(32*math.pi**2))

    def test_generated_ma_rg_consistency(self):
        # Integration check only. Standalone CW has no symbolic dependencies.
        import sympy as sp
        from physics_core.algebra import polynomial_expression
        from model_analysis import AnalysisSession
        from physics_rge import generate_matter

        def config(stem):
            path = files("model_analysis").joinpath("examples",stem+".json")
            return json.loads(path.read_text("utf-8"))

        session = AnalysisSession(config("ma_symmetry_fields"))
        flow = generate_matter(action=session.export_rge(config("rg_ma_one")))
        self.assertEqual(flow["status"],"complete")
        c = example()
        p = c["parameters"]
        self.assertEqual(set(p),set(flow["beta"]))
        subs = {sp.Symbol(k,real=True):v for k,v in p.items()}
        beta = {k:float(polynomial_expression(v,flow["real_symbols"]).subs(subs))
                for k,v in flow["beta"].items()}
        c["backgrounds"] = [dict(h=0,eta=0),dict(h=2,eta=.5),dict(h=2,eta=0,eta_im=.5),
                            dict(h=3.1,eta=-1.3),dict(h=0,eta=-2.8)]
        points = analyze_cw(c)["points"]
        gauge = (9*p["g_weak"]**2+3*p["g_Y"]**2)/4
        gamma_h, gamma_e = 3*p["yt"]**2-gauge, p["yN"]**2-gauge

        def trace(point):
            return sum(z["signed_dof"]*z["m2"]**2 for z in point["spectrum"])/2

        # The vacuum energy is absent from the tree family. Subtract the
        # field-independent term before testing the Callan-Symanzik identity.
        for point in points:
            bg = point["background"]
            h2,e2 = bg["h"]**2,bg["eta"]**2+bg["eta_im"]**2
            sign = -1 if bg["eta_im"] else 1
            cross = p["lambda3"]+p["lambda4"]+sign*p["lambda5"]
            d_cross = beta["lambda3"]+beta["lambda4"]+sign*beta["lambda5"]
            d_tree = (beta["m1sq"]*h2/2+beta["m2sq"]*e2/2
                      +beta["lambda1"]*h2**2/8+beta["lambda2"]*e2**2/8+d_cross*h2*e2/4)
            field = (gamma_h*h2*(p["m1sq"]+p["lambda1"]*h2/2+cross*e2/2)
                     +gamma_e*e2*(p["m2sq"]+p["lambda2"]*e2/2+cross*h2/2))
            self.assertLess(abs(d_tree-field-(trace(point)-trace(points[0]))),1e-10)

    def test_bad_data(self):
        c = example()
        for change in [dict(mu=0),dict(mu=True),dict(mu=math.nan),dict(parameters={}),
                       dict(backgrounds=[]),dict(backgrounds=[dict(h=0,eta=1,eta_im=1)]),
                       dict(tree=0),dict(backgrounds=[dict(h=1e200,eta=0)])]:
            with self.assertRaises(ValueError):
                analyze_cw({**c,**change})
        s = example("cw_spectrum")
        entry = s["spectrum"][0]
        for change in [dict(multiplicity=-1),dict(multiplicity=True),dict(m2=math.inf),
                       dict(kind="unknown"),dict(kind="fermion",m2=-1),dict(name="")]:
            with self.assertRaises(ValueError):
                analyze_cw({**s,"spectrum":[{**entry,**change}]})
        with self.assertRaises(ValueError):
            analyze_cw({**s,"spectrum":[entry,entry]})
