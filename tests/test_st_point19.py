# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Independent analytic checks for the singlet-triplet scotogenic benchmark."""
from importlib.resources import files
import json
import math
import unittest

import numpy as np

import sympy as sp

from model_analysis.export_rge import export_rge
from physics_core.symbolic import exact_scalar
from physics_core.background import BackgroundAction
from quantum_analysis.radiative_vacuum import radiative_vacuum


def example(name):
    return json.loads(files("model_analysis").joinpath("examples", name+".json").read_text("utf8"))


def reference(p, gauge, h, w):
    """Closed-form scalar, vector and Weyl eigenvalues at r=0 in GeV^2."""
    def pair(a, d, b):
        return [(a+d+s*math.hypot(a-d, 2*b))/2 for s in (-1, 1)]

    a, b, k = p["aH"], p["aE"], p["lambdaHO"]
    lh, lo = p["lambdaH"], p["lambdaO"]
    H = p["mHsq"] + lh*h*h + k*w*w/2
    O = p["mOsq"] + lo*w*w + k*h*h/2
    E = p["mEsq"] + p["lambdaEO"]*w*w/2 + p["lambda3"]*h*h/2

    even = [H-a*w/2] + pair(H-a*w/2+2*lh*h*h, O+2*lo*w*w, h*(k*w-a/2))
    even += 2*pair(H+a*w/2, O, a*h/2)
    odd = [E+b*w/2]*2 + [E-b*w/2+(p["lambda4"]+s*p["lambda5"])*h*h/2 for s in (-1, 1)]
    vector = [gauge["weak"]**2*(h*h+4*w*w)/4]*2
    vector += [(gauge["weak"]**2+gauge["Y"]**2)*h*h/4]+[0.]*9
    weyl = [(p["yt"]*h)**2/2]*6 + [p["MSigma"]**2]*2
    weyl += [m*m for m in pair(p["MN"], p["MSigma"], p["yO"]*w)]+[0.]*39
    tree = (p["mHsq"]*h*h+p["mOsq"]*w*w)/2+(lh*h**4+lo*w**4+k*h*h*w*w-a*h*h*w)/4
    return tree, sorted(even+odd), sorted(vector), sorted(weyl)


def real_potential(p, gauge, h, w, scale):
    """Real continuation, retaining the magnitudes of negative squared masses."""
    tree, scalar, vector, fermion = reference(p, gauge, h, w)

    def loop(masses, c=1.5):
        return math.fsum(m*m*(math.log(abs(m)/scale**2)-c) for m in masses if m)

    return tree+(loop(scalar)+3*loop(vector, 5/6)-2*loop(fermion))/(64*math.pi**2)


class SingletTripletPoint(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.cfg = example("st_vacuum")
        cls.action = export_rge(example("st_symmetry_fields"), cls.cfg["binding"])
        cls.p, cls.g = cls.cfg["parameters"], cls.cfg["gauge"]
        cls.bg = BackgroundAction(cls.action, cls.p, cls.g)

    def test_global_tree_bound_for_this_point(self):
        # First check the invariant representation for all eleven real coordinates.
        p = {k: sp.Rational(str(v)) for k, v in self.p.items()}
        q = sp.symbols("x:11", real=True)
        P, E, O = q[:4], q[4:8], sp.Matrix(q[8:])
        H, R, W = [sum(t*t for t in x) for x in (P, E, O)]

        def adjoint(x):
            a, b, c, d = x
            y = sp.Matrix([2*(a*d-b*c), b*b+d*d-a*a-c*c, -2*(a*b+c*d)])
            self.assertEqual(sp.expand(y.dot(y)-sum(t*t for t in x)**2), 0)
            return y

        d = sum(x*y for x, y in zip(P, E))
        f = P[0]*E[2]+P[1]*E[3]-P[2]*E[0]-P[3]*E[1]
        invariant = 2*(p["mHsq"]*H+p["mEsq"]*R+p["mOsq"]*W)
        invariant += p["lambdaH"]*H**2+p["lambdaE"]*R**2+p["lambdaO"]*W**2
        invariant += p["lambdaHO"]*H*W+p["lambdaEO"]*R*W+p["lambda3"]*H*R
        invariant += p["lambda4"]*(d*d+f*f)+p["lambda5"]*(d*d-f*f)
        invariant -= p["aH"]*adjoint(P).dot(O)+p["aE"]*adjoint(E).dot(O)
        generated = sum(exact_scalar(c, p)*math.prod(t**i for t, i in zip(q, exponents))
                        for exponents, c in self.action["components"]["scalar_terms"])
        self.assertEqual(sp.expand(4*generated-invariant), 0)

        # Cauchy-Schwarz eliminates eta. The remaining envelope is strictly convex in w.
        for name in ("aH", "aE", "lambdaH", "lambdaE", "lambdaO", "lambdaEO", "lambdaHO",
                     "mOsq"):
            self.assertGreater(p[name], 0)
        self.assertLess(p["lambda4"]-abs(p["lambda5"]), 0)
        self.assertGreater(p["lambda3"]+p["lambda4"]-abs(p["lambda5"]), 0)
        self.assertGreater(p["mEsq"]-p["aE"]**2/(8*p["lambdaEO"]), 0)
        a, k, lh = p["aH"], p["lambdaHO"], p["lambdaH"]
        self.assertGreater(p["mOsq"]-(a*a/4-2*k*p["mHsq"])/(2*lh), 0)
        h, w = 246, 2
        self.assertEqual(p["mHsq"]+k*w*w/2-a*w/2+lh*h*h, 0)
        self.assertEqual(w*(p["mOsq"]+p["lambdaO"]*w*w)+(k*w-a/2)*h*h/2, 0)

    def test_tree_point_and_field_order(self):
        self.assertEqual([c["field"] for c in self.action["coordinates"]],
                         ["Phi"]*4+["eta"]*4+["Omega"]*3)
        self.assertEqual(self.cfg["parity"], [1]*4+[-1]*4+[1]*3)
        self.assertEqual([i for i, (a, b) in enumerate(self.cfg["bounds"]) if a < b], [1, 5, 9])
        x = self.cfg["starts"][0]
        np.testing.assert_allclose(self.bg.gradient(x), 0, atol=1e-7)
        tangent = self.bg.tangents(x)
        self.assertEqual(np.linalg.matrix_rank(tangent), 3)
        np.testing.assert_allclose(self.bg.hessian(x) @ tangent, 0, atol=1e-7)
        masses = np.linalg.eigvalsh(self.bg.hessian(x))
        np.testing.assert_allclose(masses[:3], 0, atol=1e-7)
        self.assertGreater(masses[3], 15000)

    def test_analytic_spectra_including_unstable_backgrounds(self):
        for h, w in [(246, 2), (230, 5), (235, -2), (0, 0)]:
            with self.subTest(h=h, w=w):
                x = [0, h, 0, 0, 0, 0, 0, 0, 0, w, 0]
                tree, s, v, f = reference(self.p, self.g, h, w)
                self.assertAlmostEqual(self.bg.potential(x), tree, delta=1e-6)
                modes = self.bg.spectrum(x)
                for key, expected in (("scalar_m2", s), ("vector_m2", v), ("weyl_m2", f)):
                    np.testing.assert_allclose(sorted(modes[key]), expected, rtol=1e-12, atol=1e-7)

    def test_odd_background_and_neutral_fermion_mixing(self):
        x = self.cfg["starts"][1]
        p = self.p
        h, r, w = x[1], x[5], x[9]
        tree = reference(p, self.g, h, w)[0]
        tree += (p["mEsq"]*2 + p["lambdaE"]*r*r + p["lambdaEO"]*w*w
                 + (p["lambda3"]+p["lambda4"]+p["lambda5"])*h*h - p["aE"]*w)*r*r/4
        self.assertAlmostEqual(self.bg.potential(x), tree, delta=1e-6)
        neutral = np.array([[0, p["yN"]*r/math.sqrt(2), -p["ySigma"]*r/2],
                            [p["yN"]*r/math.sqrt(2), p["MN"], -p["yO"]*w],
                            [-p["ySigma"]*r/2, -p["yO"]*w, p["MSigma"]]])
        charged = p["MSigma"]**2 + (p["ySigma"]*r)**2/2
        expected = [0.]*38 + [(p["yt"]*h)**2/2]*6 + [charged]*2
        expected += list(np.linalg.eigvalsh(neutral)**2)
        np.testing.assert_allclose(sorted(self.bg.spectrum(x)["weyl_m2"]), sorted(expected),
                                   rtol=1e-12, atol=1e-7)

    def test_fixed_couplings_scale_diagnostic(self):
        config = {k: self.cfg[k] for k in ("parameters", "gauge", "starts", "bounds")}
        for scale, h, w, negatives in [(90, 247.806513, 2.016472, 0),
                                      (180, 231.652644, 1.776666, 3)]:
            with self.subTest(scale=scale):
                report = radiative_vacuum(self.action, dict(config, scale=scale))
                row = report["best_real"]
                self.assertIsNotNone(row, report["diagnostics"])
                self.assertEqual(len(row["tachyonic"]), negatives)
                self.assertEqual(report["best"] is None, bool(negatives))
                np.testing.assert_allclose(np.array(row["background"])[[1, 5, 9]], [h, 0, w],
                                           rtol=0, atol=1e-3)
                self.assertAlmostEqual(row["total_real"], real_potential(self.p, self.g, h, w, scale),
                                       delta=0.02)


if __name__ == "__main__":
    unittest.main()
