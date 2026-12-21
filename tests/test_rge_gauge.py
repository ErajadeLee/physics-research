"""Independent checks of the field-table gauge generator and its transport."""
from fractions import Fraction
from importlib.resources import files
import json
from math import comb
import os
import unittest

from physics_core import LieGroup, Model
from physics_core.indices import adjoint_casimir, quadratic_casimir, quadratic_index
from physics_rge import attach_system, generate_gauge


def example(name):
    data = files("physics_rge").joinpath("examples", "gauge_"+name+".json")
    return json.loads(data.read_text(encoding="utf8"))


class GaugeGenerationTests(unittest.TestCase):
    def test_three_weak_spectra_from_fields(self):
        for example_id, weak, hypercharge in (("sm", "-19/6", "41/6"), ("ma", "-3", "7"),
                                              ("st", "-4/3", "7")):
            with self.subTest(example=example_id):
                model = Model.from_document(example(example_id))
                r = generate_gauge(model)
                self.assertEqual(r["status"], "complete")
                self.assertEqual(r["model_id"], model.model_id)
                self.assertEqual(r["loop_order"], 1)
                self.assertEqual(r["coefficients"], {"color": "-7", "weak": weak, "Y": hypercharge})
                self.assertEqual(r["beta"]["g_Y"], hypercharge+"*g_Y**3")
                self.assertEqual(r["real_symbols"], ["g_color","g_weak","g_Y"])
                flow = attach_system({}, json.loads(json.dumps(r)))
                self.assertEqual(flow, r["flow"])
                self.assertEqual(r["system_id"], generate_gauge(model.to_document())["system_id"])
        fields = {field["field"]:field for field in r["contributions"]}
        for k, weight, term in (("Q","2/3","3"), ("eta","1/3","1/6"), ("Sigma","2/3","4/3"),
                                 ("Omega","1/6","1/3"), ("N","2/3","0")):
            self.assertEqual(fields[k]["spin_factor"], weight)
            self.assertEqual(fields[k]["simple"]["weak"]["contribution"], term)

    def test_rational_group_indices_and_pure_gauge(self):
        # Lie family, rank, C2(adjoint), selected fundamental label, T(fundamental).
        for f, n, c, i, t in [("A",1,2,0,"1/2"), ("A",4,5,0,"1/2"), ("B",3,5,0,"1"),
                               ("C",3,4,0,"1/2"), ("D",5,8,4,"2"), ("E",6,12,0,"3"),
                               ("E",7,18,5,"6"), ("E",8,30,6,"30"), ("F",4,9,3,"3"),
                               ("G",2,4,1,"1")]:
            with self.subTest(group=(f,n)):
                g = LieGroup(f,n)
                labels = [int(k == i) for k in range(n)]
                self.assertEqual(adjoint_casimir(g), c)
                self.assertEqual(quadratic_index(g, labels), Fraction(t))
                self.assertEqual(quadratic_index(g, g.conjugate(labels)), Fraction(t))
                doc = {"groups":[dict(id="L",kind="lie",family=f,rank=n)], "fields":[]}
                pure = generate_gauge(doc)
                self.assertEqual(Fraction(pure["coefficients"]["L"]), Fraction(-11*c,3))

    def test_symmetric_tensor_overflows_64bit(self):
        # SU(n), kth symmetric power of the defining representation.
        n, k = 17, 120
        labels = [k] + [0]*(n-2)
        dim = comb(n+k-1,k)
        self.assertGreater(dim, 2**64)
        expected = Fraction(k*(n-1)*(n+k), 2*n)
        self.assertEqual(quadratic_casimir(LieGroup("A", n-1), labels), expected)
        doc = {"groups":[dict(id="L",kind="lie",family="A",rank=n-1)],
               "fields":[dict(id="S",spin="scalar",reps={"L":labels})]}
        r = generate_gauge(doc)
        self.assertEqual(r["contributions"][0]["total_multiplicity"], dim)
        self.assertEqual(Fraction(r["coefficients"]["L"]), -Fraction(11*n,3)+dim*expected/(3*(n*n-1)))

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_global_irreps_and_dirac(self):
        doc = {"groups":[dict(id="Q",kind="u1",charge_unit="1/6"),
                         dict(id="S",kind="lie",role="global",family="A",rank=1),
                         dict(id="F",kind="finite",order=6,catalog_id=1)],
               "fields":[dict(id="D",kind="dirac",flavours=2,reps={"Q":"1/3","S":[2],"F":3}),
                         dict(id="R",spin="right_weyl",reps={"Q":"-1"})]}
        r = generate_gauge(doc)
        self.assertEqual(r["coefficients"], {"Q":str(Fraction(4,3)*12/9 + Fraction(2,3))})
        self.assertEqual([f["total_multiplicity"] for f in r["contributions"]], [12,12,1])
        self.assertEqual(r["contributions"][0]["charges"], ["1/3"])
        self.assertEqual(r["contributions"][1]["charges"], ["-1/3"])

    def test_abelian_matrix_and_diagonal_initial_data(self):
        import sympy as sp
        from physics_core.algebra import polynomial_expression
        from physics_core.symbolic import flavour_symbols
        doc = example("mixing")
        names = [["a","b"],["c","d"]]
        r = generate_gauge(doc, {"abelian_symbols": names})
        self.assertEqual(r["abelian"]["b_matrix"], [["8/3","-2"],["-2","17/3"]])
        syms = flavour_symbols(r["real_symbols"])
        G = sp.Matrix([[syms[s] for s in row] for row in names])
        D = sp.Matrix([[polynomial_expression(r["beta"][s], syms) for s in row] for row in names])
        B = sp.Matrix([[sp.Rational(8,3),-2],[-2,sp.Rational(17,3)]])
        self.assertEqual((D-G*G.T*B*G).applyfunc(sp.expand), sp.zeros(2))
        point = dict(zip(syms.values(),[2,0,0,3]))
        self.assertEqual(D.xreplace(point), sp.Matrix([[sp.Rational(64,3),-24],[-36,153]]))
        # The inverse metric has a constant generator even at a nondiagonal G.
        sample = dict(zip(syms.values(),[2,1,-1,3]))
        g,d = G.xreplace(sample), D.xreplace(sample)
        H = (g*g.T).inv()
        self.assertEqual(-H*(d*g.T+g*d.T)*H, -2*B)
        h = generate_gauge(doc, {"abelian_basis":"inverse_metric"})
        self.assertEqual(h["beta"], {"h_1_1":"-16/3","h_1_2":"4","h_2_2":"-34/3"})

    def test_mixed_system_does_not_protect_vanishing_off_diagonal(self):
        from physics_rge import analyze_rg_stability
        r = generate_gauge(example("mixing"))
        options = {"relations":["g_mix_1_2", "g_mix_2_1"],
                   "witnesses":[{"g_Y":2,"g_X":3,"g_mix_1_2":0,"g_mix_2_1":0}]}
        check = analyze_rg_stability(attach_system(options,r))
        self.assertEqual(check["status"],"violated")
        self.assertEqual(check["counterexample"]["values"],["-24","-36"])

    def test_multiple_abelian_factors_and_unsupported_chart(self):
        from physics_core.algebra import polynomial_expression
        doc = {"groups":[dict(id=k,kind="u1") for k in "ABC"],
               "fields":[dict(id="S",spin="scalar",reps={"A":1,"B":2,"C":"-3/2"})]}
        r = generate_gauge(doc)
        self.assertEqual(len(r["beta"]), 9)
        for expression in r["beta"].values():
            polynomial_expression(expression, r["real_symbols"])
        doc["groups"].append(dict(id="D",kind="u1"))
        h = generate_gauge(doc)
        self.assertEqual(h["abelian"]["basis"], "inverse_metric")
        self.assertEqual(len(h["beta"]), 10)
        self.assertEqual(h["beta"]["h_1_3"], "1")
        self.assertEqual(h["beta"]["h_3_4"], "0")
        self.assertEqual(generate_gauge(doc, {"abelian_basis":"matrix"})["status"], "partial")

    def test_zero_and_unsupported_inputs(self):
        no_gauge = generate_gauge({"groups":[], "fields":[]})
        self.assertIsNone(no_gauge["flow"])
        doc = {"groups":[dict(id="Q",kind="u1")], "fields":[dict(id="B",spin="vector")]}
        neutral = generate_gauge(doc)
        self.assertEqual(neutral["ignored_neutral_fields"], ["B"])
        self.assertEqual(neutral["beta"], {"g_Q":"0"})
        doc["fields"][0]["reps"] = {"Q":1}
        for r in (generate_gauge(doc), generate_gauge(example("sm"), {"max_entries":1})):
            self.assertEqual(r["status"],"partial")
            self.assertIsNone(r["system_id"])
            self.assertEqual(r["beta"], {})
            self.assertTrue(r["diagnostics"])
            with self.assertRaises(ValueError):
                attach_system({}, r)

    def test_invalid_config_and_coupling_names(self):
        sm = example("sm")
        r = generate_gauge(sm, {"couplings":{"color":"g3","weak":"g2","Y":"g1"}})
        self.assertEqual(r["real_symbols"],["g3","g2","g1"])
        for cfg in [{"GUT":True}, {"couplings":{"Typo":"g1"}}, {"couplings":{"Y":"g_weak"}},
                    {"couplings":{"Y":"x+y"}}, {"couplings":{"Y":"c_g"}}, {"couplings":{"Y":"I"}},
                    {"abelian_symbols":[["g","g"]]}, {"max_entries":True}]:
            with self.subTest(cfg=cfg), self.assertRaises(ValueError):
                generate_gauge(sm,cfg)
        with self.assertRaises(ValueError):
            generate_gauge(example("mixing"), {"abelian_basis":"inverse_metric",
                                                 "abelian_symbols":[["a","b"],["c","d"]]})
        r["flow"]["beta"]["g3"] = "0"
        with self.assertRaises(ValueError):
            attach_system({},r)
