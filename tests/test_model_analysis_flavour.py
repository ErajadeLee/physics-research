# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""End-to-end checks on precisely specified couplings, backgrounds and basis changes."""
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from model_analysis.analysis import read_model_document
from model_analysis.flavour import analyze_flavour
from model_analysis.flavour_input import exact_scalar
from model_analysis.render_flavour import write_flavour_markdown

EXAMPLES = Path(__file__).resolve().parents[1]/"model_analysis/examples"


def example(name):
    return read_model_document(EXAMPLES/(name+".json"))


def pair():
    return example("flavour_pair")


def matrix_config(factors, matrix):
    return {"unspecified": "zero", "matrices": [{"factors": factors, "matrix": matrix}]}


class FlavourTests(unittest.TestCase):
    def test_two_charged_scalars_four_independent_quartic_controls(self):
        # Unit masses, quartics R², R²+D², R²+B² and R²+D²+2B².
        for a, b, c, dimension in [(1, 2, 0, 3), (2, 0, 0, 1), (1, 4, 2, 1), (2, 4, 4, 0)]:
            with self.subTest(coefficients=(a,b,c)):
                cfg = matrix_config(["~S","S"], [[1,0],[0,1]])
                cfg["parameters"] = {"c_V_5": a, "c_V_13": a, "c_V_8": c, "c_V_10": b}
                r = analyze_flavour(pair(), cfg)
                self.assertEqual(r["action"]["dimension"], dimension)
                self.assertEqual(r["action"]["gauge_dimension"], 1)
                self.assertEqual(r["action"]["non_abelian"], dimension == 3)
                self.assertEqual(r["constraints"]["interpretation"], "fixed_coefficients")
                self.assertIsNone(r["vacuum"])
                self.assertTrue(r["action"]["closure_verified"])
                if c == 2:
                    self.assertNotEqual(r["action"]["generators"][0][0][1], "0")

    def test_universal_generators_vs_single_mass_point(self):
        common = analyze_flavour(pair())
        fixed = analyze_flavour(pair(), matrix_config(["~S","S"], [[1,"I"],["-I",2]]))
        self.assertEqual(common["action"]["dimension"], 0)
        self.assertEqual(common["constraints"]["interpretation"], "common_stabilizer")
        self.assertEqual(fixed["action"]["dimension"], 1)
        self.assertEqual(common["constraints"]["parameter_count"]["local_real_parameters_after_basis_changes_bounds"], [10,10])
        self.assertNotIn("parameter_count", fixed["constraints"])

    def test_non_diagonal_symmetry_and_compensated_vacuum(self):
        for config, d, unbroken in [("flavour_pair_config",1,0),("flavour_pair_su2_config",3,1)]:
            with self.subTest(config=config):
                r = analyze_flavour(pair(), example(config))
                self.assertEqual((r["action"]["dimension"], r["vacuum"]["dimension"]),(d,unbroken))
                self.assertEqual(r["vacuum"]["background"]["compensated_dimension"], unbroken)
                self.assertEqual(r["rotation"]["preserves_action"], d == 3)
                self.assertTrue(r["rotation"]["round_trip_verified"])
                restored = analyze_flavour(pair(), r["rotation"]["configuration"])
                self.assertEqual(restored["action"]["lie_algebra"], r["action"]["lie_algebra"])
                self.assertEqual(restored["vacuum"]["dimension"], unbroken)
                json.dumps(r, allow_nan=False)

    def test_majorana_orthogonal_symmetry_of_degenerate_mass(self):
        m = example("flavour_neutral")
        for x,y,z,d in [(0,0,0,9), (1,1,1,3), (1,2,3,0), (2,2,3,1),
                        (1,0,0,4), (1,"10000000000000001/10000000000000000",3,0), (1,"I",2,1)]:
            with self.subTest(x=x,y=y,z=z):
                cfg = matrix_config(["N","N"], [[x,0,0],[0,y,0],[0,0,z]])
                out = analyze_flavour(m,cfg)
                self.assertEqual(out["action"]["dimension"],d)
        q = analyze_flavour(m, example("flavour_neutral_config"))
        self.assertEqual(q["rotation"]["parameters"]["c_M_2"], "-2*I")
        self.assertEqual(analyze_flavour(m, q["rotation"]["configuration"])["action"]["dimension"],1)

    def test_combine_ids_and_avoid_mixing_distinct_representations(self):
        m = pair()
        m["fields"] = [dict(m["fields"][0], id=label, flavours=1, reps={"Q":charge})
                       for label,charge in [("A",1),("C",2),("B",1)]]
        r = analyze_flavour(m, {"unspecified":"zero","rotations":{"A":[[0,1],[1,0]]}})
        self.assertEqual(r["order"], [["A",0],["B",0],["C",0]])
        self.assertEqual([b["group"] for b in r["blocks"]], ["U(2)", "U(1)"])
        self.assertEqual(r["action"]["dimension"], 4)
        with self.assertRaises(ValueError):
            analyze_flavour(m, {"rotations":{"B":[[1]]}})

    def test_real_scalars_and_declared_global_phases(self):
        m = {"groups":[], "fields":[{"id":"X","spin":"scalar","reality":"real","flavours":3}]}
        r = analyze_flavour(m, {"unspecified":"zero","vevs":[{"field":"X","value":1}]})
        self.assertEqual((r["action"]["dimension"],r["vacuum"]["dimension"]),(3,1))
        with self.assertRaisesRegex(ValueError, "orthogonal"):
            analyze_flavour(m, {"rotations":{"X":[["I",0,0],[0,1,0],[0,0,1]]}})
        m = pair()
        m["groups"][0]["role"] = "global"
        self.assertEqual(analyze_flavour(m, {"unspecified":"zero"})["action"]["dimension"],4)

    def test_full_sm_parameter_bound_and_fixed_yukawa_point(self):
        model = example("sm_fields")
        common = analyze_flavour(model)
        self.assertEqual(common["action"]["dimension"],2)
        count = common["constraints"]["parameter_count"]
        self.assertEqual(common["constraints"]["real_local_coefficients"],56)
        self.assertEqual(count["generic_orbit_dimension_bounds"],[41,41])
        self.assertEqual(count["local_real_parameters_after_basis_changes_bounds"],[15,15])
        self.assertTrue(count["certified_exact"])
        y = analyze_flavour(model, example("flavour_sm_config"))
        self.assertEqual(y["action"]["dimension"],4)
        self.assertEqual(y["vacuum"]["dimension"],4)
        self.assertEqual(y["vacuum"]["background"]["unbroken_gauge_dimension"],9)

    def test_sm_extensions_and_global_discrete_group(self):
        for name in ("st_symmetry_fields","ma_symmetry_fields"):
            with self.subTest(name=name):
                r = analyze_flavour(example(name))
                self.assertEqual(r["status"],"complete")
                self.assertEqual(r["action"]["lie_algebra"],"u(1)")
        m = pair()
        m["groups"].append({"id":"parity","kind":"cyclic","order":2})
        m["fields"] = [{"id":name,"spin":"scalar","reps":{"Q":1,"parity":j}}
                       for j,name in enumerate(["S","T"])]
        self.assertEqual(len(analyze_flavour(m)["blocks"]),2)

    def test_empty_fields_and_replay_independent_coordinates(self):
        m = pair()
        m["fields"] = []
        self.assertEqual(analyze_flavour(m, {"vevs":[]})["action"]["dimension"],0)
        c = {"rotations": example("flavour_pair_config")["rotations"],
             "vevs":[{"field":"S","value":"sqrt(sqrt(2))"}]}
        a = analyze_flavour(pair(), c)
        b = analyze_flavour(pair(), a["rotation"]["configuration"])
        self.assertEqual(b["action"]["dimension"],a["action"]["dimension"])
        self.assertEqual(len(b["constraints"]["real_symbols"]),13)

    def test_limits_do_not_invent_symmetries(self):
        for kw in ({"max_operations":1},{"max_flavour_generators":2},{"max_monomials":1},{"max_components":1}):
            with self.subTest(kw=kw):
                m = pair()
                if "max_components" in kw:
                    # This budget counts internal weight-zero components,
                    # not flavours. U(1) singlet contractions need just one.
                    m["groups"].append({"kind":"lie","family":"A","rank":1,"id":"weak"})
                    m["fields"][0]["reps"]["weak"] = [1]
                r = analyze_flavour(m, **kw)
                self.assertEqual(r["status"],"partial")
                self.assertIsNone(r["action"])
                self.assertTrue(r["diagnostics"])

    def test_invalid_input_is_not_silently_zero(self):
        for c in ({"parameters":{"c_V_1":"I"}},{"parameters":{"c_V_999":0}},{"parameters":{"c_V_1":0.1}},
                  {"real_symbols":["a"], "parameters":{"c_V_1":"a**2"}},{"unspecified":"error"},
                  {"rotations":{"S":[[1,0],[1,1]]}},{"vevs":[{"field":"S","flavour":3,"value":1}]},
                  {"parameters":{"c_V_1":1},**matrix_config(["~S","S"],[[1,0],[0,1]])},
                  {"observables":["decay"]}, {"matrices":None}):
            with self.subTest(config=c), self.assertRaises(ValueError):
                analyze_flavour(pair(),c)
        for v in (0.111, "2.3", "1/0", "a", "sin(1)", "2**123", "sqrt(2.0)", True, "lambda: 2"):
            with self.subTest(value=v), self.assertRaises(ValueError):
                exact_scalar(v)

    def test_report_and_markdown(self):
        with TemporaryDirectory() as work:
            for r in (analyze_flavour(pair(), example("flavour_pair_su2_config")),
                      analyze_flavour(pair(), max_operations=1)):
                file = write_flavour_markdown(r, Path(work)/"report.md")
                text = file.read_text(encoding="utf-8")
                self.assertIn("su(2)" if r["status"] == "complete" else "Calculation incomplete",text)
                self.assertIn(r["version"], text)
