# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Independent component-level checks of flavour substitutions."""

import unittest

import sympy as sp

from model_analysis.flavour_polynomial import PolynomialSpace
from model_analysis.lagrangian import compile_lagrangian
from model_analysis.lie import ResourceLimit


def pair():
    return compile_lagrangian({
        "groups": [{"id": "Y", "kind": "u1"}],
        "fields": [{"id": "S", "spin": "scalar", "flavours": 2, "reps": {"Y": 1}}],
    })


def singlets():
    return compile_lagrangian({"groups": [], "fields": [{"id": "N", "spin": "weyl", "flavours": 2}]})


def nonzero(values):
    return {k: v for k, v in values.items() if v != 0}


class FlavourPolynomialTests(unittest.TestCase):
    def test_charged_pair_quartic_and_conjugate(self):
        space = PolynomialSpace(pair(), [("S", 0), ("S", 1)])
        # D^2 = (|S1|^2-|S2|^2)^2 goes to (S1* S2 + S2* S1)^2.
        d2 = space.combine({"c_V_5": 1, "c_V_10": -2, "c_V_13": 1})
        self.assertEqual(sorted(d2.values()), [-1, -1, 2])  # L = -V
        U = sp.Matrix([[1, 1], [1, -1]]) / sp.sqrt(2)
        b2 = space.rotate(d2, U)
        self.assertEqual(nonzero(space.project(b2)), {"c_V_8": 2, "c_V_10": 2})
        self.assertEqual(space.rotate(b2, U.H), d2)
        # A common U(1) rotation must act trivially on all conjugate pairs.
        for column in space.basis.values():
            self.assertEqual(space.variation(column, sp.I*sp.eye(2)), {})
            self.assertEqual(space.rotate(column, sp.I*sp.eye(2)), column)

    def test_majorana_transpose_congruence_and_imaginary_columns(self):
        space = PolynomialSpace(singlets(), [("N", 0), ("N", 1)])
        values = {"c_M_1.re": 2, "c_M_1.im": 1, "c_M_2.re": 6, "c_M_3.im": 3}
        M = sp.Matrix([[2 + sp.I, 3], [3, 3*sp.I]])
        U = sp.Matrix([[1, sp.I], [sp.I, 1]]) / sp.sqrt(2)
        coordinates = space.project(space.rotate(space.combine(values), U))

        def coeff(i):
            return coordinates[f"c_M_{i}.re"] + sp.I*coordinates[f"c_M_{i}.im"]

        recovered = sp.Matrix([[coeff(1), coeff(2)/2], [coeff(2)/2, coeff(3)]])
        self.assertEqual((recovered - U.T*M*U).applyfunc(sp.expand), sp.zeros(2))
        self.assertEqual(sp.expand(recovered.det() - M.det()), 0)

    def test_fermionic_exchange_and_repeated_slots(self):
        space = PolynomialSpace(singlets(), [("N", 0), ("N", 1)])
        a, b = ("N", 0, 0, 0), ("N", 1, 0, 0)
        # Both slot replacements by the infinitesimal off-diagonal generator
        # vanish by Grassmann antisymmetry. A finite swap changes the sign.
        poly = {(a, b): sp.S.One}
        self.assertEqual(space.variation(poly, sp.Matrix([[0, 1], [-1, 0]])), {})
        self.assertEqual(space.rotate(poly, sp.Matrix([[0, 1], [1, 0]])), {(a, b): -1})

    def test_real_generator_variation_agrees_with_expanded_curve(self):
        space = PolynomialSpace(pair(), [("S", 0), ("S", 1)])
        a, b, c, t = sp.symbols("a b c t", real=True)
        X = sp.Matrix([[sp.I*a, b + sp.I*c], [-b + sp.I*c, 0]])
        p = space.combine({"c_V_3": 2, "c_V_8": 1, "c_V_12": 3})
        delta = space.variation(p, X)
        q = space.rotate(p, sp.eye(2) + t*X)
        self.assertEqual(delta, nonzero({k: v.coeff(t) for k, v in q.items()}))
        self.assertEqual(space.combine(space.project(delta)), delta)

    def test_symbolic_yukawa_rotation_across_distinct_field_names(self):
        report = compile_lagrangian({"groups": [], "fields": [
            {"id": "L", "spin": "weyl"}, {"id": "R", "spin": "weyl"},
            {"id": "S", "spin": "scalar", "reality": "real"}]})
        space = PolynomialSpace(report, [("R", 0), ("S", 0), ("L", 0)])
        a, b = sp.symbols("a b", real=True)
        poly = space.combine({"c_Y_1.re": a, "c_Y_1.im": b})
        U = sp.Matrix([[0, 0, 1], [0, 1, 0], [sp.I, 0, 0]])
        self.assertEqual(nonzero(space.project(space.rotate(poly, U))),
                         {"c_Y_3.re": -a, "c_Y_3.im": -b})

    def test_standard_model_roundtrip_all_coordinates(self):
        report = compile_lagrangian({"include_sm": True, "fields": []})
        order = [(f["id"], i) for f in report["structured_input"]["fields"] for i in range(f["flavours"])]
        space = PolynomialSpace(report, order)
        self.assertEqual(len(space.basis), 56)
        values = {k: sp.Symbol(k, real=True) for k in space.basis}
        U = sp.eye(len(order))
        start = order.index(("L", 0))
        U[start:start+2, start:start+2] = sp.Matrix([[1, sp.I], [sp.I, 1]]) / sp.sqrt(2)
        transformed = space.project(space.rotate(space.combine(values), U))
        self.assertNotEqual(transformed, values)
        self.assertEqual(space.project(space.rotate(space.combine(transformed), U.H)), values)

    def test_invalid_projection_and_budgets(self):
        lag = pair()
        order = [("S", 0), ("S", 1)]
        with self.assertRaises(ValueError):
            PolynomialSpace({**lag, "status": "partial"}, order)
        with self.assertRaises(ValueError):
            PolynomialSpace(lag, order[:1]*2)
        with self.assertRaises(ResourceLimit):
            PolynomialSpace(lag, order, max_operations=1)
        space = PolynomialSpace(lag, order)
        with self.assertRaises(ValueError):
            space.rotate({}, sp.eye(3))
        with self.assertRaisesRegex(ValueError, "Unknown"):
            space.combine({"typo": 0})
        with self.assertRaisesRegex(ValueError, "span"):
            space.project({(): sp.S.One})
        with self.assertRaisesRegex(ValueError, "Hermitian"):
            space.project({key: sp.I*value for key, value in space.basis["c_V_1"].items()})
        self.assertEqual(nonzero(space.project({})), {})
        limit = space.operations
        space = PolynomialSpace(lag, order, max_operations=limit)
        with self.assertRaises(ResourceLimit):
            for _ in range(1 + limit // 16):
                space.rotate(space.basis["c_V_5"], sp.ones(2))
