# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Independent mass reconstructions for the convenient flavour matrix inputs."""

from fractions import Fraction
import json
import unittest

import sympy as sp

from model_analysis.flavour_input import exact_scalar, real_coordinates
from model_analysis.flavour_matrices import resolve_matrices
from model_analysis.lagrangian import compile_lagrangian
from model_analysis.lie import ResourceLimit
from model_analysis.mass_fermion import build_fermion_sector
from model_analysis.mass_scalar import build_scalar_sector
from model_analysis.vev_shift import shift_action


def field(name, spin="weyl", n=2, **more):
    return dict(id=name, spin=spin, flavours=n, **more)


def action(*fields, groups=None):
    return compile_lagrangian({"groups": groups or [], "fields": list(fields)})


def assign(lag, factors, matrix, **options):
    return resolve_matrices(lag, [{"factors": factors, "matrix": matrix}], exact_scalar, **options)


def reconstruct(lag, values, vevs=None, scalar=False):
    symbols = {t["id"]: sp.S.Zero for t in lag["parameters"]}
    symbols.update(values)
    report = {**lag, "broken_lagrangian": shift_action(lag, vevs or {})}
    if scalar:
        sector = build_scalar_sector(report, symbols=symbols)
        return sector["kinetic_matrix"].inv() * sector["mass_squared_matrix"]
    return build_fermion_sector(report, symbols=symbols)["mass_matrix"]


class FlavourMatrixTests(unittest.TestCase):
    def test_scalar_hermitian_phase_and_rank(self):
        lag = action(field("H", "scalar"))
        values, summary = assign(lag, ["~H", "H"], [[1, "1+I"], ["1-I", 2]])
        # Realification of m^2, with Re and Im ordered consecutively per flavour.
        self.assertEqual(reconstruct(lag, values, scalar=True), sp.Matrix([
            [1, 0, 1, -1], [0, 1, 1, 1], [1, 1, 2, 0], [-1, 1, 0, 2]]))
        self.assertEqual((summary[0]["rank"], summary[0]["rank_kind"]), (1, "exact"))
        json.dumps(summary)

    def test_real_triplet_mass_uses_kinetic_and_reality_metrics(self):
        lag = action(field("T", "scalar", reality="real", reps={"W": [2]}),
                     groups=[{"id": "W", "kind": "lie", "family": "A", "rank": 1}])
        values, _ = assign(lag, ["T", "T"], [[1, 2], [2, 3]])
        self.assertEqual(reconstruct(lag, values, scalar=True),
                         sp.kronecker_product(sp.Matrix([[1, 2], [2, 3]]), sp.eye(3)))

    def test_left_and_conjugate_right_majorana(self):
        for spin, slot in [("weyl", "N"), ("right_weyl", "~N")]:
            with self.subTest(spin=spin):
                lag = action(field("N", spin))
                values, _ = assign(lag, [slot, slot], [[1, "I"], ["I", 3]])
                self.assertEqual(reconstruct(lag, values), sp.Matrix([[1, sp.I], [sp.I, 3]]))

    def test_rectangular_dirac_with_reversed_fermion_order(self):
        lag = action(field("A"), field("Z", n=1))
        values, _ = assign(lag, ["Z", "A"], [[2, "I"]])
        transpose, _ = assign(lag, ["A", "Z"], [[2], ["I"]])
        self.assertEqual(values, transpose)
        self.assertEqual(reconstruct(lag, values), sp.Matrix([
            [0, 0, 2], [0, 0, sp.I], [2, sp.I, 0]]))

    def test_yukawa_conjugate_slot_vev_and_grassmann_sign(self):
        lag = action(field("A"), field("Z", n=1), field("H", "scalar", n=1))
        values, _ = assign(lag, ["Z", "A", "~H"], [[1, "I"]])
        forward, _ = assign(lag, ["A", "Z", "~H"], [[1], ["I"]])
        self.assertEqual(values, forward)
        self.assertEqual(reconstruct(lag, values, {("H", 0, 0, 0): {(): Fraction(2)}}),
                         sp.Matrix([[0, 0, 2], [0, 0, 2*sp.I], [2, 2*sp.I, 0]]))

    def test_symmetric_yukawa_with_single_real_scalar(self):
        lag = action(field("N"), field("H", "scalar", n=1, reality="real"))
        values, _ = assign(lag, ["N", "N", "H"], [[1, 2], [2, 3]])
        self.assertEqual(reconstruct(lag, values, {("H", 0, 0, 0): {(): Fraction(3)}}),
                         3 * sp.Matrix([[1, 2], [2, 3]]))

    def test_sm_down_yukawa_in_conjugate_compiler_orientation(self):
        lag = compile_lagrangian({"include_sm": True, "fields": []})
        values, _ = assign(lag, ["Q", "dc", "~Phi"], [[1, "I", 0], [0, 2, 0], [0, 0, 3]])
        symbols = {t["id"]: sp.S.Zero for t in lag["parameters"]}
        symbols.update(values)
        vev = {("Phi", 0, 0, 0, 0, 1, 0): {(): Fraction(1)}}
        sector = build_fermion_sector({**lag, "broken_lagrangian": shift_action(lag, vev)},
                                      symbols=symbols)
        down = [r["index"] for r in sector["coordinates"]
                if r["field"] == "Q" and r["internal_indices"][1] == 1]
        rows = sector["mass_matrix"].extract(down, range(len(sector["coordinates"])))
        y = sp.Matrix([[1, sp.I, 0], [0, 2, 0], [0, 0, 3]])
        self.assertEqual(rows*rows.H, sp.kronecker_product(y*y.H, sp.eye(3)))

    def test_parameter_sharing_rank_and_overlap(self):
        lag = action(field("N"))
        entry = {"factors": ["N", "N"], "matrix": [["m", "m"], ["m", "m"]]}
        config = {"real_symbols": ["m"], "matrices": [entry], "unspecified": "error"}
        values, summary = real_coordinates(lag, config, 10000)
        self.assertEqual(values["c_M_2.re"], -sp.Symbol("m", real=True))
        self.assertEqual((summary[0]["rank"], summary[0]["rank_kind"]), (1, "generic"))
        with self.assertRaisesRegex(ValueError, "Duplicate"):
            real_coordinates(lag, {**config, "matrices": [entry, entry]}, 10000)
        with self.assertRaisesRegex(ValueError, "both matrices and parameters"):
            real_coordinates(lag, {**config, "parameters": {"c_M_1": 0}}, 10000)

    def test_antisymmetric_pseudoreal_mass_not_a_symmetric_matrix(self):
        lag = action(field("L", reps={"W": [1]}),
                     groups=[{"id": "W", "kind": "lie", "family": "A", "rank": 1}])
        with self.assertRaisesRegex(ValueError, "unique internal contraction"):
            assign(lag, ["L", "L"], [[1, 0], [0, 1]])

    def test_invalid_input_and_resource_limits(self):
        lag = action(field("N"), field("S", "scalar", reality="real"))
        for slots, entries in [(["N", "N"], [[1]]), (["N", "N"], [[1, 2], [1, 2]]),
                               (["N", "unknown"], [[1, 0], [0, 1]]),
                               (["S", "S"], [[1, "I"], ["-I", 2]]),
                               (["S", "S"], [[1, 2], [0, 3]]),
                               (["N", "N", "S"], [[1, 2], [2, 3]])]:
            with self.subTest(slots=slots, matrix=entries), self.assertRaises(ValueError):
                assign(lag, slots, entries)
        with self.assertRaises(ResourceLimit):
            assign(lag, ["N", "N"], [[1, 0], [0, 1]], max_entries=5)
        with self.assertRaises(ValueError):
            resolve_matrices({**lag, "status": "partial"}, [], exact_scalar)


if __name__ == "__main__":
    unittest.main()
