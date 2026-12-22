# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Verify a specified generalized CP on a compiled 4D classical action."""
from __future__ import annotations

from collections import defaultdict
from copy import deepcopy
from itertools import product
from math import prod

try:
    import sympy as sp
except ImportError as exc:
    raise ImportError("The cp command needs SymPy. Install model-analysis[flavour].") from exc

from physics_core import Basis, ParameterPoint, ResourceLimit, source_digest
from physics_core.schema import check_keys

from . import __version__
from .flavour_input import complex_coordinates, real_coordinates
from .flavour_polynomial import PolynomialSpace
from .flavour_vacuum import _read_background
from .mass_common import exact, matrix_strings, zero
from .session import _resolve


def _is_zero(value):
    """Compare an affine expression coefficient by coefficient, including radicals."""
    if not value:
        return True
    value = sp.expand(sp.simplify(value))
    if value.free_symbols:
        coefficients = sp.Poly(value, *sorted(value.free_symbols, key=str)).coeffs()
        return all(_is_zero(v) for v in coefficients)
    if value.is_zero is not None:
        return value.is_zero
    # Do not treat the absence of an elementary simplification as a counterexample.
    try:
        return sp.polys.numberfields.to_number_field(value).rep.is_zero
    except (NotImplementedError, sp.PolynomialError, sp.polys.polyerrors.NotAlgebraic) as exc:
        raise ResourceLimit("Could not certify a CP coefficient identity exactly.") from exc


def _test(left, right, charge):
    """Retain a witness of failure in the ordered graded component basis."""
    charge(len(left) + len(right))
    mismatch, witness = 0, None
    for key in sorted(left.keys() | right.keys()):
        before, after = left.get(key, sp.S.Zero), right.get(key, sp.S.Zero)
        if not _is_zero(after - before):
            mismatch += 1
            if witness is None:
                witness = {"components": [list(x) for x in key],
                           "coefficient": str(before), "transformed": str(after),
                           "residual": str(sp.simplify(after - before))}
    return {"invariant": not mismatch, "mismatches": mismatch, "first_mismatch": witness}


def _connections(lag, charge):
    """Complex conjugation on the compact basis preserves the algebra and metric."""
    signs = {}
    for vector in lag["gauge"]["gauge_fields"]:
        names = vector["basis"]
        action = [1 if name.startswith("R") else -1 for name in names]
        charge(len(names)**2 + len(vector["structure_constants"]))
        for row in vector["structure_constants"]:
            if action[row["a"]]*action[row["b"]] != action[row["c"]]:
                raise ArithmeticError("CP does not preserve a gauge structure constant.")
        for i, row in enumerate(vector["kinetic_metric"]):
            for j, value in enumerate(row):
                if action[i] != action[j] and exact(value) != 0:
                    raise ArithmeticError("CP does not preserve the gauge kinetic metric.")
        signs[vector["factor"]] = dict(zip(names, action))
    for term in lag["matter_kinetic"]:
        for interaction in term["covariant_derivative"]:
            for label, matrix in interaction["actions"].items():
                charge(len(matrix)**2)
                sign = signs[interaction["factor"]][label]
                if any(not zero(x.conjugate()-sign*x) for row in matrix
                       for entry in row if (x := exact(entry)) != 0):
                    raise ArithmeticError("Gauge conjugation is inconsistent between representations.")
    for field in lag["field_basis"]:
        matrices = [f["metric"] for f in field["internal_factors"]]
        matrices.extend(field["reality_factors"] or [])
        for matrix in matrices:
            charge(len(matrix)**2)
            if any(not zero(sp.im(exact(c))) for row in matrix for c in row):
                raise ResourceLimit("A complex metric or reality map needs a separate CP intertwiner.")
    return signs


class _CP:
    """CP is unitary on the Fock space. Coefficients in the action are held fixed."""

    def __init__(self, space, lag):
        self.space = space
        self.lorentz = {f["field"]: f["lorentz"] for f in lag["field_basis"]}
        self.reality = {f["field"]: f["reality_factors"] for f in lag["field_basis"]}
        self.cache = {}

    def _component(self, component):
        name, flavour, left, right, *internal = component
        field = name.removeprefix("~")
        if self.reality[field] is not None:
            # Real multiplet in a weight basis, phi* = C phi.
            rows = [[(j, exact(x)) for j, x in enumerate(matrix[i]) if x]
                    for matrix, i in zip(self.reality[field], internal)]
            self.space._charge(prod(map(len, rows)))
            return tuple(((name, flavour, 0, 0, *(j for j, _ in items)),
                          prod(x for _, x in items)) for items in product(*rows))
        bar = field if name.startswith("~") else "~" + field
        spin = self.lorentz[field]
        if name.startswith("~"):
            spin = spin[::-1]
        if spin == ["0", "0"]:
            return (((bar, flavour, 0, 0, *internal), sp.S.One),)
        # sigma_2 for left Weyl, -sigma_2 for right Weyl. A barred spinor
        # has the opposite chirality and the conjugate intrinsic phase.
        if spin == ["1/2", "0"]:
            return (((bar, flavour, 0, 1-left, *internal), sp.I*(2*left-1)),)
        if spin == ["0", "1/2"]:
            return (((bar, flavour, 1-right, 0, *internal), sp.I*(1-2*right)),)
        raise ResourceLimit("CP supports four-dimensional scalars and Weyl fields.")

    def apply(self, polynomial, X=None):
        # P(X phi*) is obtained by a flavour substitution followed by CP
        # of the slots. Neither operation conjugates the original couplings.
        rotated = self.space.rotate(polynomial, X) if X is not None else polynomial
        out = defaultdict(lambda: sp.S.Zero)
        for monomial, coefficient in rotated.items():
            for slot in monomial:
                if slot not in self.cache:
                    self.cache[slot] = self._component(slot)
            choices = [self.cache[slot] for slot in monomial]
            self.space._charge(prod(map(len, choices)))
            for factors in product(*choices):
                key, sign = self.space._canonical(tuple(slot for slot, _ in factors))
                if sign:
                    out[key] += sign*coefficient*prod(v for _, v in factors)
        return {k: sp.expand(v) for k, v in out.items() if v != 0}


def _background(lag, order, X, entries, charge):
    directions, records = _read_background(lag, entries, charge)
    original, image = {}, defaultdict(lambda: sp.S.Zero)
    position = {tuple(slot): i for i, slot in enumerate(order)}
    for slot, components in directions.items():
        j = position[slot]
        for indices, value in components.items():
            original[(slot, indices)] = value
            charge(len(order))
            for i, target in enumerate(order):
                if X[i, j] != 0:
                    image[tuple(target), indices] += X[i, j]*sp.conjugate(value)
    residuals = []
    for slot, indices in sorted(original.keys() | image.keys()):
        before = original.get((slot, indices), 0)
        after = image.get((slot, indices), 0)
        if not _is_zero(after - before):
            residuals.append({"field": slot[0], "flavour": slot[1], "indices": list(indices),
                              "value": str(before), "transformed": str(sp.simplify(after))})
    return {"vevs": records, "fixed": not residuals, "mismatches": residuals}


def analyze_cp(document, configuration=None, *, X=None, max_weights=20000, max_monomials=20000,
               max_components=4096, max_entries=2_000_000, max_rep_dimension=128,
               max_gauge_generators=128, max_flavour_generators=64, max_operations=2_000_000):
    """Test a fixed generalized CP, holding couplings fixed in the field substitution.

    A negative result excludes only this X. Unspecified independent couplings
    are indeterminates, so the test then checks a common symmetry of the family.
    """
    source, compile_action = _resolve(document)
    if isinstance(configuration, ParameterPoint):
        if configuration.model_id != source.model_id:
            raise ValueError("CP parameter point belongs to a different model.")
        configuration = configuration.to_document()
    config = deepcopy(configuration) if configuration is not None else {}
    check_keys(config, {"parameters", "real_symbols", "unspecified", "matrices", "vevs", "X"},
               "CP configuration")
    if X is not None:
        if "X" in config:
            raise ValueError("Specify X only once.")
        config["X"] = deepcopy(X)
    point_input = {k: v for k, v in config.items() if k != "X"}
    compile_limits = dict(max_weights=max_weights, max_monomials=max_monomials,
                          max_components=max_components, max_entries=max_entries,
                          max_rep_dimension=max_rep_dimension, max_gauge_generators=max_gauge_generators)
    limits = dict(compile_limits, max_flavour_generators=max_flavour_generators, max_operations=max_operations)
    if any(type(v) is not int or v < 1 for v in limits.values()):
        raise ValueError("CP resource limits must be positive integers.")
    table = source.to_document()
    result = dict(task="cp", version=__version__, status="partial", model_id=source.model_id,
                  source_model_sha256=source.source_model_sha256, structured_input=table,
                  configuration=point_input, configuration_sha256=source_digest(point_input),
                  cp_configuration=config, cp_configuration_sha256=source_digest(config),
                  limits=limits, diagnostics=[], cp_invariant=None, canonical_cp_invariant=None,
                  vacuum_invariant=None, cp_square=None, background=None,
                  scope={
                      "action": "Classical 4D renormalizable scalar and Weyl action, canonical kinetic terms, "
                                "all topological couplings set to zero. No anomaly or quantum claim.",
                      "transformation": "Fixed X on equal-representation flavour blocks. Scalars X phi*, "
                                        "left/right Weyl +/- X sigma_2 psi* at reflected coordinates.",
                      "internal": "Conjugation on the compact Lie basis, inversion on U(1) and cyclic factors. "
                                  "No general finite group, factor permutation or arbitrary automorphism.",
                      "conclusion": "A failed candidate does not imply CP violation. Independent symbols are "
                                    "tested as polynomial identities, not solved for special points.",
                      "background": "Checks X conjugate(v)=v for the specified representative, without gauge "
                                    "compensation, minimization or a spontaneous CP violation claim."})
    try:
        basis = Basis.from_document(source, max_generators=max_flavour_generators)
        point = ParameterPoint.from_document(basis, point_input)
        blocks, order = basis.blocks, basis.order
        result.update(basis_id=basis.basis_id, point_id=point.point_id, background_id=point.background_id,
                      order=[list(slot) for slot in order], blocks=blocks)
        n = len(order)
        if n*n > max_entries:
            raise ResourceLimit("CP matrix would exceed max_entries.")
        linear = basis.transform(config.get("X", {}))
        X = linear.matrix
        result.update(X=matrix_strings(X), linear_transform_id=linear.transform_id)
        if any(g["kind"] not in ("lie", "u1", "cyclic") for g in table["groups"]):
            result["diagnostics"].append("A general finite factor requires a verified CP automorphism and intertwiners.")
            return result
        if any(f["lorentz"] not in (["0", "0"], ["1/2", "0"], ["0", "1/2"]) for f in table["fields"]):
            result["diagnostics"].append("Unsupported spin in the CP transformation.")
            return result
        lag = compile_action(**compile_limits)
        result["coverage"] = lag["coverage"]
        if lag["status"] != "complete":
            result["diagnostics"].append("Incomplete Lagrangian. No CP claim made.")
            return result
        values, matrices = real_coordinates(lag, point_input, max_entries)
        space = PolynomialSpace(lag, order, max_operations=max_operations)
        space._charge(3*n**3)
        compact = _connections(lag, space._charge)
        poly = space.combine(values)
        cp = _CP(space, lag)
        canonical = cp.apply(poly)
        transformed = cp.apply(poly, X) if X != sp.eye(n) else canonical
        direct = _test(poly, transformed, space._charge)
        ordinary = _test(poly, canonical, space._charge)
        square = (X*X.conjugate()).applyfunc(sp.simplify)
        fermions = {f["id"] for f in table["fields"] if f["statistics"] == "fermion"}
        full_square = sp.diag(*[-1 if name in fermions else 1 for name, _ in order])*square
        expected = space.rotate(poly, full_square)
        if not _test(expected, cp.apply(transformed, X), space._charge)["invariant"]:
            raise ArithmeticError("Direct CP iteration disagrees with (-1)^F X X*.")
        second = _test(poly, expected, space._charge)
        if direct["invariant"] and not second["invariant"]:
            raise ArithmeticError("CP holds but its square does not.")
        background = (_background(lag, order, X, config["vevs"], space._charge)
                      if "vevs" in config else None)
        unknowns = sorted({str(s) for c in values.values() for s in c.free_symbols})
        result.update(
            status="complete", cp_invariant=direct["invariant"],
            canonical_cp_invariant=ordinary["invariant"],
            vacuum_invariant=(background["fixed"] if background is not None else None),
            background=background, test=direct, canonical_test=ordinary,
            cp_square={"flavour": matrix_strings(square), "including_spin": matrix_strings(full_square),
                       "flavour_identity": all(_is_zero(x) for x in square-sp.eye(n)),
                       "iteration_verified": True, "action_invariant": second["invariant"]},
            parameters=complex_coordinates(values), matrices=matrices, free_symbols=unknowns,
            interpretation="common_identity" if unknowns else "fixed_coefficients",
            compact_generator_signs=compact,
            topological_couplings_set_to_zero=[e["coupling"] for e in lag["gauge"]["topological_terms"]],
            component_monomials=len(poly), operations=space.operations)
    except ResourceLimit as exc:
        result["diagnostics"].append(str(exc))
    return result
