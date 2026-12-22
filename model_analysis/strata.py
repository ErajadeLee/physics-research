# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact changes of connected classical flavour symmetry on a real affine line."""
from __future__ import annotations

from copy import deepcopy

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from physics_core import Basis, ParameterPoint, ResourceLimit, source_digest
from physics_core.schema import check_keys
from physics_core.algebra import real_coefficient_field as _field
from . import __version__
from .flavour import _constraint_matrix, _linear_combination, _variation_rows
from .flavour_algebra import describe_algebra
from .flavour_input import (complex_coordinates, exact_scalar, flavour_symbols, gauge_basis,
                            kinetic_basis, real_coordinates)
from .flavour_polynomial import PolynomialSpace
from .mass_common import matrix_strings
from .session import _resolve


def _exact_matrix(matrix, domain):
    entries = {}
    converted = {}
    for key, expr in matrix.todok().items():
        if expr not in converted:
            converted[expr] = domain.from_sympy(expr)
        value = converted[expr]
        if value:
            entries[key] = value
    return DomainMatrix.from_dok(entries, matrix.shape, domain)


def _rank_witness(matrix, symbol, field, max_degree):
    """Select independent columns and then rows over the fraction field."""
    ring = field.poly_ring(symbol)
    system = _exact_matrix(matrix, ring)
    columns = list(system.rref_den()[2])
    independent = system.extract(list(range(matrix.rows)), columns)
    rows = list(independent.transpose().rref_den()[2])
    if len(rows) != len(columns):
        raise ArithmeticError("Inconsistent exact row and column ranks.")
    determinant = system.extract(rows, columns).det()
    minor = sp.Poly(ring.to_sympy(determinant), symbol, domain=field)
    if minor.is_zero:
        raise ArithmeticError("The selected maximal minor vanished identically.")
    if minor.degree() > max_degree:
        raise ResourceLimit("Maximal minor degree exceeds max_degree.")
    proof = {
        "method": "fraction_free_elimination_and_exact_real_roots",
        "domain": str(ring), "rows": matrix.rows, "columns": matrix.cols,
        "generic_rank": len(columns), "minor_rows": rows, "minor_columns": columns,
        "minor": str(minor.as_expr()), "degree": int(minor.degree()),
        "entries": [[i, j, str(v)] for (i, j), v in sorted(matrix.todok().items())],
        "candidates": [], "all_candidates_checked": False,
    }
    return proof, minor


def _action(system, kinetic, gauge, size):
    """Use an exact number-field kernel and verify it before gauge removal."""
    kernel = system.nullspace()
    if not (system * kernel.transpose()).is_zero_matrix:
        raise ArithmeticError("The exact point kernel failed the residual check.")
    basis = [_linear_combination(kinetic, vector, size)
             for vector in kernel.to_Matrix().tolist()]
    try:
        action, representatives = describe_algebra(basis, gauge)
    except ValueError as exc:
        raise ResourceLimit(f"Could not certify the specialized Lie algebra. {exc}") from exc
    action["generators"] = [matrix_strings(x) for x in representatives]
    return {"rank": len(kinetic) - len(basis), "dimension": action["dimension"],
            "kernel_verified": True, "action": action}


def _point_config(config, substitution):
    """Specialize only explicit bindings, keeping independent coefficients free."""
    symbols = {str(p): p for p in substitution}

    def evaluate(value):
        expr = exact_scalar(value, symbols)
        if not expr.free_symbols:
            return value
        return str(sp.expand(expr.xreplace(substitution)))

    point = deepcopy(config)
    point.pop("real_symbols", None)
    for name, value in point.get("parameters", {}).items():
        point["parameters"][name] = evaluate(value)
    for entry in point.get("matrices", []):
        entry["matrix"] = [[evaluate(v) for v in row] for row in entry["matrix"]]
    return point


def _split_independents(rows, parameters):
    """Contract only the constant and chosen coordinates in each variation."""
    for row in rows:
        affine = {}
        for (part, symbol), terms in row.items():
            if symbol is None or symbol in parameters:
                affine[part, symbol] = terms
            else:
                # Each free coefficient supplies a separate constraint, even
                # when several coefficients vary the same component monomial.
                yield {(part, None): terms}
        if affine:
            yield affine


def _constraints(lag, values, blocks, order, parameters, limits):
    kinetic = list(kinetic_basis(blocks, len(order)))
    if len(kinetic)**2 > limits["max_entries"]:
        raise ResourceLimit("The kernel basis may exceed max_entries.")
    variables = sp.symbols(f"x0:{len(kinetic)}", cls=sp.Dummy, real=True)
    variation = _linear_combination(kinetic, variables, len(order))
    space = PolynomialSpace(lag, order, max_operations=limits["max_operations"])
    polynomial = space.combine(values)
    change = space.variation(polynomial, variation)
    rows = _variation_rows(change, variables, limits["max_entries"])
    args = (len(kinetic), limits["max_entries"])
    # Split all directions to find a constant generator over the ambient family.
    # Contract the chosen coordinates to obtain the affine pointwise matrix.
    stack = _constraint_matrix(rows, *args)
    pencil = _constraint_matrix(_split_independents(rows, parameters), *args,
                                 point={p: p for p in parameters})
    return kinetic, stack, pencil, space.operations


def _stratify(report, basis, lag, config, parameter):
    blocks, order = basis.blocks, basis.order
    limits = report["limits"]
    values, matrices = real_coordinates(lag, config, limits["max_entries"])
    independent = set().union(*(v.free_symbols for v in values.values())) - {parameter}
    report["independent_symbols"] = sorted(map(str, independent))
    if independent and report["independent_mode"] != "common":
        raise ResourceLimit("Additional independent coefficients remain. Bind them or opt into independent_mode=common.")
    if independent:
        report["scope"]["independent"] = (
            "At every fixed parameter value, generators must preserve the action for all values of "
            "the remaining independent coefficients. Accidental enhancements from tuning those are outside scope."
        )
    report.update(parameters=complex_coordinates(values), matrices=matrices)
    kinetic, stack, pencil, work = _constraints(lag, values, blocks, order, (parameter,), limits)
    report["polynomial_operations"] = work
    gauge = gauge_basis(lag["structured_input"], order)
    algebra = (kinetic, gauge, len(order))
    field = _field(stack.todok().values(), limits["max_degree"])
    common = _action(_exact_matrix(stack, field), *algebra)
    report["common"] = common
    certificate, minor = _rank_witness(pencil, parameter, field, limits["max_degree"])
    report["certificate"] = certificate
    rank = certificate["generic_rank"]
    gauge_dim = common["action"]["gauge_dimension"]
    generic_dim = len(kinetic) - rank - gauge_dim
    if generic_dim < common["dimension"]:
        raise ArithmeticError("The generic kernel cannot be smaller than the common kernel.")

    # A nonzero rank-r minor guarantees rank r off its zeros. A zero of
    # this particular minor is only a candidate until the full matrix drops.
    roots = minor.real_roots(multiple=False)
    if len(roots) > limits["max_candidates"]:
        raise ResourceLimit("Too many real candidate roots for max_candidates.")
    for root, multiplicity in roots:
        specialized = pencil.xreplace({parameter: root})
        point_field = _field(specialized.todok().values(), limits["max_degree"])
        system = _exact_matrix(specialized, point_field)
        point_rank = len(system.rref_den()[2])
        if point_rank > rank:
            raise ArithmeticError("A specialized rank exceeds the generic rank.")
        witness = {"value": str(root), "multiplicity": int(multiplicity),
                   "rank": point_rank, "rank_drop": rank - point_rank}
        certificate["candidates"].append(witness)
        if point_rank == rank:
            continue
        point = _action(system, *algebra)
        if point["rank"] != point_rank or point["dimension"] != generic_dim + rank - point_rank:
            raise ArithmeticError("Inconsistent certified rank and quotient dimension.")
        point_config = _point_config(config, {parameter: root})
        point_id = ParameterPoint.from_document(basis, point_config).point_id
        report["special_points"].append(dict(point, **witness, configuration=point_config, point_id=point_id))

    excluded = [p["value"] for p in report["special_points"]]
    certificate["all_candidates_checked"] = True
    report["generic"] = {
        "rank": rank, "before_quotient_dimension": len(kinetic) - rank,
        "gauge_dimension": gauge_dim, "dimension": generic_dim,
        "domain": "real_line_except", "excluded_values": excluded,
        "coincides_with_common": common["dimension"] == generic_dim,
    }
    report["status"] = "complete"


def analyze_strata(document, configuration=None, *, max_weights=20000, max_monomials=20000,
                   max_components=4096, max_entries=2_000_000, max_rep_dimension=128,
                   max_gauge_generators=128, max_flavour_generators=64, max_operations=2_000_000,
                   max_degree=32, max_candidates=64):
    """Certify the rank stratification of one affine real coupling family.

    Pass a model document, a Physics Core Model, or an AnalysisSession. A
    complete result concerns the dimension of the connected symmetry, not
    all possible changes of algebra type at fixed dimension.
    """
    compile_limits = dict(max_weights=max_weights, max_monomials=max_monomials,
                          max_components=max_components, max_entries=max_entries,
                          max_rep_dimension=max_rep_dimension, max_gauge_generators=max_gauge_generators)
    limits = dict(compile_limits, max_flavour_generators=max_flavour_generators,
                  max_operations=max_operations, max_degree=max_degree, max_candidates=max_candidates)
    if any(type(x) is not int or x < 1 for x in limits.values()):
        raise ValueError("Stratification budgets must be positive integers.")
    model, compile_action = _resolve(document.model if isinstance(document, Basis) else document)
    if isinstance(configuration, ParameterPoint):
        if configuration.model_id != model.model_id:
            raise ValueError("The parameter family belongs to a different model.")
        configuration = configuration.to_document()
    config = {} if configuration is None else deepcopy(configuration)
    check_keys(config, {"real_symbols", "parameters", "unspecified", "matrices", "independent_mode"},
               "Strata configuration")
    mode = config.get("independent_mode", "reject")
    if mode not in ("common", "reject"):
        raise ValueError("independent_mode must be common or reject.")
    bindings = {k: v for k, v in config.items() if k != "independent_mode"}
    symbols = flavour_symbols(config.get("real_symbols", []))
    report = {
        "task": "strata", "version": __version__, "status": "partial",
        "model_id": model.model_id, "source_model_sha256": model.source_model_sha256,
        "structured_input": model.to_document(), "configuration": config,
        "configuration_sha256": source_digest(config), "limits": limits, "diagnostics": [],
        "common": None, "generic": None, "special_points": [], "certificate": None,
        "independent_mode": mode,
        "scope": {
            "action": "Connected classical flavour symmetry modulo represented gauge U(1) directions.",
            "common": "Generators independent of the parameter that preserve every member of the family.",
            "generic": "Pointwise dimension only. No claim about algebra type at fixed rank.",
            "special_points": "Real rank drops with exact generators and Lie brackets. No vacuum or quantum test.",
        },
    }
    if len(symbols) != 1:
        report["diagnostics"].append("Exactly one real_symbols entry is required for affine-line stratification.")
        return report
    parameter, = symbols.values()
    try:
        basis = Basis.from_document(model, max_generators=max_flavour_generators)
        family = ParameterPoint.from_document(basis, bindings)
        report.update(parameter=str(parameter), family_id=family.point_id, basis_id=basis.basis_id,
                      blocks=basis.blocks, order=[list(slot) for slot in basis.order])
        lag = compile_action(**compile_limits)
        report["coverage"] = lag["coverage"]
        if lag["status"] != "complete":
            report["diagnostics"].append("Incomplete classical action. No stratification certified.")
            return report
        _stratify(report, basis, lag, bindings, parameter)
    except (ResourceLimit, NotImplementedError, ArithmeticError, sp.polys.polyerrors.BasePolynomialError) as exc:
        report["diagnostics"].append(str(exc) or "Exact polynomial certification unavailable.")
    return report
