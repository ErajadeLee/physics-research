# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Test which relations a common connected flavour symmetry actually enforces."""
from __future__ import annotations

from copy import deepcopy

import sympy as sp

from physics_core import Basis, ParameterPoint, ResourceLimit, source_digest
from physics_core.algebra import PolynomialIdeal
from physics_core.parameter_relations import parameter_relations
from physics_core.schema import check_keys

from . import __version__
from .flavour_input import flavour_symbols, gauge_basis, real_coordinates
from .session import _resolve
from .strata import _action, _constraints, _exact_matrix, _field


def _common_constraints(pencil, ideal, limits):
    """Collect each variation modulo I, keeping monomials of the normal form separate."""
    rows, entries, normal_forms = {}, {}, {}
    for (i, j), value in pencil.todok().items():
        if value not in normal_forms:
            if value.free_symbols:
                reduced = ideal.reduce(value)
                terms = sp.Poly(reduced, *ideal.symbols, domain="EX").terms()
            else:
                terms = [((0,) * len(ideal.symbols), value)]
            normal_forms[value] = [(m, c) for m, c in terms if c != 0]
        for monomial, coefficient in normal_forms[value]:
            row = rows.setdefault((i, monomial), len(rows))
            entries[row, j] = coefficient
            if len(entries) > limits["max_entries"]:
                raise ResourceLimit("Common-generator constraints exceed max_entries.")
    matrix = sp.SparseMatrix(len(rows), pencil.cols, entries)
    return _exact_matrix(matrix, _field(entries.values(), limits["max_degree"]))


def _enforced(pencil, kernel, symbols, limits):
    # Reapply the constrained generators to the original, unrestricted family.
    # All entries must vanish for the symmetry to survive an arbitrary shift.
    if pencil.rows * kernel.shape[0] > limits["max_entries"]:
        raise ResourceLimit("Generator residuals exceed max_entries.")
    if len(pencil.todok()) * kernel.shape[0] > limits["max_operations"]:
        raise ResourceLimit("Generator products exceed max_operations.")
    residuals = pencil * kernel.to_Matrix().T
    equations = sorted({sp.expand(v) for v in residuals.todok().values()}, key=sp.default_sort_key)
    return PolynomialIdeal(symbols, equations, **{k: limits[k] for k in
                           ("max_terms", "max_degree", "max_operations")})


def _test_family(report, basis, lag, bindings, ideal):
    limits = report["limits"]
    values, _ = real_coordinates(lag, bindings, limits["max_entries"])
    parameters = set().union(*(v.free_symbols for v in values.values()))
    unused = set(ideal.symbols) - parameters
    if unused:
        raise ValueError("Unbound family coordinates: " + ", ".join(sorted(map(str, unused))))
    others = parameters - set(ideal.symbols)
    if others and report["independent_mode"] != "common":
        raise ValueError("Use independent_mode=common to leave other couplings free.")
    report["independent_symbols"] = sorted(map(str, others))
    kinetic, stack, pencil, operations = _constraints(
        lag, values, basis.blocks, basis.order, ideal.symbols, limits)
    gauge = gauge_basis(lag["structured_input"], basis.order)
    domain = _field(stack.todok().values(), limits["max_degree"])
    ambient = _action(_exact_matrix(stack, domain), kinetic, gauge, len(basis.order))
    system = _common_constraints(pencil, ideal, limits)
    special = _action(system, kinetic, gauge, len(basis.order))
    generators = system.nullspace()
    fixed = _enforced(pencil, generators, ideal.symbols, limits)
    # This reverse inclusion checks the certificate also when real feasibility is unknown.
    if fixed.unit_ideal or any(not ideal.contains(g) for g in fixed.groebner_basis):
        raise ArithmeticError("The proposed symmetry fails the constrained action.")
    delta = special["dimension"] - ambient["dimension"]
    if delta < 0:
        raise ArithmeticError("The restricted family lost a common generator.")
    checks = []
    unrestricted = PolynomialIdeal(ideal.symbols, [], **{k: limits[k] for k in
                                  ("max_terms", "max_degree", "max_operations")})
    for expr in report["relations"]:
        remainder = fixed.reduce(expr)
        nontrivial = unrestricted.reduce(expr) != 0
        checks.append({"relation": expr, "remainder": str(remainder),
                       "identity": not nontrivial, "implied": remainder == 0,
                       "protected": bool(nontrivial and remainder == 0 and delta > 0)
                                    if report["domain_status"] == "witnessed" else None})
    meaningful = [c for c in checks if not c["identity"]]
    if report["domain_status"] != "witnessed":
        verdict = "undetermined"
    elif not meaningful:
        verdict = "identity"
    elif all(c["protected"] for c in meaningful):
        verdict = "protected"
    elif any(c["protected"] for c in meaningful):
        verdict = "partly_protected"
    else:
        verdict = "not_established"
    report.update(status="complete", verdict=verdict, ambient_common=ambient,
                  restricted_common=special, dimension_gain=delta, checks=checks,
                  enforced_relations=[str(f) for f in fixed.groebner_basis],
                  certificate={"normal_form_kernel_verified": True,
                               "enforced_subset_of_input_ideal": True,
                               "kinetic_dimension": len(kinetic),
                               "family_variation_shape": list(pencil.shape),
                               "generator_coordinates": [[str(v) for v in row]
                                                         for row in generators.to_Matrix().tolist()],
                               "variation_operations": operations,
                               "reduction_operations": ideal.operations + fixed.operations})


def analyze_protection(model, config, *, max_weights=20000, max_monomials=20000,
                       max_components=4096, max_entries=2_000_000, max_rep_dimension=128,
                       max_gauge_generators=128, max_flavour_generators=64,
                       max_operations=2_000_000, max_degree=32, max_terms=5000):
    """Certify a sufficient *classical*, fixed-family protection condition."""
    compile_limits = dict(max_weights=max_weights, max_monomials=max_monomials,
                          max_components=max_components, max_entries=max_entries,
                          max_rep_dimension=max_rep_dimension, max_gauge_generators=max_gauge_generators)
    algebra_limits = dict(max_degree=max_degree, max_terms=max_terms, max_operations=max_operations)
    limits = dict(compile_limits, max_flavour_generators=max_flavour_generators, **algebra_limits)
    if any(type(v) is not int or v < 1 for v in limits.values()):
        raise ValueError("Protection budgets must be positive integers.")
    model, compile_action = _resolve(model.model if isinstance(model, Basis) else model)
    config = deepcopy(config)
    check_keys(config, {"real_symbols", "relations", "parameters", "matrices",
                        "unspecified", "independent_mode", "spectators"}, "Protection configuration")
    mode = config.get("independent_mode", "reject")
    if mode not in ("common", "reject"):
        raise ValueError("independent_mode must be common or reject.")
    bindings = {k: v for k, v in config.items() if k not in {"relations", "independent_mode", "spectators"}}
    names = config.get("real_symbols")
    symbols = flavour_symbols(names)
    spectators = config.get("spectators", [])
    if not isinstance(spectators, list):
        raise ValueError("spectators must list additional coordinates for downstream use.")
    flavour_symbols(names + spectators)
    relations = config.get("relations")
    if not symbols or not isinstance(relations, list) or not relations:
        raise ValueError("Supply real_symbols and at least one relation.")
    report = dict(task="protection", version=__version__, status="partial", verdict="undetermined",
                  model_id=model.model_id, source_model_sha256=model.source_model_sha256,
                  structured_input=model.to_document(), configuration=config, limits=limits,
                  configuration_sha256=source_digest(config), independent_mode=mode, real_symbols=names + spectators, family_symbols=names, spectators=spectators,
                  relations=relations, domain_status="unknown", diagnostics=[], checks=[],
                  scope={"symmetry": "Common connected classical flavour transformations in the supplied affine family.",
                         "claim": "Only tested variations inside this family. Fixed coordinates remain fixed.",
                         "domain": "Ordinary polynomial ideals. A missing certificate does not rule out other symmetries.",
                         "excluded": "No vacuum, anomaly, threshold or quantum stability assumption."})
    try:
        if len(relations) > max_terms or len(symbols) + len(spectators) > max_terms:
            raise ResourceLimit("Too many relations or coordinates.")
        basis = Basis.from_document(model, max_generators=max_flavour_generators)
        family = ParameterPoint.from_document(basis, bindings)
        report.update(family_id=family.point_id, basis_id=basis.basis_id, order=[list(s) for s in basis.order])
        # Spectators are additional downstream variables, not varied in the local action.
        record = parameter_relations(report)
        ideal = PolynomialIdeal(tuple(symbols.values()), relations, **algebra_limits)
        info = ideal.describe()
        report.update(domain_status=info["real_status"], witness=info["witness"],
                      input_basis=info["groebner_basis"])
        if report["domain_status"] == "empty":
            report.update(status="complete", verdict="empty")
            return report
        lag = compile_action(**compile_limits)
        report["coverage"] = lag["coverage"]
        if lag["status"] != "complete":
            report["diagnostics"].append("Incomplete local action. No protection claim.")
            return report
        _test_family(report, basis, lag, bindings, ideal)
        report.update(relation_record=record, relations_id=record["relations_id"])
    except (ResourceLimit, NotImplementedError, ArithmeticError, sp.polys.polyerrors.BasePolynomialError) as exc:
        report["diagnostics"].append(str(exc) or "Exact certificate unavailable.")
    return report
