# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact connected-symmetry dimensions over several real affine couplings."""
from __future__ import annotations

from copy import deepcopy

try:
    import sympy as sp
except ImportError as exc:
    raise ImportError("The multistrata command needs SymPy. Install model-analysis[flavour].") from exc

from physics_core import Basis, ParameterPoint, ResourceLimit, source_digest
from physics_core.algebra import polynomial_expression, rank_strata
from physics_core.schema import check_keys
from . import __version__
from .flavour_input import (complex_coordinates, exact_scalar, flavour_symbols,
                            gauge_basis, real_coordinates)
from .session import _resolve
from .strata import _action, _constraints, _exact_matrix, _field, _point_config


def _substitution(point, symbols):
    check_keys(point, set(symbols), "Real parameter point")
    if set(point) != set(symbols):
        raise ValueError("Each point must supply all real_symbols.")
    sub = {symbol: exact_scalar(point[name]) for name, symbol in symbols.items()}
    if any(v.is_real is not True or v.is_algebraic is not True for v in sub.values()):
        raise ValueError("Only exact real algebraic point coordinates are supported.")
    return sub


def _point(basis, bindings, sub, pencil, algebra, relations, max_degree):
    """Solve the full physical equations at a requested point, independently of the minor ideals."""
    residuals = [expr.xreplace(sub) for expr in relations]
    residual_field = _field(residuals, max_degree)
    if any(residual_field.from_sympy(r) for r in residuals):
        raise ValueError("A requested parameter point violates the polynomial relations.")
    specialized = pencil.xreplace(sub)
    domain = _field(specialized.todok().values(), max_degree)
    solved = _action(_exact_matrix(specialized, domain), *algebra)
    config = _point_config(bindings, sub)
    point = ParameterPoint.from_document(basis, config)
    return dict(solved, values={str(s): str(v) for s, v in sub.items()},
                configuration=config, point_id=point.point_id)


def _layers(report, proof, dimensions, points):
    """Assign physics dimensions to the exact rank loci certified by Physics Core."""
    rows = proof["rank_at_most"]
    lookup = {row["rank"]: row for row in rows}
    layers = {}
    for row in rows:
        rank = row["rank"]
        if row["rank_status"] == "empty":
            continue
        if rank > dimensions:
            raise ArithmeticError("The rank bound conflicts with the represented gauge directions.")
        previous = lookup.get(rank - 1)
        layers[rank] = {
            "rank": rank, "dimension": dimensions - rank,
            "equations": list(row["groebner_basis"]),
            "nonzero_any": list(previous["groebner_basis"]) if previous else ["1"],
            "real_status": row["rank_status"], "witness": row.get("rank_witness"),
            "point_indices": [],
        }
    for i, point in enumerate(points):
        layer = layers.get(point["rank"])
        if layer is None or layer["dimension"] != point["dimension"]:
            raise ArithmeticError("A specialized flavour system disagrees with the rank locus.")
        layer["point_indices"].append(i)
        layer["real_status"] = "witnessed"
        layer["witness"] = layer["witness"] or point["values"]
    upper = max(layers, default=None)
    realized = [r for r, item in layers.items() if item["real_status"] == "witnessed"]
    report.update(strata=[layers[r] for r in sorted(layers)], points=points,
                  rank_upper_bound=upper, max_witnessed_rank=max(realized, default=None),
                  domain_status="empty" if not layers else ("witnessed" if realized else "unknown"),
                  all_nonempty_certified=bool(layers) and len(realized) == len(layers))
    if not report["relations"] and upper is not None and upper in realized:
        # Over unrestricted R^d a nonvanishing maximal minor is nonzero on
        # a dense open set. Constrained domains can instead be reducible.
        report["generic"] = {"rank": upper, "dimension": dimensions - upper}
    if not layers:
        report["diagnostics"].append("The polynomial constraints have no real parameter points.")
    elif len(realized) != len(layers):
        report["diagnostics"].append(
            "Rank conditions are exact. Some loci have no certified real witness and may be empty.")


def _stratify(report, basis, lag, bindings, symbols, relations, points):
    limits = report["limits"]
    values, matrices = real_coordinates(lag, bindings, limits["max_entries"])
    independent = set().union(*(v.free_symbols for v in values.values())) - set(symbols.values())
    report["independent_symbols"] = sorted(map(str, independent))
    if independent and report["independent_mode"] != "common":
        raise ResourceLimit("Additional independent coefficients remain. Bind them or opt into independent_mode=common.")
    report.update(parameters=complex_coordinates(values), matrices=matrices)
    order = basis.order
    kinetic, stack, pencil, operations = _constraints(
        lag, values, basis.blocks, order, tuple(symbols.values()), limits)
    gauge = gauge_basis(lag["structured_input"], order)
    algebra = (kinetic, gauge, len(order))
    field = _field(stack.todok().values(), limits["max_degree"])
    common = _action(_exact_matrix(stack, field), *algebra)
    gauge_dim = common["action"]["gauge_dimension"]
    report.update(ambient_common=common, kinetic_dimension=len(kinetic),
                  gauge_dimension=gauge_dim, polynomial_operations=operations)
    selected = [_point(basis, bindings, sub, pencil, algebra, relations, limits["max_degree"])
                for sub in points]
    proof = rank_strata(pencil, list(symbols.values()), relations=relations,
                        **{key: limits[key] for key in ("max_minors", "max_degree", "max_terms", "max_operations")})
    report["certificate"] = {
        "rows": pencil.rows, "columns": pencil.cols,
        "entries": [[i, j, str(v)] for (i, j), v in sorted(pencil.todok().items())],
        "rank_loci": proof,
    }
    _layers(report, proof, len(kinetic) - gauge_dim, selected)
    report["status"] = "complete"


def analyze_multistrata(document, configuration=None, *, max_weights=20000, max_monomials=20000,
                        max_components=4096, max_entries=2_000_000, max_rep_dimension=128,
                        max_gauge_generators=128, max_flavour_generators=64, max_operations=2_000_000,
                        max_degree=32, max_minors=4096, max_terms=5000, max_points=32):
    """Give exact conditions for rank and flavour dimension on a constrained real parameter family.

    The complete status certifies the symbolic conditions. Always check real_status
    for existence of a real point. Optional points are solved and checked separately.
    """
    compile_limits = dict(max_weights=max_weights, max_monomials=max_monomials,
                          max_components=max_components, max_entries=max_entries,
                          max_rep_dimension=max_rep_dimension, max_gauge_generators=max_gauge_generators)
    limits = dict(compile_limits, max_flavour_generators=max_flavour_generators, max_operations=max_operations,
                  max_degree=max_degree, max_minors=max_minors, max_terms=max_terms, max_points=max_points)
    if any(type(x) is not int or x < 1 for x in limits.values()):
        raise ValueError("Multistrata resource limits must be positive integers.")
    model, compile_action = _resolve(document.model if isinstance(document, Basis) else document)
    if isinstance(configuration, ParameterPoint):
        if configuration.model_id != model.model_id:
            raise ValueError("The parameter family belongs to a different model.")
        configuration = configuration.to_document()
    config = {} if configuration is None else deepcopy(configuration)
    extra = {"independent_mode", "relations", "points"}
    check_keys(config, {"real_symbols", "parameters", "unspecified", "matrices"} | extra, "Multistrata configuration")
    mode = config.get("independent_mode", "reject")
    if mode not in ("reject", "common"):
        raise ValueError("independent_mode must be common or reject.")
    bindings = {k: v for k, v in config.items() if k not in extra}
    symbols = flavour_symbols(config.get("real_symbols", []))
    if len(symbols) < 2:
        raise ValueError("Specify at least two real_symbols. Use strata for an affine line.")
    relations, points = config.get("relations", []), config.get("points", [])
    if not isinstance(relations, list) or any(type(x) not in (str, int) for x in relations):
        raise ValueError("Provide polynomial zero relations as a list of expressions.")
    if not isinstance(points, list):
        raise ValueError("points must be a list of assignments.")
    report = {
        "task": "multistrata", "version": __version__, "status": "partial",
        "model_id": model.model_id, "source_model_sha256": model.source_model_sha256,
        "structured_input": model.to_document(), "configuration": config,
        "configuration_sha256": source_digest(config), "limits": limits, "diagnostics": [],
        "independent_mode": mode, "independent_symbols": [], "real_symbols": list(symbols),
        "relations": relations, "domain_status": "unknown", "ambient_common": None,
        "rank_upper_bound": None, "max_witnessed_rank": None, "generic": None, "strata": [],
        "points": [], "certificate": None,
        "scope": {
            "action": "Connected classical flavour dimension after removing represented gauge U(1) generators.",
            "ambient_common": "Generators for the whole unrestricted affine family before imposing relations.",
            "locus": "Every equation vanishes and at least one nonzero_any entry is nonzero. Real points only.",
            "independent": "In common mode, every remaining independent coefficient is arbitrary at each fixed point.",
            "existence": "Unknown real_status does not establish existence. No generic dimension on constrained domains.",
            "points": "Exact specialized Lie algebra for supplied points. No claim of a fixed algebra type on a locus.",
        },
    }
    try:
        if len(points) > max_points:
            raise ResourceLimit("Requested point count exceeds max_points.")
        if len(relations) > max_terms or len(symbols) > max_terms:
            raise ResourceLimit("Number of relations or parameters exceeds max_terms.")
        equations = [polynomial_expression(x, list(symbols.values()), max_degree=max_degree,
                                           max_terms=max_terms, max_operations=max_operations)
                     for x in relations]
        substitutions = [_substitution(point, symbols) for point in points]
        basis = Basis.from_document(model, max_generators=max_flavour_generators)
        family = ParameterPoint.from_document(basis, bindings)
        domain_id = source_digest(dict(family_id=family.point_id, relations=relations, independent_mode=mode))
        report.update(family_id=family.point_id, domain_id=domain_id, basis_id=basis.basis_id,
                      blocks=basis.blocks, order=[list(slot) for slot in basis.order])
        lag = compile_action(**compile_limits)
        report["coverage"] = lag["coverage"]
        if lag["status"] != "complete":
            report["diagnostics"].append("Incomplete classical action. No stratification certified.")
            return report
        _stratify(report, basis, lag, bindings, symbols, equations, substitutions)
    except (ResourceLimit, NotImplementedError, ArithmeticError, sp.polys.polyerrors.BasePolynomialError) as exc:
        report["diagnostics"].append(str(exc) or "Exact rank stratification unavailable.")
    return report
