# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Generic dimensions of families of local actions modulo kinetic basis changes."""
from __future__ import annotations

from copy import deepcopy
from hashlib import sha256

import sympy as sp

from physics_core import Basis, ParameterPoint, ResourceLimit, source_digest
from physics_core.schema import check_keys
from . import __version__
from .flavour import _constraint_matrix, _linear_combination, _parameter_count, _variation_rows
from .flavour_input import complex_coordinates, kinetic_basis, real_coordinates
from .flavour_polynomial import PolynomialSpace
from .session import _resolve
from .strata import _exact_matrix, _field


_KINDS = {"scalar_potential", "yukawa", "fermion_mass"}


def _selection(config, key, allowed):
    if key not in config:
        return allowed
    values = config[key]
    if (not isinstance(values, list) or any(type(x) is not str or x not in allowed for x in values)
            or len(set(values)) != len(values)):
        raise ValueError(f"{key} must list distinct names from {sorted(allowed)}.")
    return set(values)


def _sector(config, lag, blocks):
    kinds = _selection(config, "kinds", _KINDS)
    fields = _selection(config, "fields", {f["id"] for f in lag["structured_input"]["fields"]})
    dimensions = config.get("operator_dimensions", [1, 2, 3, 4])
    if (not isinstance(dimensions, list)
            or any(type(x) is not int or not 1 <= x <= 4 for x in dimensions)
            or len(set(dimensions)) != len(dimensions)):
        raise ValueError("operator_dimensions must list distinct integers between 1 and 4.")
    chosen = _selection(config, "basis_blocks", {b["id"] for b in blocks})
    selected = [b for b in blocks if b["id"] in chosen]
    terms = [t for t in lag["local_terms"] if t["kind"] in kinds
             and int(t["operator_dimension"]) in dimensions
             and all(x.removeprefix("~") in fields for x in t["factors"])]
    # Complete sectors are closed if no selected mixing block straddles the field cut.
    closed = all(len({name in fields for name, _ in b["members"]}) == 1 for b in selected)
    independent = (not config.get("parameters") and not config.get("matrices")
                   and config.get("unspecified", "independent") == "independent")
    return dict(lag, local_terms=terms), selected, closed and independent


def _dimension(report, width, real, orbit, saturation, proof):
    """dim(F/G) = dim(G.F) - dim(generic orbit); F need not be G-invariant."""
    low, high = orbit
    bottom, top = saturation
    bounds = [max(0, bottom-high), min(real, top-low)]
    if not (0 <= low <= high <= width and real <= bottom <= top and low <= bottom
            and high <= top and 0 <= bounds[0] <= bounds[1]):
        raise ArithmeticError("Inconsistent rank bounds for the selected family.")
    report.update(real_parameters=real, generic_stabilizer_dimension_bounds=[width-high, width-low],
                  orbit_dimension_bounds=orbit, saturation_dimension_bounds=saturation,
                  physical_parameters_bounds=bounds, proof=proof)
    if low == high:
        report.update(orbit_dimension=low, generic_stabilizer_dimension=width-low)
    if bounds[0] == bounds[1]:
        report["physical_parameters"] = bounds[0]
    if low == high and bottom == top:
        report["status"] = "complete"
    else:
        report["diagnostics"].append("Bounds did not meet. No generic dimension inferred from a sample alone.")


def _rank(matrix, domain):
    return len(_exact_matrix(matrix, domain).rref_den()[2])


def _single_mass_bound(lag, blocks, active=None):
    """A Hermitian mass matrix acted on by U(n) has at least n stabilizer phases."""
    terms = [t for t in lag["local_terms"] if active is None or t["coefficient"] in active]
    if not terms:
        return None
    name = terms[0]["factors"][0].removeprefix("~")
    if not all(t["kind"] == "scalar_potential" and sorted(t["factors"]) == sorted([name, "~"+name])
               for t in terms):
        return None
    block = next((b for b in blocks if all(f == name for f, _ in b["members"])), None)
    if block and block["reality"] != "real":
        n = block["size"]
        if sum(1 + int(t["add_hermitian_conjugate"]) for t in lag["local_terms"]
               if sorted(t["factors"]) == sorted([name, "~"+name])) == n*n:
            return n*n - n
    return None


def _independent(report, lag, all_blocks, change, generators, symbols, limit):
    # Reuse the exact full-action bounds from flavour also for invariant sectors.
    rows = _variation_rows(change, generators, limit)
    width, real = len(generators), len(symbols)
    stack = _constraint_matrix(rows, width, limit)
    field = _field(stack.todok().values(), 32)
    common = _rank(stack, field)
    # The singular-value bound uses sizes of all tensors, including factors
    # whose basis is fixed, while actual generator columns come only from X.
    proof = _parameter_count(lag, all_blocks, rows, symbols, width, real, common, limit)
    low, high = proof.pop("generic_orbit_dimension_bounds")
    if field != sp.QQ:
        probe = {s: proof["witness"][str(s)] for s in symbols}
        low = _rank(_constraint_matrix(rows, width, limit, probe), field)
    proof.pop("scope")
    proof.pop("local_real_parameters_after_basis_changes_bounds")
    proof.pop("certified_exact")
    proof.update(method="invariant_sector", common_stabilizer_dimension=width-common,
                 witness_orbit_dimension=low)
    bound = _single_mass_bound(lag, all_blocks)
    if bound is not None:
        proof["hermitian_mass_orbit_bound"] = bound
        high = min(high, bound)
    if low < high and 0 < real <= 6 and width <= 8:
        # E.g. two distinct equal-charge fields share one kinetic block.
        matrix = _constraint_matrix(rows, width, limit, point={s: s for s in symbols})
        if matrix.rows <= 32:
            rank = _rank(matrix, field.poly_ring(*symbols))
            if not low <= rank <= high:
                raise ArithmeticError("Symbolic rank conflicts with the orbit bounds.")
            proof["symbolic_orbit_rank"] = low = high = rank
    _dimension(report, width, real, [low, high], [real, real], proof)


def _affine(report, poly, change, generators, symbols, limit, mass_bound):
    # T spans parameter variations. Both T and the orbit pencil A must be
    # expressed in exactly the same component coordinates, including zero rows.
    width = len(generators)
    tangent = sp.symbols(f"t0:{len(symbols)}", cls=sp.Dummy, real=True)
    coordinates = dict(zip(symbols, tangent))
    origin = dict.fromkeys(symbols, sp.S.Zero)
    augmented = change.copy()
    for key, value in poly.items():
        direction = value.xreplace(coordinates) - value.xreplace(origin)
        if direction:
            augmented[key] = sp.expand(augmented.get(key, 0) + direction)
    variables = generators + tangent
    rows = _variation_rows(augmented, variables, limit)
    stack = _constraint_matrix(rows, len(variables), limit)
    field = _field(stack.todok().values(), 32)
    matrix = _constraint_matrix(rows, len(variables), limit, point={p: p for p in symbols})
    real = _rank(matrix[:, width:], field)
    probe = {s: int(sha256(str(s).encode()).hexdigest()[:6], 16) % 1999 - 999 for s in symbols}
    witness = matrix.xreplace(probe)
    common = _rank(stack[:, :width], field)
    low = _rank(witness[:, :width], field)
    # The span of all columns of [A(p), T] as p varies bounds its pointwise rank.
    # Flattening coefficients horizontally keeps together real/imaginary components.
    columns = {p: i+1 for i, p in enumerate(symbols)}
    span_width = len(variables) + width*len(symbols)
    span, height = {}, 0
    for row in rows:
        parts = {}
        for (part, param), entries in row.items():
            if part not in parts:
                parts[part] = height
                height += 1
            offset = 0 if param is None else len(tangent) + width*columns[param]
            for i, val in entries.items():
                span[parts[part], offset+i] = val
    if height * span_width > limit:
        raise ResourceLimit("The parameter-family span exceeds max_entries.")
    span_rank = _rank(sp.SparseMatrix(height, span_width, span), field)
    high = min(common, span_rank)
    if mass_bound is not None:
        high = min(high, mass_bound)
    bottom = _rank(witness, field)
    top = min(span_rank, high + real, _rank(stack, field))
    proof = {"method": "affine_family", "common_stabilizer_dimension": width-common,
             "witness": {str(k): v for k, v in probe.items()}, "witness_orbit_dimension": low,
             "witness_saturation_dimension": bottom, "linear_span_bound": span_rank,
             "symbolic_ranks": {}}
    if mass_bound is not None:
        proof["hermitian_mass_orbit_bound"] = mass_bound
    # Bound polynomial elimination to small pencils. Larger sets keep rigorous
    # intervals if the certified lower and upper ranks differ.
    if symbols and len(symbols) <= 6 and width <= 8 and matrix.rows <= 32:
        ring = field.poly_ring(*symbols)
        if low < high:
            rank = _rank(matrix[:, :width], ring)
            if not low <= rank <= high:
                raise ArithmeticError("Symbolic rank conflicts with the orbit bounds.")
            proof["symbolic_ranks"]["orbit"] = low = high = rank
            top = min(top, real + rank)
        if bottom < top:
            rank = _rank(matrix, ring)
            if not bottom <= rank <= top:
                raise ArithmeticError("Symbolic rank conflicts with the augmented bounds.")
            proof["symbolic_ranks"]["saturation"] = bottom = top = rank
    _dimension(report, width, real, [low, high], [bottom, top], proof)


def _solve(report, lag, basis):
    config = report["configuration"]
    limits = report["limits"]
    lag, blocks, invariant = _sector(config, lag, basis.blocks)
    values, matrices = real_coordinates(lag, config, limits["max_entries"])
    symbols = sorted(set().union(*(v.free_symbols for v in values.values())), key=str)
    n = len(basis.order)
    kinetic = list(kinetic_basis(blocks, n))
    width = len(kinetic)
    if (width+len(symbols))**2 > limits["max_entries"]:
        raise ResourceLimit("Parameter-count workspace exceeds max_entries.")
    generators = sp.symbols(f"x0:{width}", cls=sp.Dummy, real=True)
    space = PolynomialSpace(lag, basis.order, max_operations=limits["max_operations"])
    poly = space.combine(values)
    change = space.variation(poly, _linear_combination(kinetic, generators, n))
    by_kind = {}
    for term in lag["local_terms"]:
        counts = by_kind.setdefault(term["kind"], {"real": 0, "complex": 0})
        counts["complex" if term["add_hermitian_conjugate"] else "real"] += 1
    report.update(basis_dimension=width, basis_blocks=blocks, parameters=complex_coordinates(values),
                  matrices=matrices, real_symbols=list(map(str, symbols)),
                  available_real_parameters=len(values), coefficient_inventory=by_kind,
                  polynomial_operations=space.operations)
    if not lag["local_terms"]:
        report["diagnostics"].append("No local terms selected. Field filters must include every factor, including scalars.")
    if invariant:
        _independent(report, lag, basis.blocks, change, generators, symbols, limits["max_entries"])
    else:
        active = {label.split(".")[0] for label, value in values.items() if value != 0}
        bound = _single_mass_bound(lag, basis.blocks, active)
        _affine(report, poly, change, generators, symbols, limits["max_entries"], bound)


def analyze_parameter_count(model, config=None, *, max_weights=20000, max_monomials=20000,
                            max_components=4096, max_entries=2_000_000, max_rep_dimension=128,
                            max_gauge_generators=128, max_flavour_generators=64, max_operations=2_000_000):
    """Count generic real parameters of a local action family modulo chosen kinetic rotations."""
    compile_limits = dict(max_weights=max_weights, max_monomials=max_monomials,
                          max_components=max_components, max_entries=max_entries,
                          max_rep_dimension=max_rep_dimension, max_gauge_generators=max_gauge_generators)
    limits = dict(compile_limits, max_flavour_generators=max_flavour_generators, max_operations=max_operations)
    if any(type(v) is not int or v < 1 for v in limits.values()):
        raise ValueError("Parameter-count limits must be positive integers.")
    source, compile_action = _resolve(model.model if isinstance(model, Basis) else model)
    if isinstance(config, ParameterPoint):
        if config.model_id != source.model_id:
            raise ValueError("ParameterPoint belongs to a different model.")
        config = config.to_document()
    config = {} if config is None else deepcopy(config)
    check_keys(config, {"kinds", "fields", "basis_blocks", "operator_dimensions",
                        "real_symbols", "matrices", "parameters",
                        "unspecified"}, "Parameter-count configuration")
    report = {"task": "parameter_count", "version": __version__, "status": "partial",
              "model_id": source.model_id, "source_model_sha256": source.source_model_sha256,
              "structured_input": source.to_document(), "configuration": config,
              "configuration_sha256": source_digest(config), "limits": limits, "diagnostics": [],
              "basis_dimension": None, "real_parameters": None, "generic_stabilizer_dimension": None,
              "orbit_dimension": None, "physical_parameters": None, "proof": None,
              "scope": "Generic real dimension of the selected pre-VEV local action family modulo "
                       "the listed kinetic basis blocks. Excludes kinetic and gauge couplings, theta "
                       "terms and vacuum energy. No identification of individual angles or CP phases. "
                       "No realification of complex scalar multiplets, particle-conjugate mixing or "
                       "reassembly of fermion chiralities. Counts refer to the listed basis blocks only."}
    try:
        basis = Basis(source, max_generators=max_flavour_generators)
        report["basis_id"] = basis.basis_id
        lag = compile_action(**compile_limits)
        report["coverage"] = lag["coverage"]
        if lag["status"] != "complete":
            report["diagnostics"].append("Incomplete classical action. No parameter count certified.")
            return report
        _solve(report, lag, basis)
    except ResourceLimit as exc:
        report["diagnostics"].append(str(exc))
    return report
