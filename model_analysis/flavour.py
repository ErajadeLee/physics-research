# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact classical flavour rotations and connected stabilizers."""
from collections import defaultdict
from hashlib import sha256

try:
    import sympy as sp
except ImportError as exc:
    raise ImportError("The flavour command needs SymPy. Install model-analysis[flavour].") from exc

from . import __version__
from .analysis import source_digest
from .flavour_algebra import describe_algebra
from .flavour_input import (complex_coordinates, exact_scalar, gauge_basis, kinetic_basis,
                            real_coordinates, rotation_matrix)
from .flavour_polynomial import PolynomialSpace
from .flavour_vacuum import vacuum_generators
from .session import _resolve
from physics_core import Basis, ParameterPoint, ResourceLimit
from .mass_common import matrix_strings, zero
from physics_core.schema import check_keys


def _linear_combination(matrices, coordinates, n):
    return sum((v*m for m, v in zip(matrices, coordinates) if v), sp.SparseMatrix.zeros(n, n))


def _variation_rows(change, unknowns, max_entries):
    """Split by component, free real parameter and Re/Im, never by flavour slot."""
    index = {u: j for j, u in enumerate(unknowns)}
    rows, work = [], 0
    for expr in change.values():
        coefficients = defaultdict(lambda: defaultdict(lambda: sp.S.Zero))
        for term in sp.Add.make_args(expr):
            free = term.free_symbols
            variables = free & index.keys()
            if len(variables) != 1 or len(free) > 2:
                raise ArithmeticError("Expected a linear variation with affine coupling coefficients.")
            variable, = variables
            parameter = next(iter(free - variables), None)
            weight = term.xreplace({key: sp.S.One for key in free})
            for part, value in enumerate(weight.as_real_imag()):
                if value:
                    coefficients[part, parameter][index[variable]] += value
                    work += 1
                    if work > max_entries:
                        raise ResourceLimit("Flavour variation exceeds max_entries.")
        rows.append(coefficients)
    return rows


def _constraint_matrix(rows, width, max_entries, point=None):
    unique = {}
    for expressions in rows:
        if point is None:
            directions = expressions.values()
        else:
            contracted = defaultdict(lambda: defaultdict(lambda: sp.S.Zero))
            for (part, param), terms in expressions.items():
                for i, value in terms.items():
                    contracted[part][i] += value * (point[param] if param is not None else 1)
            directions = contracted.values()
        for terms in directions:
            row = tuple(sorted((i, value) for i, x in terms.items()
                               if (value := x if x.is_Rational else sp.simplify(x)) != 0))
            if row:
                unique[row] = None
                if len(unique)*width > max_entries:
                    raise ResourceLimit("Flavour constraint matrix exceeds max_entries.")
    return sp.SparseMatrix(len(unique), width,
                           {(i, j): v for i, row in enumerate(unique) for j, v in row})


def _singular_value_bounds(lag, blocks, rows, width, max_entries):
    """Upper bounds from independent singular values of a bifundamental.

    The orbit projected onto a unique complex n*m Yukawa tensor has dimension
    <= 2*n*m-min(n,m). Bound the complementary projection separately using
    its own common stabilizer. The same generator acts on both projections.
    """
    individual = {b["id"]: b["size"] for b in blocks if all(m[0] == b["id"] for m in b["members"])}
    fields = {f["id"]: f for f in lag["structured_input"]["fields"]}
    sectors = defaultdict(list)
    for term in lag["local_terms"]:
        if term["kind"] in ("yukawa", "fermion_mass") and term["add_hermitian_conjugate"]:
            sectors[tuple(term["factors"])].append(term["coefficient"])
    for factors, names in sectors.items():
        ids = [x.removeprefix("~") for x in factors]
        if len(set(ids)) != len(ids) or not all(x in individual for x in ids):
            continue
        fermions = [x for x in ids if fields[x]["statistics"] == "fermion"]
        if len(fermions) != 2 or any(individual[x] != 1 for x in ids if x not in fermions):
            continue
        n, m = (individual[x] for x in fermions)
        if len(names) != n*m:
            continue
        exclude = {sp.Symbol(a+suffix, real=True) for a in names for suffix in ("_re", "_im")}
        other = [{key: v for key, v in row.items() if key[1] not in exclude} for row in rows]
        rest = len(_constraint_matrix(other, width, max_entries).rref(iszerofunc=zero)[1])
        yield {"factors": list(factors), "singular_values": min(n, m),
               "complement_rank_bound": rest, "total_orbit_bound": rest+2*n*m-min(n, m)}


def _parameter_count(lag, blocks, rows, symbols, width, columns, rank, max_entries):
    """Bound the generic orbit dimension using exact specialization, never a floating rank."""
    # The common stabilizer is a lower bound on every point's stabilizer.
    # A nonzero minor at one witness is a lower bound on generic orbit rank.
    probe = {s: int(sha256(str(s).encode()).hexdigest()[:6], 16) % 1999 - 999 for s in symbols}
    witness = _constraint_matrix(rows, width, max_entries, probe)
    low = len(witness.rref(iszerofunc=zero)[1])
    high = min(rank, columns)
    bounds = []
    if high > low:
        for b in _singular_value_bounds(lag, blocks, rows, width, max_entries):
            bounds.append(b)
            high = min(high, b["total_orbit_bound"])
            if high == low:
                break
    if not 0 <= low <= high:
        raise ArithmeticError("Invalid bounds on generic flavour orbit.")
    return {"generic_orbit_dimension_bounds": [low, high], "singular_value_bounds": bounds,
            "local_real_parameters_after_basis_changes_bounds": [columns-high, columns-low],
            "certified_exact": low == high, "witness": {str(k): v for k, v in probe.items()},
            "scope": "Unrestricted real local coefficients, before VEVs. Excludes kinetic, gauge and vacuum "
                     "energy terms. A gap is a bound, never a generic stabilizer classification."}


def _rotation_vevs(records, U, order):
    positions = {key: i for i, key in enumerate(order)}
    transformed = defaultdict(lambda: sp.S.Zero)
    for item in records:
        i = positions[item["field"], item["flavour"]]
        value = exact_scalar(item["value"])
        for j, (field, copy) in enumerate(order):
            if U[i, j]:
                transformed[field, copy, tuple(item["indices"])] += U[i, j].conjugate()*value
    return [{"field": field, "flavour": copy, "indices": list(indices), "value": str(sp.simplify(v))}
            for (field, copy, indices), v in sorted(transformed.items()) if not zero(v)]


def _rotate(space, polynomial, U, action, vevs):
    rotated = space.rotate(polynomial, U)
    coordinates = space.project(rotated)
    original = space.rotate(rotated, U.H)
    if any(not zero(original.get(k, 0)-polynomial.get(k, 0)) for k in polynomial.keys() | original.keys()):
        raise ArithmeticError("Inverse flavour transformation failed.")
    conjugates = [(U.H*g*U).applyfunc(sp.expand) for g in action]
    # The transported stabilizer must actually annihilate the re-expanded action.
    if conjugates:
        coords = sp.symbols(f"r0:{len(conjugates)}", real=True)
        transported = _linear_combination(conjugates, coords, len(space.order))
        if any(not zero(x) for x in space.variation(rotated, transported).values()):
            raise ArithmeticError("Transported generators do not preserve the rotated action.")
    # Independent compiler symbols contain reserved coefficient names. Give
    # them disjoint external names for replaying the transformed coordinates.
    symbols = sorted(set().union(*(x.free_symbols for x in coordinates.values())), key=str)
    aliases = {x: sp.Symbol(f"p{i}", real=True) for i, x in enumerate(symbols)}
    replay = {"unspecified": "error", "real_symbols": [str(p) for p in aliases.values()],
              "parameters": complex_coordinates({k: x.xreplace(aliases) for k, x in coordinates.items()})}
    if vevs is not None:
        replay["vevs"] = _rotation_vevs(vevs, U, space.order)
    return {"convention": "old = U new, v_new = U.H v_old, X_new = U.H X_old U",
            "configuration": replay, "symbol_map": {str(x): str(y) for x, y in aliases.items()},
            "matrix": matrix_strings(U), "parameters": complex_coordinates(coordinates),
            "preserves_action": all(zero(rotated.get(k, 0)-polynomial.get(k, 0))
                                    for k in polynomial.keys() | rotated.keys()),
            "generators": [matrix_strings(x) for x in conjugates],
            "vevs": replay.get("vevs"),
            "projection_verified": True, "round_trip_verified": True,
            "transported_generators_verified": True}


def _solve(lag, config, blocks, order, max_entries, max_operations):
    n = len(order)
    kinetic = list(kinetic_basis(blocks, n))
    generators = sp.symbols(f"x0:{len(kinetic)}", cls=sp.Dummy, real=True)
    X = _linear_combination(kinetic, generators, n)
    space = PolynomialSpace(lag, order, max_operations=max_operations)
    values, matrix_summary = real_coordinates(lag, config, max_entries)
    symbols = sorted(set().union(*(v.free_symbols for v in values.values())), key=str)
    poly = space.combine(values)
    rows = _variation_rows(space.variation(poly, X), generators, max_entries)
    matrix = _constraint_matrix(rows, len(kinetic), max_entries)
    kernel = matrix.nullspace(iszerofunc=zero, simplify=sp.simplify)
    if any(not zero(v) for c in kernel for v in (matrix*c).todok().values()):
        raise ArithmeticError("Could not certify an invariant direction.")
    invariant = [_linear_combination(kinetic, column, n) for column in kernel]
    gauge = gauge_basis(lag["structured_input"], order)
    action, reps = describe_algebra(invariant, gauge)
    action["generators"] = [matrix_strings(g) for g in reps]
    rank = len(kinetic)-len(kernel)
    system = {"rows": matrix.rows, "columns": matrix.cols, "rank": rank,
              "real_local_coefficients": len(space.basis), "component_monomials": len(poly),
              "real_symbols": [str(s) for s in symbols],
              "interpretation": "common_stabilizer" if symbols else "fixed_coefficients",
              "kernel_verified": True}
    if not config.get("parameters") and not config.get("matrices") and config.get("unspecified", "independent") == "independent":
        system["parameter_count"] = _parameter_count(lag, blocks, rows, symbols, len(kinetic), len(space.basis), rank, max_entries)
    vacuum, records = None, None
    if "vevs" in config:
        surviving, evidence = vacuum_generators(lag, order, reps, config["vevs"], max_entries=max_entries)
        vacuum, surviving = describe_algebra(surviving)
        vacuum["generators"] = [matrix_strings(g) for g in surviving]
        vacuum["background"] = evidence
        records = [dict(row, value=original["value"]) for row, original
                   in zip(evidence["vevs"], config["vevs"])]
    rotation = None
    if "rotations" in config:
        U = rotation_matrix(blocks, config["rotations"])
        rotation = _rotate(space, poly, U, reps, records)
    system["polynomial_operations"] = space.operations
    return {"action": action, "vacuum": vacuum, "rotation": rotation, "constraints": system,
            "parameters": complex_coordinates(values), "matrices": matrix_summary}


def analyze_flavour(document, configuration=None, *, max_weights=20000, max_monomials=20000,
                    max_components=4096, max_entries=2_000_000, max_rep_dimension=128,
                    max_gauge_generators=128, max_flavour_generators=64, max_operations=2_000_000):
    """Analyze a normalized field table using exact local operator polynomials.

    By default solve for constant generators preserving every independent
    coupling simultaneously. An exact parameter point gives its own stabilizer.
    """
    config = {} if configuration is None else configuration
    if isinstance(config, ParameterPoint):
        snapshot, _ = _resolve(document)
        if config.model_id != snapshot.model_id:
            raise ValueError("ParameterPoint belongs to a different model.")
        config = config.to_document()
    check_keys(config, {"parameters", "real_symbols", "unspecified", "matrices", "rotations", "vevs"},
               "Flavour configuration")
    limits = dict(max_weights=max_weights, max_monomials=max_monomials, max_components=max_components,
                  max_entries=max_entries, max_rep_dimension=max_rep_dimension,
                  max_gauge_generators=max_gauge_generators)
    budgets = dict(limits, max_flavour_generators=max_flavour_generators, max_operations=max_operations)
    if any(type(value) is not int or value < 1 for value in budgets.values()):
        raise ValueError("Flavour resource limits must be positive integers.")
    source, compile_action = _resolve(document)
    model = source.to_document()
    report = {"task": "flavour", "version": __version__, "status": "partial",
              "model_id": source.model_id,
              "source_model_sha256": source.source_model_sha256, "configuration_sha256": source_digest(config),
              "structured_input": model, "configuration": config, "limits": budgets, "diagnostics": [],
              "scope": {"kinetic": "Canonical flavour spaces commuting with ALL declared groups. Identical "
                                   "complex fields mix unitarily, real scalars orthogonally. No field-conjugate "
                                   "mixing, generalized CP or noncanonical flavour metrics.",
                        "action": "Connected classical internal Lie algebra of all compiled local terms. Unknown "
                                  "real parameters are independent indeterminates. No discrete or quantum conclusion.",
                        "quotient": "Only continuous represented gauge U(1) directions removed. Declared continuous "
                                    "global phases are included. No choice of global form is inferred.",
                        "background": "Supplied VEVs modulo common infinitesimal gauge compensation, not minimized."},
              "action": None, "vacuum": None, "rotation": None}
    try:
        basis = Basis(source, max_generators=max_flavour_generators)
        blocks, order = basis.blocks, list(basis.order)
        report.update(blocks=blocks, order=[list(pair) for pair in order])
        lag = compile_action(**limits)
        report["coverage"] = lag["coverage"]
        if lag["status"] != "complete":
            report["diagnostics"].append("Incomplete classical action. No flavour symmetry claim made.")
            coverage = lag["coverage"]
            for message in coverage["interaction_count"].get("diagnostics", []):
                report["diagnostics"].append(str(message))
            if not coverage["interaction_count"]["complete"]:
                report["diagnostics"].append("Check coverage.interaction_count and max_monomials / max_weights.")
            for key in ("unresolved_tensors", "unresolved_matter_kinetic", "unresolved_gauge"):
                for item in coverage[key][:3]:
                    message = item.get("reason", str(item)) if isinstance(item, dict) else str(item)
                    if message not in report["diagnostics"]:
                        report["diagnostics"].append(message)
            return report
        report["operator_basis"] = lag["local_terms"]
        solved = _solve(lag, config, blocks, order, max_entries, max_operations)
        point = ParameterPoint(basis, config)
        report.update(solved, status="complete", basis_id=basis.basis_id,
                      point_id=point.point_id, background_id=point.background_id)
    except ResourceLimit as exc:
        report["diagnostics"].append(str(exc))
    return report
