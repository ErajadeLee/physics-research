# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact tree-level scalar potential and vacuum certificates in a fixed model."""
from __future__ import annotations

from copy import deepcopy
from math import prod

import sympy as sp

from physics_core import ResourceLimit, source_digest
from physics_core.algebra import real_coefficient_field
from physics_core.real_algebra import exact_sign, orthant_quadratic, real_points
from physics_core.schema import check_keys
from physics_core.symbolic import exact, exact_scalar, flavour_symbols
from . import __version__
from .flavour_input import real_coordinates, complex_coordinates
from .mass_scalar import build_scalar_sector
from .session import _resolve


def scalar_potential(lag, config=None, *, max_coordinates=128, max_entries=2_000_000):
    """Return the exact tree potential in the existing independent real coordinates.

    The arbitrary vacuum-energy constant is set to zero. This Python interface
    accepts symbolic coefficients. Only scalar-potential terms are configurable.
    """
    if lag.get("status") != "complete":
        raise ValueError("The full local action must be available.")
    config = {} if config is None else config
    check_keys(config, {"parameters", "matrices", "unspecified", "real_symbols"}, "Scalar coefficients")
    scalar = [t for t in lag["local_terms"] if t["kind"] == "scalar_potential"]
    values, matrices = real_coordinates(dict(lag, local_terms=scalar), config, max_entries)
    scaffold = {"structured_input": lag["structured_input"],
                "broken_lagrangian": {"field_basis": lag["field_basis"], "local_terms": []}}
    # Build only the exact reality map and kinetic metric. The spectrum routine
    # normally keeps degree <= 2 after a shift, so contract the full terms below.
    basis = build_scalar_sector(scaffold, symbols=flavour_symbols(config.get("real_symbols", [])),
                                max_coordinates=max_coordinates, max_entries=max_entries)
    if basis["diagnostics"]:
        raise ResourceLimit(" ".join(basis["diagnostics"]))
    mapping = basis["component_map"]
    terms, work = [], 0
    for entry in scalar:
        name = entry["coefficient"]
        if entry["add_hermitian_conjugate"]:
            c = values[name + ".re"] + sp.I*values[name + ".im"]
        else:
            c = values[name]
        if not c:
            continue
        for key, coefficient in (("polynomial", c), ("conjugate_polynomial", sp.conjugate(c))):
            for monomial in entry.get(key, []):
                fields = [mapping[tuple(slot)] for slot in monomial["components"]]
                work += prod(len(sp.Add.make_args(q)) for q in fields) * len(sp.Add.make_args(coefficient))
                if work > max_entries:
                    raise ResourceLimit("Expanding the real scalar potential exceeds max_entries.")
                terms.append(-entry["lagrangian_sign"] * coefficient * exact(monomial["coefficient"]) * prod(fields))
    potential = sp.expand(sp.Add(*terms))
    if sp.simplify(sp.im(potential)) != 0:
        raise ArithmeticError("The real scalar potential has a residual imaginary part.")
    result = {k: basis[k] for k in ("coordinate_symbols", "coordinates", "kinetic_matrix", "component_map")}
    return dict(result, potential=potential, parameter_values=values, matrices=matrices)




def _inertia(matrix):
    # A real symmetric matrix has only real roots. Descartes' rule of signs
    # then gives the exact positive/negative counts, stripping zero roots.
    coeffs = matrix.charpoly().all_coeffs()
    signs = [(i, s) for i, v in enumerate(coeffs) if (s := exact_sign(v))]
    plus = sum(a[1] != b[1] for a, b in zip(signs, signs[1:]))
    nz = signs[-1][0]
    return {"positive": plus, "negative": nz-plus, "zero": matrix.rows-nz}


def _point_data(potential, variables, point, minimum, bounded):
    value = sp.expand(potential.xreplace(point))
    grad = [sp.expand(potential.diff(q).xreplace(point)) for q in variables]
    critical = not any(exact_sign(g) for g in grad)
    curvature = _inertia(sp.hessian(potential, variables).xreplace(point))
    is_global = (exact_sign(value - minimum) == 0 if minimum is not None else
                 False if not critical or bounded is False or curvature["negative"] else None)
    if not critical:
        label = "not_stationary"
    elif is_global:
        label = "global_minimum"
    elif curvature["positive"] and curvature["negative"]:
        label = "saddle"
    elif curvature["positive"] == len(variables):
        label = "strict_local_minimum"
    elif curvature["negative"] == len(variables):
        label = "strict_local_maximum"
    elif len(variables) == 1:
        label = "flat"  # exact scalar Taylor expansion at a degenerate point
        for order in range(3,5):
            s = exact_sign(potential.diff(variables[0], order).xreplace(point))
            if s:
                label = "saddle" if order % 2 else ("strict_local_minimum" if s > 0 else "strict_local_maximum")
                break
    else:
        label = "degenerate_undetermined"
    return {"values": {str(x): str(point[x]) for x in variables}, "value": str(value),
            "gradient": list(map(str, grad)), "stationary": critical,
            "inertia": curvature, "classification": label, "global": is_global}


def _squared_form(poly):
    n = len(poly.gens)
    h, b = sp.zeros(n), sp.zeros(n,1)
    for monomial, c in poly.terms():
        if any(p % 2 for p in monomial):
            return None
        indices = [i for i, p in enumerate(monomial) for _ in range(p//2)]
        if len(indices) == 1:
            b[indices[0]] += c
        elif len(indices) == 2:
            i, j = indices
            h[i,j] += c
            h[j,i] += c
        elif c:
            raise ArithmeticError("Expected a renormalizable potential without its arbitrary constant.")
    # Identical derivatives in the squared coordinates mean that the
    # potential depends only on their sum. No field direction is dropped.
    groups = {}
    for i in range(n):
        groups.setdefault((b[i],*h.row(i)), []).append(i)
    groups = list(groups.values())
    reps = [group[0] for group in groups]
    return groups, h.extract(reps,reps), b.extract(reps,[0])


def _radial(report, variables, form, limits):
    groups, h, b = form
    data = orthant_quadratic(h, b, max_operations=limits["max_operations"],
                             max_variables=limits["max_variables"])

    def lift(t):
        point = dict.fromkeys(variables, sp.S.Zero)
        for group, value in zip(groups,t):
            point[variables[group[0]]] = sp.sqrt(value)
        return point

    def describe(t):
        return {str(q):str(v) for q,v in lift(t).items()}

    least = data["quadratic_minimum"]
    slope = data["linear_on_minimizers"]
    label = {-1: "negative_direction", 0: "semidefinite", 1: "positive"}[exact_sign(least)]
    report.update(method="squared_coordinates", quartic_status=label,
                  bounded_from_below=data["bounded"], stationary_enumeration_complete=True,
                  radial_groups=[[str(variables[i]) for i in group] for group in groups],
                  certificate={"hessian_in_squares": [list(map(str,row)) for row in h.tolist()],
                               "linear_in_squares":list(map(str,b)), "operations":data["operations"],
                               "quartic_simplex_minimum":str(least),
                               "linear_on_minimizers":str(slope),
                               "direction":describe(data["direction"])})
    if not data["bounded"]:
        report["runaway"] = {"direction":describe(data["direction"]),
                             "quartic":str(least), "quadratic":str(slope)}
    if len(data["stationary"]) > limits["max_points"]:
        report["stationary_enumeration_complete"] = False
        raise ResourceLimit("Stationary representatives exceed max_points.")
    rows = []
    for branch in data["stationary"]:
        support = branch["support"]
        point = lift(branch["point"])
        rows.append((point, {"radial_support": support,
                             "radial_dimension": branch["dimension"],
                             "angular_dimension": sum(len(groups[i])-1 for i in support),
                             "squared_radii":list(map(str,branch["point"]))}))
    return rows, data["minimum"]


def _ray_test(poly, direction):
    powers = [sp.S.Zero]*5
    for mon, c in poly.terms():
        powers[sum(mon)] += c*prod(direction[x]**e for x,e in zip(poly.gens,mon))
    for degree in range(4,0,-1):
        sign = exact_sign(powers[degree])
        if sign:
            if degree % 2 or sign < 0:
                flip = -1 if sign > 0 else 1
                return {"direction":{str(q):str(flip*direction[q]) for q in poly.gens},
                        "leading_degree":degree, "leading_coefficient":str(flip**degree * powers[degree])}
            break
    return None


def _general(report, poly, limits):
    potential, variables = poly.as_expr(), list(poly.gens)
    if len(variables) > min(3,limits["max_variables"]):
        raise ResourceLimit("General non-biquadratic mode is restricted to at most three variables.")
    options = {k:v for k,v in limits.items() if k in ("max_degree", "max_terms","max_operations","max_points")}
    degree = poly.total_degree()
    report["method"] = "sphere_and_stationary_ideals"
    # An explicit negative ray is conclusive even if the critical ideal has
    # positive dimension. Failure to find such a ray proves nothing.
    for q in variables:
        ray = _ray_test(poly, {v:sp.Integer(int(v==q)) for v in variables})
        if ray:
            report.update(runaway=ray, bounded_from_below=False)
            if ray["leading_degree"] == 4:
                report["quartic_status"] = "negative_direction"
            break
    if degree < 4:
        report["quartic_status"] = "semidefinite"
    if degree % 2:
        report["bounded_from_below"] = False
    elif report["quartic_status"] != "negative_direction":
        # Extremize the leading form on the compact unit sphere. For
        # isolated stationary systems all extrema are included.
        lead = sum(c*prod(v**k for v,k in zip(variables,m))
                   for m,c in poly.terms() if sum(m)==degree)
        if len(variables) == 1:
            dirs = [{variables[0]:sp.S.One}]
            complete = True
        else:
            lag = sp.Symbol("sphereMultiplier", real=True)
            eqs = [sp.diff(lead,v)-lag*v for v in variables] + [sum(x*x for x in variables)-1]
            sphere = real_points([*variables, lag], eqs, **options)
            dirs = sphere["solutions"]
            complete = sphere["status"] == "complete"
        if dirs:
            best = dirs[0]
            for d in dirs[1:]:
                if exact_sign(lead.xreplace(d)-lead.xreplace(best)) < 0:
                    best = d
            m = lead.xreplace(best)
            report["certificate"] = {"leading_degree": degree,
                                     "tested_leading_value": str(m),
                                     "all_sphere_extrema_covered": complete}
            if complete and exact_sign(m) > 0:
                report["bounded_from_below"] = True
            if degree == 4 and (complete or exact_sign(m)<0):
                report["quartic_status"] = {-1:"negative_direction", 0:"semidefinite", 1:"positive"}[exact_sign(m)]
            for d in dirs:
                ray = _ray_test(poly,d)
                if ray:
                    report.update(runaway=ray, bounded_from_below=False)
                    break
    stationary = real_points(variables, [sp.diff(potential,v) for v in variables], **options)
    report["stationary_enumeration_complete"] = stationary["status"] == "complete"
    report["diagnostics"] += stationary["diagnostics"]
    points = [(p,{}) for p in stationary["solutions"]]
    minimum = None
    if report["bounded_from_below"] is True and report["stationary_enumeration_complete"] and points:
        for p,_ in points:
            val = potential.xreplace(p)
            if minimum is None or exact_sign(val-minimum) < 0:
                minimum = val
    if report["bounded_from_below"] is None:
        report["diagnostics"].append("No global lower-bound or runaway certificate. Flat rays alone are insufficient.")
    return points, minimum


def analyze_vacuum_stability(model, config, *, max_weights=20000, max_monomials=20000,
                             max_components=4096, max_entries=2_000_000, max_rep_dimension=128,
                             max_gauge_generators=128, max_operations=200000, max_coordinates=16,
                             max_variables=8, max_degree=32, max_terms=5000, max_points=256):
    """Analyze an exact scalar potential at fixed couplings, before selecting a VEV."""
    compile_limits = dict(max_weights=max_weights, max_monomials=max_monomials, max_components=max_components,
                          max_entries=max_entries, max_rep_dimension=max_rep_dimension,
                          max_gauge_generators=max_gauge_generators)
    options = dict(max_operations=max_operations, max_variables=max_variables, max_degree=max_degree,
                   max_terms=max_terms, max_points=max_points, max_coordinates=max_coordinates)
    config = deepcopy(config)
    check_keys(config, {"parameters", "matrices", "unspecified", "point", "limits"}, "Vacuum stability")
    extra = config.get("limits", {})
    check_keys(extra,set(options),"Vacuum budgets")
    options.update(extra)
    limits = {**compile_limits,**options}
    if any(type(v) is not int or v <= 0 for v in limits.values()):
        raise ValueError("Vacuum budgets must be positive integers.")
    model, compile_action = _resolve(model)
    report = dict(task="vacuum-stability", version=__version__, status="partial", model_id=model.model_id,
                  source_model_sha256=model.source_model_sha256, structured_input=model.to_document(),
                  configuration=config, configuration_sha256=source_digest(config), limits=limits,
                  method=None, diagnostics=[], stationary_points=[], stationary_enumeration_complete=False,
                  bounded_from_below=None, quartic_status="unknown", global_minimum=None,
                  runaway=None, point_check=None, certificate=None,
                  scope={"potential":"Classical zero-temperature scalar potential, vacuum constant set to zero.",
                         "coordinates":"Independent real coordinates of the kinetic embedding, before shifting.",
                         "representatives":"Each radial support represents all sign and sphere choices, not gauge-inequivalent orbits.",
                         "coverage":"No loop corrections, tunnelling, finite temperature or lifetime."})
    try:
        lag = compile_action(**compile_limits)
        if lag["status"] != "complete":
            raise ResourceLimit("Incomplete action. No vacuum certificate.")
        bindings = {k:v for k,v in config.items() if k not in ("point", "limits")}
        bindings.setdefault("unspecified", "error")
        if bindings["unspecified"] not in ("zero","error"):
            raise ValueError("Choose error or zero for unspecified scalar couplings.")
        result = scalar_potential(lag, bindings, max_coordinates=options["max_coordinates"], max_entries=max_entries)
        v = result["potential"]
        xs = result["coordinate_symbols"]
        if not xs:
            raise ResourceLimit("The model contains no independent real scalar coordinates.")
        if v.free_symbols - set(xs):
            raise ValueError("All scalar couplings must be fixed exactly.")
        report.update(coordinates=result["coordinates"], potential=str(v),
                      parameters=complex_coordinates(result["parameter_values"]))
        probe = None
        if "point" in config:
            point = config["point"]
            check_keys(point,{str(x) for x in xs},"Real background")
            probe = {x: exact_scalar(point.get(str(x),0)) for x in xs}
            if any(z.is_real is not True or z.is_algebraic is not True for z in probe.values()):
                raise ValueError("Only exact real algebraic background components are supported.")
        poly = sp.Poly(v, *xs)
        if len(poly.terms()) > options["max_terms"] or poly.total_degree() > options["max_degree"]:
            raise ResourceLimit("The scalar potential exceeds max_terms or max_degree.")
        real_coefficient_field(poly.coeffs(), options["max_degree"])
        form = _squared_form(poly)
        if form is not None:
            rows, minimum = _radial(report,xs,form,options)
        else:
            rows, minimum = _general(report,poly,options)
        bounded = report["bounded_from_below"]
        for point, metadata in rows:
            record = _point_data(v,xs,point,minimum,bounded)
            if not record["stationary"]:
                raise ArithmeticError("Stationary representative failed exact gradient verification.")
            report["stationary_points"].append({**record, **metadata})
        if minimum is not None:
            reps = [p["values"] for p in report["stationary_points"] if p["global"]]
            if not reps:
                raise ArithmeticError("Minimum has no verified stationary representative.")
            report["global_minimum"] = {"value": str(sp.expand(minimum)), "representatives": reps}
        if probe is not None:
            report["point_check"] = _point_data(v,xs,probe,minimum,bounded)
        if (bounded is not None and report["stationary_enumeration_complete"] and
                (not bounded or minimum is not None) and report["quartic_status"] != "unknown"):
            report["status"] = "complete"
    except (ResourceLimit, ArithmeticError, NotImplementedError, sp.polys.polyerrors.BasePolynomialError) as exc:
        report["diagnostics"].append(str(exc) or "Exact vacuum certificate unavailable.")
    return report
