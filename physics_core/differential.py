# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact polynomial vector fields, ordinary ideal closure and real witnesses."""
from __future__ import annotations

from itertools import chain

import sympy as sp

from .algebra import (_Budget, _as_text, _groebner, _parse, _positive, _positive_definite,
                      _reduce, _ring, _samples, _symbols)
from .lie import ResourceLimit
from .schema import check_keys

_LIMITS = dict(max_degree=32, max_terms=5000, max_operations=200000, max_points=128)


def _prepare(symbols, equations, direction, budget):
    check_keys(direction, {str(s) for s in symbols}, "direction")
    budget.charge(len(symbols) + len(equations))
    exprs = [_parse(eq, symbols, budget) for eq in equations]
    components = {i: _parse(direction[str(s)], symbols, budget, expanded=True)
                  for i, s in enumerate(symbols) if str(s) in direction}
    used = set().union(*(eq.free_symbols for eq in exprs))
    missing = [str(s) for i, s in enumerate(symbols) if s in used and i not in components]
    ring = _ring(symbols, chain(exprs, components.values()), budget)
    forms = [budget.check(ring.from_expr(eq)) for eq in exprs]
    vectors = {i: budget.check(ring.from_expr(p)) for i, p in components.items()}
    return ring, forms, vectors, missing


def _derive(form, vectors, budget):
    # The sparse polynomial ring handles the coefficient field and exact zero
    # cancellations. Charge every product before it can expand.
    value = form.ring.zero
    for i, component in vectors.items():
        budget.charge(1 + len(form))
        if not component:
            continue
        gradient = form.diff(i)
        if gradient:
            budget.charge(len(gradient) * len(component))
            value = budget.check(value + gradient * component)
    return value


def directional_derivative(polynomial, symbols, direction, *, max_degree=32,
                           max_terms=5000, max_operations=200000):
    """Return sum_i direction[i] * d polynomial/d symbols[i] as an exact expression.

    Directions use symbol names as keys. An omitted component is allowed only
    when the polynomial does not depend on that coordinate.
    """
    budget = _Budget(max_degree, max_terms, max_operations)
    _, forms, vectors, missing = _prepare(_symbols(symbols), [polynomial], direction, budget)
    if missing:
        raise ValueError("Missing direction components for " + ", ".join(missing))
    return _derive(forms[0], vectors, budget).as_expr()


def _coordinates(raw, symbols, budget):
    names = {str(s) for s in symbols}
    check_keys(raw, names, "Point")
    if raw.keys() != names:
        raise ValueError("Supply one exact coordinate per real symbol at every point.")
    coords = tuple(_parse(raw[str(s)], symbols, budget) for s in symbols)
    if any(c.free_symbols for c in coords):
        raise ValueError("Point coordinates must be constants.")
    return coords


def _trial_points(symbols, basis, budget):
    # The first few unconstrained coordinates of a Cartesian grid often stay
    # zero in high dimension. Also try dense seeds for the free parameters.
    pivots = [(symbols[g.LM.index(1)], g.as_expr()) for g in basis if sum(g.LM) == 1]
    for seed in ((0,) * len(symbols), (1,) * len(symbols), range(1, len(symbols)+1)):
        budget.charge(1 + len(symbols) + sum(map(len, basis)))
        point = dict(zip(symbols, seed))
        # A monic, reduced lex basis contains no other pivot in any tail.
        for symbol, equation in pivots:
            point[symbol] = (symbol-equation).xreplace(point)
        yield tuple(point[s] for s in symbols)
    yield from _samples(basis, symbols)


def _check_points(result, symbols, equations, derivatives, basis, supplied, budget):
    """Recheck original equations and original Lie derivatives at exact points."""
    maximum = result["limits"]["max_points"]
    empty = result["real_status"] == "empty"
    eqs = [f.as_expr() for f in equations]
    ds = [f.as_expr() for f in derivatives]
    eq_cost = 1 + len(symbols) + sum(map(len, equations))
    d_cost = 1 + sum(map(len, derivatives))
    seen = set()

    def check(coords, source):
        seen.add(coords)
        result["points_tested"] += 1
        budget.charge(eq_cost)
        substitutions = dict(zip(symbols, coords))
        if any(sp.simplify(f.xreplace(substitutions)).is_zero is not True for f in eqs):
            if source != "automatic":
                result["diagnostics"].append(f"{source} did not verify all relations.")
            return
        point = {str(k): str(v) for k, v in substitutions.items()}
        if result["witness"] is None:
            result.update(witness=point, real_status="witnessed")
        if result["ideal_closed"] is not False or result["counterexample"] is not None:
            return
        budget.charge(d_cost)
        values = [sp.simplify(f.xreplace(substitutions)) for f in ds]
        if any(v.is_zero is False for v in values):
            result["counterexample"] = dict(point=point, values=list(map(str, values)), source=source)

    for i, point in enumerate(supplied):
        check(point, f"points[{i}]")
    if not empty:
        trials = _trial_points(symbols, basis, budget)
        while result["points_tested"] < maximum and result["counterexample"] is None:
            if result["witness"] is not None and result["ideal_closed"] is not False:
                break
            point = next(trials, None)
            if point is None:
                break
            if point not in seen:
                check(point, "automatic")


def analyze_differential(config, **overrides):
    """Check D(I) ⊆ I on the supplied generators and look for real counterexamples.

    A nonzero remainder establishes failure of *ordinary ideal* closure only.
    The separate point check can certify failure on the real locus.
    """
    from . import __version__
    check_keys(config, {"real_symbols", "relations", "direction", "points", *_LIMITS},
               "Differential configuration")
    check_keys(overrides, set(_LIMITS), "Differential options")
    names = config.get("real_symbols")
    if not isinstance(names, list) or any(not isinstance(n, str) for n in names):
        raise ValueError("Provide a list of real symbol names.")
    symbols = _symbols(names)
    relations, points = config.get("relations"), config.get("points", [])
    if not isinstance(relations, list) or not isinstance(points, list):
        raise ValueError("relations and points must be lists.")
    limits = {k: _positive(overrides.get(k, config.get(k, default))) for k, default in _LIMITS.items()}
    budget = _Budget(limits["max_degree"], limits["max_terms"], limits["max_operations"])
    result = dict(task="differential", version=__version__, status="partial",
                  real_symbols=names, direction={}, missing_direction=[], derivatives=[],
                  ideal_closed=None, groebner_basis=[], unit_ideal=None, real_status="unknown",
                  witness=None, counterexample=None, diagnostics=[], points_tested=0,
                  limits=limits, operations=0, order="lex",
                  scope="Ordinary ideal closure under a polynomial derivation. "
                        "A finite real point search cannot certify real radical membership.")
    try:
        if len(points) > limits["max_points"]:
            raise ResourceLimit("Supplied point count exceeds max_points.")
        ring, forms, vectors, missing = _prepare(symbols, relations, config.get("direction"), budget)
        result["direction"] = {names[i]: str(v.as_expr()) for i, v in vectors.items()}
        result["missing_direction"] = missing
        supplied = [_coordinates(p, symbols, budget) for p in points]
        basis = _groebner(ring, forms, budget)
        unit = basis == [ring.one]
        result.update(groebner_basis=_as_text(basis), unit_ideal=unit)
        if unit or any(_positive_definite(f) for f in basis):
            result["real_status"] = "empty"
            result["diagnostics"].append("No real point satisfies all relations.")
        derivatives = []
        if missing:
            result["diagnostics"].append("Missing direction components for " + ", ".join(missing))
        else:
            for form in forms:
                derivative = _derive(form, vectors, budget)
                derivatives.append(derivative)
                remainder = _reduce(derivative, basis, budget)
                result["derivatives"].append(dict(relation=str(form.as_expr()),
                                                   derivative=str(derivative.as_expr()),
                                                   remainder=str(remainder.as_expr()),
                                                   member=not remainder))
            result["ideal_closed"] = all(item["member"] for item in result["derivatives"])
        _check_points(result, symbols, forms, derivatives, basis, supplied, budget)
        if not missing:
            result["status"] = "complete"
        if (result["ideal_closed"] is False and result["counterexample"] is None
                and result["real_status"] != "empty"):
            result["diagnostics"].append("Nonzero remainder, no verified real counterexample. "
                                         "Invariance of the real locus remains undetermined.")
    except ResourceLimit as error:
        result["diagnostics"].append(str(error))
    result["operations"] = budget.used
    return result
