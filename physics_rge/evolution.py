# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Finite-scale evolution of explicit autonomous polynomial RG systems.

Inputs are parsed by Physics Core. No expression is passed to eval or lambdify.
The ODE implementation is an independent Dormand--Prince 5(4) integrator.
"""
from __future__ import annotations

from copy import deepcopy
import math

from physics_core.lie import ResourceLimit
from physics_core.model import source_digest
from physics_core.schema import check_keys


# Stages at 1/5, 3/10, 4/5, 8/9, 1, 1. The final row is the fifth-order update.
_A = (
    (1/5,),
    (3/40, 9/40),
    (44/45, -56/15, 32/9),
    (19372/6561, -25360/2187, 64448/6561, -212/729),
    (9017/3168, -355/33, 46732/5247, 49/176, -5103/18656),
    (35/384, 0, 500/1113, 125/192, -2187/6784, 11/84),
)
_B4 = (5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40)
_ERROR = tuple(a-b for a, b in zip(_A[-1]+(0,), _B4))
_SCALES = {"(4 pi)^2 d/d ln mu": 1/(4*math.pi)**2, "d/d ln mu": 1.0}
_LABELS = {"name", "scheme", "reference", "model_id", "family_id"}
_OPTIONS = {"max_abs", "max_step", "max_steps", "max_operations", "atol", "rtol",
            "initial", "mu_start", "mu_end", "scales", "samples"}


def _number(x, name, positive=False):
    if type(x) not in (int, float):
        raise ValueError(f"{name} must be a JSON number.")
    try:
        v = float(x)
    except OverflowError as exc:
        raise ValueError(f"{name} overflows double precision.") from exc
    if not math.isfinite(v) or (positive and v <= 0):
        raise ValueError(f"{name} must be finite" + (" and positive." if positive else "."))
    return v


def _count(x, name, upper, lower=1):
    if type(x) is not int or not lower <= x <= upper:
        raise ValueError(f"{name} must be an integer in [{lower}, {upper}].")
    return x


def _distance(scale, start):
    if scale == start:
        return 0.
    delta = (scale-start)/start
    if abs(delta) < 0.5:
        return math.log1p(delta)
    return math.log(scale)-math.log(start)


def _scale(start, end, t):
    # Multiplication by exp(t) may overflow even when the final scale is finite.
    if abs(t) < 0.5:
        return start + start*math.expm1(t)
    return math.exp(min(math.log(max(start, end)), math.log(start)+t))


def _grid(config, width):
    start = _number(config.get("mu_start"), "mu_start", True)
    end = _number(config.get("mu_end"), "mu_end", True)
    duration = _distance(end, start)
    limit = min(10_001, 500_000//width)
    if "scales" in config:
        if "samples" in config:
            raise ValueError("Choose scales or samples.")
        scales = config["scales"]
        if not isinstance(scales, list) or len(scales) > limit:
            raise ValueError("Provide a bounded list of scales.")
        points = [_number(v, "scale", True) for v in scales]
        if not points or points[0] != start:
            points.insert(0, start)
        if points[-1] != end:
            points.append(end)
        if len(points) > limit:
            raise ValueError("Too many output values.")
        grid = [(_distance(v, start), v) for v in points]
    else:
        n = _count(config.get("samples", 21), "samples", limit, lower=2)
        if start == end:
            return [(0., start)]
        inner = [duration*i/(n-1) for i in range(1, n-1)]
        grid = [(0., start), *((t, _scale(start, end, t)) for t in inner), (duration, end)]
    sign = 1 if duration > 0 else -1
    for (t, a), (u, b) in zip(grid, grid[1:]):
        if sign*(u-t) <= 0 or sign*(b-a) <= 0:
            raise ValueError("Scales must be strictly ordered and distinct at double precision.")
    return grid


def _equations(symbols, beta, factor, limit):
    import sympy as sp
    from physics_core.algebra import polynomial_expression

    fields = tuple(symbols.values())
    count = 0
    vector = []
    for name in symbols:
        expr = polynomial_expression(beta[name], fields, max_operations=limit, expanded=True)
        sparse = []
        for powers, coeff in sp.Poly(expr, *fields, domain="EX").terms():
            if coeff == 0:
                continue
            number = float(coeff)*factor
            if not math.isfinite(number) or number == 0.:
                raise ArithmeticError("A polynomial coefficient is outside the double-precision range.")
            exponents = tuple((j, p) for j, p in enumerate(powers) if p)
            sparse.append((number, exponents))
            count += len(exponents)+1
            if count > min(100_000, limit):
                raise ResourceLimit("RHS polynomial work exceeds the evaluation budget.")
        vector.append(sparse)
    return vector, count+len(vector)


def _finite(x):
    if not math.isfinite(x):
        raise ArithmeticError("Non-finite state or derivative.")
    return x


def _trial(y, h, rhs, atol, rtol):
    stages = [rhs(y)]
    for row in _A:
        next_y = tuple(_finite(v + h*math.fsum(c*k[j] for c, k in zip(row, stages)))
                       for j, v in enumerate(y))
        stages.append(rhs(next_y))
    error = 0.
    for j, (a, b) in enumerate(zip(y, next_y)):
        err = h*math.fsum(c*k[j] for c, k in zip(_ERROR, stages))
        scale = _finite(atol + rtol*max(abs(a), abs(b)))
        error = max(error, abs(_finite(err/scale)))
    return next_y, error


def _integrate(report, grid, y, limits, vector, cost):
    options = report["options"]
    stats = report["statistics"]
    names = report["real_symbols"]
    start, end = grid[0][1], grid[-1][1]
    t = 0.
    sign = 1. if end > start else -1.
    failure_count = 0
    step = options["max_step"]
    bound = None

    def point(mu, state):
        return {"mu": mu, "values": dict(zip(names, state))}

    def rhs(state):
        if stats["operations"] + cost > options["max_operations"]:
            raise ResourceLimit("RHS evaluation exceeded max_operations.")
        stats["operations"] += cost
        stats["evaluations"] += 1
        return tuple(_finite(math.fsum(c*math.prod(state[i]**p for i, p in powers)
                                      for c, powers in terms)) for terms in vector)

    def stop(reason, detail):
        report.update(status="stopped", reason=reason)
        report["diagnostics"].append(detail)

    def hits(state):
        return [k for k, value in zip(names, state) if k in limits and abs(value) >= limits[k]]

    def reached(upper, values, labels):
        report["event"] = {"kind": "max_abs", "parameters": labels,
                           "at_or_beyond_limit": point(upper, values), "limits": limits,
                           "last_recorded": report["final"]}
        stop("max_abs", "A specified magnitude limit was reached. This is not a pole determination.")

    report["final"] = point(start, y)
    report["trajectory"].append(report["final"])
    if hits(y):
        return reached(start, y, hits(y))
    for target, scale in grid[1:]:
        while sign*(target-t) > 0:
            if stats["attempts"] >= options["max_steps"]:
                return stop("max_steps", "Attempt budget exhausted before reaching mu_end.")
            distance = abs(target-t)
            h = sign*min(step, distance)
            nxt = target if abs(h) == distance else t+h
            if nxt == t:
                return stop("step_underflow", "A smaller step cannot advance the logarithmic scale.")
            stats["attempts"] += 1
            try:
                candidate, ratio = _trial(y, h, rhs, options["atol"], options["rtol"])
            except (ArithmeticError, ValueError):
                stats["rejected"] += 1
                failure_count += 1
                if failure_count >= 12 or t+h*0.1 == t:
                    return stop("nonfinite", "Repeated non-finite stage values. Last finite state retained.")
                step = abs(h)*0.1
                continue
            failure_count = 0
            if ratio > 1:
                step = abs(h)*max(0.1, 0.9*ratio**(-0.2))
                stats["rejected"] += 1
                continue
            hit = hits(candidate)
            if hit:
                stats["rejected"] += 1
                if abs(h) <= max(1e-10, 8*math.ulp(nxt)):
                    return reached(scale if nxt == target else _scale(start, end, nxt), candidate, hit)
                # Refine an observed crossing without taking a state beyond the limit.
                bound = nxt
                step = 0.5*abs(h)
                continue
            stats["accepted"] += 1
            stats["max_accepted_error_ratio"] = max(stats["max_accepted_error_ratio"], ratio)
            t, y = nxt, candidate
            report["final"] = point(scale if t == target else _scale(start, end, t), y)
            step = min(options["max_step"], abs(h)*(5 if not ratio else min(5, 0.9*ratio**(-0.2))))
            if bound is not None:
                if sign*(bound-t) > 0:
                    step = min(step, abs(bound-t))
                else:
                    bound = None
        report["trajectory"].append(report["final"])
    report.update(status="complete", reason="target_reached", complete=True)


def evolve(config):
    """Integrate a complete polynomial vector in ln(mu) with explicit normalization."""
    from . import __version__
    from physics_core.symbolic import flavour_symbols

    check_keys(config, _LABELS | _OPTIONS | {"real_symbols", "beta", "loop_order", "normalization"},
               "RG evolution")
    for key in _LABELS:
        if key in config and (not isinstance(config[key], str) or not config[key].strip()):
            raise ValueError(f"Expected a nonempty string for {key}.")
    names = config.get("real_symbols")
    if not isinstance(names, list) or not 1 <= len(names) <= 256:
        raise ValueError("Declare between 1 and 256 real_symbols.")
    symbols = flavour_symbols(names)
    norm = config.get("normalization")
    if not isinstance(norm, str) or norm not in _SCALES:
        raise ValueError(f"Specify normalization as one of {list(_SCALES)}.")
    order = config.get("loop_order")
    if type(order) is not int or order < 1:
        raise ValueError("Specify a positive integer loop_order.")
    beta, initial = config.get("beta", {}), config.get("initial", {})
    check_keys(beta, set(names), "beta")
    check_keys(initial, set(names), "initial")
    if any(type(b) not in (str, int) for b in beta.values()):
        raise ValueError("Use integer or exact polynomial text for beta functions.")
    y0 = {k: _number(v, "initial."+k) for k, v in initial.items()}
    threshold = config.get("max_abs", {})
    if not isinstance(threshold, dict):
        threshold = dict.fromkeys(names, _number(threshold, "max_abs", True))
    check_keys(threshold, set(names), "max_abs")
    limits = {k: _number(v, "max_abs."+k, True) for k, v in threshold.items()}
    grid = _grid(config, len(names))
    options = {k: _number(config.get(k, default), k, True)
               for k, default in (("rtol", 1e-8), ("atol", 1e-11), ("max_step", 0.25))}
    if not 1e-14 <= options["rtol"] <= 0.1:
        raise ValueError("rtol must be between 1e-14 and 0.1.")
    options["max_abs"] = limits
    options["max_steps"] = _count(config.get("max_steps", 100_000), "max_steps", 2_000_000)
    options["max_operations"] = _count(config.get("max_operations", 20_000_000),
                                       "max_operations", 500_000_000)
    missing_beta = [k for k in names if k not in beta]
    missing_values = [k for k in names if k not in y0]
    report = {
        "task": "evolve", "version": __version__, "status": "incomplete", "complete": False,
        "reason": None, "configuration": deepcopy(config), "configuration_sha256": source_digest(config),
        "real_symbols": list(names), "loop_order": order, "normalization": norm,
        "model_id": config.get("model_id"), "family_id": config.get("family_id"),
        "method": "Dormand-Prince 5(4)", "options": options, "missing_beta": missing_beta,
        "missing_initial": missing_values, "requested_samples": len(grid),
        "trajectory": [], "final": None, "event": None, "diagnostics": [],
        "statistics": {"attempts": 0, "accepted": 0, "rejected": 0, "evaluations": 0,
                       "operations": 0, "max_accepted_error_ratio": 0.},
        "scope": {"fixed_eft": True, "threshold_matching": False, "stiff_solver": False,
                  "event_test": "Magnitude at accepted trial endpoints, refined in log scale.",
                  "error_test": "Componentwise local embedded estimate. No global error bound."},
    }
    if missing_beta or missing_values:
        report["reason"] = "missing_beta" if missing_beta else "missing_initial"
        report["diagnostics"].append("Supply an explicit beta and an initial value for every coordinate.")
        return report
    try:
        vector, cost = _equations(symbols, beta, _SCALES[norm], options["max_operations"])
        _integrate(report, grid, tuple(y0[k] for k in names), limits, vector, cost)
    except ResourceLimit as exc:
        report["reason"] = "resource_limit"
        report["diagnostics"].append(str(exc))
    except ArithmeticError as exc:
        report["reason"] = "nonfinite"
        report["diagnostics"].append(str(exc))
    return report


def evolution_markdown(report):
    """Render a compact summary. JSON preserves the full sampling and metadata."""
    rows = ["# Numerical RG evolution", "", f"Calculation status **{report['status']}** ({report['reason']}).",
            "", f"The solver uses {report['method']} with the input normalization {report['normalization']}.",
            "", f"The solver returned {len(report['trajectory'])} of {report['requested_samples']} requested samples.",
            "Error control uses local estimates at each step. This calculation does not perform threshold "
            "matching or identify Landau poles.", ""]
    if report["final"]:
        end = report["final"]
        rows += [f"The last recorded scale is {end['mu']:.12g}.", "", "| Parameter | Last recorded value |", "| --- | ---: |"]
        rows += [f"| {k} | {v:.12g} |" for k, v in end["values"].items()]
    if report["event"]:
        rows += ["", "The absolute value limit was reached for " + ", ".join(report["event"]["parameters"]) + "."]
    if report["diagnostics"]:
        rows += ["", "## Diagnostics", ""] + ["- " + d for d in report["diagnostics"]]
    return "\n".join(rows)+"\n"
