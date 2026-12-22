# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Run fixed-scale EFT intervals with explicitly supplied, directed matching maps."""
from __future__ import annotations

from copy import deepcopy
import math

from physics_core.lie import ResourceLimit
from physics_core.model import source_digest
from physics_core.schema import check_keys

from .events import _monitor, locate_events
from .evolution import _finite, _number, evolve
from .system import attach_system


def _tower(config):
    """Check the order and boundary data for the complete tower before integration."""
    from physics_core.symbolic import flavour_symbols

    check_keys(config, {"mu_start", "initial", "regimes"}, "Threshold evolution")
    regimes = config.get("regimes")
    if not isinstance(regimes, list) or not 2 <= len(regimes) <= 32:
        raise ValueError("Supply between 2 and 32 regimes in evolution order.")
    start = _number(config.get("mu_start"), "mu_start", True)
    direction = None
    stages, labels = [], set()
    for i, raw in enumerate(regimes):
        if not isinstance(raw, dict) or {"mu_start", "initial"} & raw.keys():
            raise ValueError("Each regime inherits its starting scale and state.")
        opts = dict(raw)
        label = opts.get("name")
        if not isinstance(label, str) or not label.strip() or label in labels:
            raise ValueError("Each regime needs a distinct, nonempty name.")
        labels.add(label)
        end = _number(opts.get("mu_end"), "mu_end", True)
        if end == start or (direction is not None and direction != (end > start)):
            raise ValueError("All thresholds and endpoints must be strictly monotone.")
        direction = end > start
        opts["mu_start"] = start
        start = end
        if not i and "match" in opts:
            raise ValueError("The first regime starts from initial and cannot have a match.")
        mapping = opts.pop("match", None)
        system_id = None
        if "system" in opts:
            system = opts.pop("system")
            opts = attach_system(opts, system)
            system_id = system["system_id"]
        names = opts.get("real_symbols")
        if not isinstance(names, list) or not 1 <= len(names) <= 256:
            raise ValueError("Declare between 1 and 256 real_symbols per regime.")
        symbols = flavour_symbols(names)
        for kind, table in (("beta", opts.get("beta")),
                            ("match" if i else "initial", mapping if i else config.get("initial"))):
            check_keys(table, set(names), f"{label} {kind}")
            if table.keys() != symbols.keys():
                raise ValueError(f"{label} needs exactly one {kind} entry per coordinate.")
        stages.append((opts, mapping, symbols, system_id))
    return stages, "up" if direction else "down"


def _polynomial(expr, symbols, state, budget):
    """Evaluate the same restricted sparse polynomials used by event monitors."""
    if type(expr) not in (str, int):
        raise ValueError("Use exact polynomial strings or integers for matching.")
    terms, cost = _monitor(expr, symbols, 200_000)
    if cost > budget:
        raise ResourceLimit("Matching exceeded the per-threshold polynomial budget.")
    parts = []
    for coef, powers in terms:
        if any(state[name] == 0. for name, _ in powers):
            continue
        for name, power in powers:
            coef = _finite(coef * state[name]**power)
            if not coef:
                raise ArithmeticError("Matching monomial underflow.")
        parts.append(coef)
    return _finite(math.fsum(parts)), budget-cost


def _match(mapping, symbols, state):
    # Evaluate all right hand sides against the same incoming coordinates.
    values = {}
    budget = 100_000
    for key, value in mapping.items():
        if isinstance(value, dict):
            check_keys(value, {"numerator", "denominator", "min_abs_denominator"}, "Rational match")
            guard = _number(value.get("min_abs_denominator", 0), "min_abs_denominator")
            if guard < 0:
                raise ValueError("min_abs_denominator must be nonnegative.")
            num, budget = _polynomial(value.get("numerator"), symbols, state, budget)
            den, budget = _polynomial(value.get("denominator"), symbols, state, budget)
            if abs(den) <= guard:
                raise ArithmeticError(f"Matching denominator for {key} is zero or within its guard.")
            values[key] = _finite(num/den)
            if num and not values[key]:
                raise ArithmeticError(f"Matching quotient for {key} underflowed.")
        else:
            values[key], budget = _polynomial(value, symbols, state, budget)
    return values


def evolve_thresholds(config):
    """Evolve a directed sequence of explicit theories, retaining both threshold limits."""
    from . import __version__

    tower, direction = _tower(config)
    report = dict(task="thresholds", version=__version__, status="incomplete", complete=False,
                  configuration_sha256=source_digest(config), direction=direction, reason=None,
                  stages=[], matches=[], events=[], diagnostics=[], final=None,
                  scope={"matching": "User-specified maps at fixed scales in evolution order.",
                         "automatic_decoupling": False, "automatic_matching": False,
                         "event_search": "Within each regime only. No root interpolation across jumps.",
                         "error_test": "Local integration estimates only. Matching errors are not propagated."})
    state = config["initial"]
    for i, (opts, mapping, _, system_id) in enumerate(tower):
        label = opts["name"]
        if i:
            previous, _, symbols, _ = tower[i-1]
            try:
                target = _match(mapping, symbols, state)
            except (ArithmeticError, ResourceLimit) as exc:
                report["reason"] = "matching_budget" if isinstance(exc, ResourceLimit) else "matching_numerics"
                report["diagnostics"].append(f"{previous['name']} -> {label} at {opts['mu_start']}: {exc}")
                return report
            report["matches"].append(dict(mu=opts["mu_start"], source=previous["name"], target=label,
                                          before=deepcopy(state), after=deepcopy(target),
                                          expressions=deepcopy(mapping)))
            state = target
        settings = dict(opts, initial=state)
        result = locate_events(settings) if "monitors" in settings else evolve(settings)
        run = result.get("evolution", result)
        report["stages"].append(dict(name=label, system_id=system_id, result=result))
        report["events"].extend(dict(deepcopy(e), regime=label) for e in result.get("events", []))
        report["diagnostics"].extend(f"{label}: {d}" for d in result["diagnostics"])
        if run["final"] is not None:
            report["final"] = dict(deepcopy(run["final"]), regime=label)
        if not result["complete"]:
            report.update(status=result["status"], reason=result["reason"])
            return report
        state = run["final"]["values"]
    report.update(status="complete", complete=True, reason="target_reached")
    return report
