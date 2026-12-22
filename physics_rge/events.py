# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Locate sampled polynomial zeros on a fixed-theory RG trajectory."""
from __future__ import annotations

from copy import deepcopy
import math
import re

from physics_core.lie import ResourceLimit
from physics_core.model import source_digest

from .evolution import (_SCALES, _count, _distance, _equations, _finite,
                        _integrate, _number, _scale, evolve)
from .render import _safe


def _options(config):
    if not isinstance(config, dict):
        raise ValueError("An event configuration must be an object.")
    raw = dict(config)
    monitors = raw.pop("monitors", None)
    if (not isinstance(monitors, dict) or not 1 <= len(monitors) <= 32 or
            any(not isinstance(k, str) or not re.fullmatch(r"[A-Za-z][A-Za-z0-9_-]{0,63}", k)
                or type(v) not in (str, int) for k, v in monitors.items())):
        raise ValueError("Supply 1 to 32 named polynomial monitors, using ASCII labels.")
    tol = _number(raw.pop("event_log_tol", 1e-8), "event_log_tol", True)
    if not 1e-14 <= tol <= 1.:
        raise ValueError("event_log_tol must be in [1e-14, 1].")
    limits = {"event_log_tol": tol}
    for key, default, cap in (("max_events", 128, 2048),
                              ("max_refinements", 2048, 20_000),
                              ("max_event_operations", 20_000_000, 500_000_000)):
        limits[key] = _count(raw.pop(key, default), key, cap)
    return raw, dict(monitors), limits


def _monitor(expr, symbols, limit):
    import sympy as sp
    from physics_core.algebra import polynomial_expression

    fields = tuple(symbols.values())
    parsed = polynomial_expression(expr, fields, max_operations=limit)
    terms = []
    cost = 1
    for powers, coeff in sp.Poly(parsed, *fields, domain="EX").terms():
        if not coeff:
            continue
        number = float(coeff)
        if not math.isfinite(number) or not number:
            raise ArithmeticError("A monitor coefficient lies outside the double-precision range.")
        active = [(str(x), p) for x, p in zip(fields, powers) if p]
        terms.append((number, active))
        cost += 1+len(active)
    return terms, cost


class _Search:
    """Re-use the evolution engine's adaptive stepping and cache its parsed vector."""
    def __init__(self, report, symbols):
        self.run = report["evolution"]
        self.limits = report["options"]
        self.stats = report["statistics"]
        self.symbols = symbols
        self.vector = None

    def remaining(self):
        return self.limits["max_event_operations"] - self.stats["operations"]

    def evaluate(self, monitor, point):
        terms, cost = monitor
        if cost > self.remaining():
            raise ResourceLimit("Monitor evaluation exhausted max_event_operations.")
        self.stats["operations"] += cost
        self.stats["monitor_evaluations"] += 1
        state = point["values"]
        # Reject floating-point underflow in a nonzero monomial. A spurious
        # zero would otherwise be misreported as an observed event.
        parts = []
        for coeff, powers in terms:
            value = coeff
            for key, p in powers:
                if state[key] == 0.:
                    value = 0.
                    break
                value = _finite(value * state[key]**p)
                if not value:
                    raise ArithmeticError("Monitor monomial underflow.")
            parts.append(value)
        return _finite(math.fsum(parts))

    def midpoint(self, a, b, dt):
        if self.stats["refinements"] >= self.limits["max_refinements"]:
            raise ResourceLimit("Exhausted max_refinements.")
        start, end = a["mu"], b["mu"]
        mid = _scale(start, end, dt/2)
        if not min(start,end) < mid < max(start,end):
            raise ArithmeticError("No representable scale inside the current bracket.")
        options = dict(self.run["options"], max_operations=self.remaining())
        if self.vector is None:
            cfg = self.run["configuration"]
            self.vector, self.cost = _equations(self.symbols, cfg["beta"],
                                                 _SCALES[cfg["normalization"]],
                                                 self.run["options"]["max_operations"])
        stats = dict(attempts=0, accepted=0, rejected=0, evaluations=0,
                     operations=0, max_accepted_error_ratio=0.)
        trial = dict(options=options, statistics=stats, real_symbols=self.run["real_symbols"],
                     trajectory=[], diagnostics=[])
        grid = [(0., start), (_distance(mid, start), mid)]
        initial = tuple(a["values"][k] for k in trial["real_symbols"])
        self.stats["refinements"] += 1
        try:
            _integrate(trial, grid, initial, options["max_abs"], self.vector, self.cost)
        finally:
            self.stats["operations"] += stats["operations"]
            self.stats["rhs_evaluations"] += stats["evaluations"]
        if trial["status"] != "complete":
            raise ArithmeticError("Midpoint evolution stopped at "+trial["reason"]+".")
        return trial["final"]

    def refine(self, monitor, event, a, b, x, y):
        while True:
            dt = _distance(b["mu"], a["mu"])
            best, residual = (a, x) if abs(x) <= abs(y) else (b, y)
            event.update(bracket=[a["mu"], b["mu"]], monitor_values=[x, y],
                         log_width=abs(dt), residual=residual, **best)
            if abs(dt) <= self.limits["event_log_tol"]:
                event["status"] = "located"
                return
            point = self.midpoint(a, b, dt)
            value = self.evaluate(monitor, point)
            if value == 0.:
                a = b = point
                x = y = 0.
            elif (x < 0) == (value < 0):
                a, x = point, value
            else:
                b, y = point, value


def _candidates(points, values):
    """Coalesce runs of sampled exact zeros. Avoid counting either edge twice."""
    i = 0
    while i < len(points):
        x = values[i]
        if x == 0.:
            j = i
            while j+1 < len(points) and values[j+1] == 0.:
                j += 1
            direction = 0
            if i and j+1 < len(points) and (values[i-1] < 0) != (values[j+1] < 0):
                direction = 1 if values[i-1] < 0 else -1
            yield i, j, direction
            i = j
        elif i+1 < len(points) and values[i+1] and (values[i+1] < 0) != (x < 0):
            yield i, i+1, (1 if x < 0 else -1)
        i += 1


def locate_events(config):
    """Keep the original evolution intact and refine observed sign changes only."""
    from physics_core.symbolic import flavour_symbols

    raw, monitors, limits = _options(config)
    run = evolve(raw)
    report = {k:run[k] for k in ("version", "status", "reason", "complete", "model_id",
                                  "family_id", "loop_order", "normalization")}
    report.update(task="events", configuration_sha256=source_digest(config),
                  evolution=run, diagnostics=list(run["diagnostics"]),
                  monitors=monitors, events=[], options=limits,
                  statistics=dict(refinements=0, operations=0, monitor_evaluations=0,
                                  rhs_evaluations=0),
                  scope={"test":"Sampled zeros and sign changes in trajectory order.",
                         "exhaustive":False, "threshold_matching":False,
                         "limitation":"Unsampled tangencies and pairs of roots can be missed. "
                                      "Brackets describe numerical trajectories only."})
    points = list(run["trajectory"])
    if run["final"] and (not points or points[-1]["mu"] != run["final"]["mu"]):
        points.append(run["final"])
    report["searched_through"] = points[-1]["mu"] if points else None
    symbols = flavour_symbols(run["real_symbols"])
    search = _Search(report, symbols)
    events = report["events"]
    try:
        compiled = {k:_monitor(v, symbols, limits["max_event_operations"])
                    for k,v in sorted(monitors.items())}
        candidates = []
        for name, monitor in compiled.items():
            values = [search.evaluate(monitor, p) for p in points]
            for i,j,direction in _candidates(points, values):
                candidates.append((i, j, name, direction, values[i], values[j]))
        candidates.sort()
        report["statistics"]["detected"] = len(candidates)
        for i,j,name,direction,x,y in candidates[:limits["max_events"]]:
            a, b = points[i], points[j]
            event = dict(name=name, direction=direction, kind="crossing", status="unresolved")
            events.append(event)
            if x:
                search.refine(compiled[name], event, a, b, x, y)
            else:
                event.update(kind="sample_zero" if i==j else "zero_run", status="observed",
                             bracket=[a["mu"],b["mu"]], monitor_values=[0.,0.],
                             log_width=abs(_distance(b["mu"],a["mu"])), residual=0., **a)
        if len(candidates) > len(events):
            raise ResourceLimit("Detected more brackets than max_events.")
    except (ResourceLimit, ArithmeticError) as exc:
        report.update(complete=False, status="incomplete",
                      reason="event_budget" if isinstance(exc,ResourceLimit) else "event_numerics")
        report["diagnostics"].append(str(exc))
    sign = -1 if raw["mu_end"] < raw["mu_start"] else 1
    events.sort(key=lambda e:(sign*e["mu"], e["name"]))
    # Report values are independent copies even for exact endpoint observations.
    report["events"] = deepcopy(events)
    return report


def events_markdown(report):
    lines = ["# Polynomial zeros along the RG trajectory", "",
             f"Event search **{report['status']}** ({report['reason']}).",
             f"The underlying evolution has status {report['evolution']['status']}. "
             f"The search recorded {len(report['events'])} events.", "",
             "The search detects zeros at sample points and sign changes between adjacent samples. "
             "It can miss tangential zeros or multiple crossings in a single interval. "
             "These events describe the numerical trajectory alone and do not establish vacuum symmetry breaking.", ""]
    if report["events"]:
        lines += ["| Monitor | Type | Status | Scale | Bracket | Residual |",
                  "| --- | --- | --- | ---: | --- | ---: |"]
        for ev in report["events"]:
            a,b = ev["bracket"]
            lines.append(f"| {_safe(ev['name'])} | {ev['kind']} | {ev['status']} | "
                         f"{ev['mu']:.12g} | [{a:.12g}, {b:.12g}] | {ev['residual']:.5g} |")
    if report["diagnostics"]:
        lines += ["", "## Diagnostics", ""] + ["- "+_safe(x) for x in report["diagnostics"]]
    return "\n".join(lines)+"\n"
