# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""RG invariance of polynomial parameter relations for a supplied beta vector.

The symbolic layer is imported only for this task. Ordinary anomaly checks
and the report renderer do not need SymPy or the classical model package.
"""
from copy import deepcopy

from physics_core.model import source_digest
from physics_core.schema import check_keys

from . import __version__
from .system import attach_system


_BUDGETS = {"max_operations", "max_degree", "max_terms", "max_points"}
_LABELS = {"name", "scheme", "normalization", "reference"}


def _interpret(result):
    """Separate algebraic closure, existence of a real locus and its invariance."""
    if result["real_status"] == "empty":
        return "empty", "no_real_parameters", None
    if result.get("missing_direction"):
        return "incomplete", "missing_beta", None
    if result["status"] != "complete":
        return "incomplete", "calculation_incomplete", None
    if result["counterexample"] is not None:
        return "violated", "nonzero_derivative_on_real_locus", False
    if result["real_status"] != "witnessed":
        return "undetermined", "real_existence_unknown", None
    if result["ideal_closed"] is True:
        return "closed", "invariant_ideal", True
    # A derivative may vanish on the whole real locus without belonging to
    # the given ideal. Never interpret a nonzero remainder alone as RG drift.
    return "undetermined", "no_real_counterexample_certified", None


def analyze_rg_stability(config):
    """Check the supplied polynomial flow in a fixed field basis and EFT.

    All relations are equalities to zero in the declared real variables.
    The loop order labels the input vector as a whole. Missing components
    are not set to zero. Components irrelevant to every relation may be
    omitted. See RG_STABILITY.md for the exact JSON contract.
    """
    from physics_core.differential import analyze_differential
    from physics_core.parameter_relations import validate_relation_id

    check_keys(config, _BUDGETS | _LABELS | {
        "model_id", "family_id", "relations_id", "real_symbols", "relations", "beta",
        "loop_order", "witnesses",
    }, "RG stability")
    for field in _LABELS:
        if field in config and (not isinstance(config[field], str) or not config[field].strip()):
            raise ValueError(f"{field} must be a nonempty string.")
    order = config.get("loop_order")
    if type(order) is not int or order < 1:
        raise ValueError("Declare a positive integer loop_order for the supplied beta vector.")
    if not isinstance(config.get("relations"), list) or not config["relations"]:
        raise ValueError("Supply at least one relation as a polynomial equal to zero.")
    beta = config.get("beta", {})
    if not isinstance(beta, dict) or any(type(v) not in (int, str) for v in beta.values()):
        raise ValueError("beta must map real parameter names to exact polynomials.")
    points = config.get("witnesses", [])
    if not isinstance(points, list) or any(
            not isinstance(p, dict) or any(type(v) not in (int, str) for v in p.values())
            for p in points):
        raise ValueError("witnesses must list points with exact coordinates.")
    relations_id = validate_relation_id(config)
    work = {k: v for k, v in config.items() if k in _BUDGETS}
    work.update(real_symbols=config["real_symbols"], relations=config["relations"],
                direction=beta, points=points)
    result = analyze_differential(work)
    status, reason, invariant = _interpret(result)
    return {
        "version": __version__, "task": "rg-stability", "status": status, "reason": reason,
        "complete": status in {"closed", "violated", "empty"},
        "model_id": config.get("model_id"), "family_id": config.get("family_id"),
        "relations_id": relations_id,
        "configuration_sha256": source_digest(config), "configuration": deepcopy(config),
        "loop_order": order, "scheme": config.get("scheme"), "normalization": config.get("normalization"),
        "scope": {"beta_source": "supplied", "fixed_basis": True, "fixed_eft": True,
                  "higher_orders_checked": False, "thresholds_checked": False},
        "invariant": invariant, "ideal_closed": result.get("ideal_closed"),
        "real_status": result.get("real_status", "unknown"),
        "witness": result.get("witness"), "counterexample": result.get("counterexample"),
        "groebner_basis": result["groebner_basis"], "unit_ideal": result["unit_ideal"],
        "limits": result["limits"], "operations": result["operations"],
        "points_tested": result["points_tested"],
        "checks": result.get("derivatives", []),
        "missing_beta": result.get("missing_direction", []),
        "diagnostics": result.get("diagnostics", []),
    }


def rg_markdown(report):
    """Render the quantum verdict and the exact mathematical evidence."""
    from .render import _safe

    verdict = {
        "invariant_ideal": "The supplied RG flow preserves all relations.",
        "nonzero_derivative_on_real_locus": "A real point satisfies all relations but has a nonzero directional derivative.",
        "no_real_parameters": "The relations have no common real solution, so stability does not apply.",
        "real_existence_unknown": "The existence of a real solution is unresolved. Physical stability remains open.",
        "no_real_counterexample_certified": "The ordinary ideal fails the closure test. No real counterexample has been established, so invariance remains open.",
        "missing_beta": "Required beta functions are missing and were not set to zero.",
        "calculation_incomplete": "The calculation is incomplete. Invariance remains open.",
    }[report["reason"]]
    lines = ["# RG stability of parameter relations", "", f"**{verdict}**", "",
             f"The input specifies loop order {report['loop_order']} for the beta functions. "
             "The test holds the basis and effective theory fixed and covers only the supplied polynomial flow. "
             "It excludes higher-order corrections and threshold matching.", ""]
    if report["configuration"].get("reference"):
        lines += ["The input equations come from " + _safe(report["configuration"]["reference"]) + ".", ""]
    for field, label in (("scheme", "Renormalization scheme"), ("normalization", "Normalization"),
                         ("model_id", "Model ID"), ("family_id", "Parameter family ID"),
                         ("relations_id", "Parameter relations ID")):
        if report.get(field):
            lines += [f"**{label}** {_safe(report[field])}", ""]
    if report["missing_beta"]:
        lines += ["Supply beta functions for " + ", ".join(map(_safe, report["missing_beta"])) + ".", ""]
    if report["checks"]:
        lines += ["| Polynomial set to zero | RG directional derivative | Normal remainder | In the ideal |",
                  "| --- | --- | --- | --- |"]
        for check in report["checks"]:
            values = [_safe(check[k]) for k in ("relation", "derivative", "remainder")]
            values.append({True: "Yes", False: "No", None: "Unknown"}[check["member"]])
            lines.append("| " + " | ".join(values) + " |")
        lines.append("")
    counter = report["counterexample"]
    point = counter["point"] if counter else report["witness"]
    if point:
        coordinates = ", ".join(f"{_safe(k)} = {_safe(v)}" for k, v in point.items())
        lines += [("The counterexample has coordinates " if counter else "One real solution is ") + coordinates + ".", ""]
    if counter:
        lines += ["In table order, the directional derivatives at this point are "
                  + ", ".join(map(_safe, counter["values"])) + ".", ""]
    if report["diagnostics"]:
        lines += ["## Diagnostics", ""] + ["- " + _safe(d) for d in report["diagnostics"]] + [""]
    return "\n".join(lines)
