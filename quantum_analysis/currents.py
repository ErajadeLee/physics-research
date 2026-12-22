# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Linear combinations of explicit multiplet rephasings, with exact charges."""
from fractions import Fraction

from physics_core.lie import ResourceLimit
from physics_core.model import Model
from physics_core.schema import check_keys

from . import __version__
from .anomalies import _dot, _select, mixed_rephasing_anomalies


def _target(fields, factors):
    if not isinstance(factors, list) or not factors:
        raise ValueError("target must be a nonempty array of fields, with ~ for conjugates.")
    entries = dict.fromkeys(fields, 0)
    for factor in factors:
        if not isinstance(factor, str) or factor.removeprefix("~") not in entries:
            raise ValueError(f"Unknown target factor {factor!r}.")
        entries[factor.removeprefix("~")] += -1 if factor.startswith("~") else 1
    return tuple(entries.values())


def _kind(current):
    if not current["complete"]:
        return "partial"
    if current["status"] == "passed":
        return "all_tested"
    if any(c["kind"] != "gravity2_X" and c["value"] != "0" for c in current["checks"]):
        return "charged_only"
    return "gauge_only"


def analyze_currents(document, config, *, max_weights=20000, max_operations=2_000_000):
    """Evaluate an explicit current or search the span for a charged target.

    Single input: {"charges": {field_id: charge}}.
    Span input: {"currents": [{"id": ..., "charges": {...}}, ...], "target": [...]}.
    'complete' refers to the requested mixed-current search, not gauge consistency.
    """
    if any(type(n) is not int or n < 1 for n in (max_operations, max_weights)):
        raise ValueError("Current search budgets must be positive integers.")
    check_keys(config, {"charges", "currents", "target"}, "Current input")
    snapshot = document if isinstance(document, Model) else Model.from_document(document)
    if "charges" in config:
        check_keys(config, {"charges"}, "Single current input")
        return mixed_rephasing_anomalies(snapshot, config["charges"], max_weights=max_weights)
    candidates = config.get("currents")
    if not isinstance(candidates, list) or not candidates:
        raise ValueError("Supply charges or a nonempty list of currents and a target.")
    fields = [f["id"] for f in snapshot.to_document()["fields"]]
    target = _target(fields, config.get("target"))
    ids, inputs = [], []
    for item in candidates:
        check_keys(item, {"id", "charges"}, "Current candidate")
        name = item.get("id")
        if not isinstance(name, str) or not name.isidentifier() or name in ids:
            raise ValueError("Each current ID must be a unique identifier.")
        ids.append(name)
        inputs.append(item.get("charges"))
    result = {
        "version": __version__, "task": "currents", "model_id": snapshot.model_id,
        "source_model_sha256": snapshot.source_model_sha256, "status": "partial",
        "complete": False, "target": config["target"], "field_order": fields,
        "scope": {
            "dimension": 4, "classical_symmetry": "not_tested", "discrete_anomalies": "not_tested",
            "tested": "One insertion of X with two continuous gauge currents or gravity.",
            "selection": "A target-charging direction in the rational span of the supplied currents. "
                         "Prefer vanishing gauge and gravitational channels, then gauge channels alone. "
                         "A fallback direction can have nonzero mixed gauge anomalies.",
        },
        "candidates": {}, "selected": None, "diagnostics": [],
    }
    if len(ids)*(len(ids)+len(fields)) > max_operations:
        result["diagnostics"].append("Candidate matrix exceeds max_operations.")
        return result
    vectors = []
    for name, charges in zip(ids, inputs):
        report = mixed_rephasing_anomalies(snapshot, charges, max_weights=max_weights)
        result["candidates"][name] = report
        result["diagnostics"].extend(f"{name}: {msg}" for msg in report["diagnostics"])
        vectors.append(tuple(Fraction(report["charges"].get(f, "0")) for f in fields))
    try:
        choice = _select(vectors, target, list(result["candidates"].values()), max_operations)
    except ResourceLimit as exc:
        result["diagnostics"].append(str(exc))
        return result
    if choice is not None:
        vector, coeff = choice
        orientation = 1 if _dot(target, vector) > 0 else -1
        vector = tuple(orientation*x for x in vector)
        coeff = tuple(orientation*x for x in coeff)
        if any(_dot(coeff, col) != value for col, value in zip(zip(*vectors), vector)):
            raise ArithmeticError("Current reconstruction in the supplied span failed.")
        selected = mixed_rephasing_anomalies(snapshot, dict(zip(fields, vector)), max_weights=max_weights)
        selected.update(kind=_kind(selected), coefficients={k: str(v) for k, v in zip(ids, coeff)},
                        target_charge=str(_dot(target, vector)))
        result["selected"] = selected
    result["complete"] = not result["diagnostics"]
    result["status"] = "complete" if result["complete"] else "partial"
    return result
