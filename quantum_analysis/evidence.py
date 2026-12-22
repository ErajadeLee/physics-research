# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Coordinate independent quantum checks without importing classical analysis."""
from __future__ import annotations

from copy import deepcopy

from physics_core import Model, ParameterPoint, attach_relations, source_digest
from physics_core.parameter_relations import parameter_relations
from physics_core.schema import check_keys

from . import __version__
from .anomalies import analyze_anomalies
from .currents import analyze_currents
from .discrete import analyze_discrete
from .rg_stability import analyze_rg_stability, engine


def _classical(snapshot, report):
    """Cross-check the field table, family and identities. Do not redo the physics."""
    if (not isinstance(report, dict) or report.get("task") != "protection"
            or report.get("status") != "complete" or not isinstance(report.get("relation_record"), dict)):
        raise ValueError("Provide a complete classical protection report with a relation record.")
    if Model.from_report(report).model_id != snapshot.model_id:
        raise ValueError("Classical evidence belongs to a different model.")
    cfg = report.get("configuration")
    if not isinstance(cfg, dict) or source_digest(cfg) != report.get("configuration_sha256"):
        raise ValueError("Classical configuration digest mismatch.")
    bindings = {k: v for k, v in cfg.items() if k not in ("relations", "independent_mode", "spectators")}
    point = ParameterPoint(snapshot, bindings)
    if point.basis_id != report.get("basis_id") or point.point_id != report.get("family_id"):
        raise ValueError("Incorrect basis or parameter family.")
    record = report["relation_record"]
    if (not report.get("relations_id") or record != parameter_relations(report)
            or report["real_symbols"] != cfg["real_symbols"] + cfg.get("spectators", [])
            or source_digest(record["relations"]) != source_digest(cfg.get("relations"))):
        raise ValueError("Classical relations disagree with the parameter family.")
    checks = report.get("checks")
    if (not isinstance(checks, list) or any(not isinstance(row, dict) for row in checks)
            or source_digest([row.get("relation") for row in checks]) != source_digest(record["relations"])):
        raise ValueError("Classical evidence is missing its per-relation checks.")
    verdict = report.get("verdict")
    if verdict not in ("protected", "partly_protected", "not_established", "identity", "undetermined"):
        raise ValueError("Invalid classical verdict.")
    meaningful = [row for row in checks if row.get("identity") is not True]
    if verdict == "protected" and (report.get("domain_status") != "witnessed" or not meaningful
                                  or any(row.get("protected") is not True for row in meaningful)):
        raise ValueError("Classical verdict has no consistent protection evidence.")
    return {"verdict": verdict, "model_id": snapshot.model_id, "source_sha256": source_digest(report),
            "relation_record": deepcopy(record), "checks": deepcopy(checks),
            "domain_status": report.get("domain_status"), "version": report.get("version"),
            "basis_id": point.basis_id, "family_id": point.point_id, "relations_id": record["relations_id"],
            "binding_verified": True, "physics_recomputed": False}


def _check_rg(snapshot, options, imported, system):
    if not isinstance(options, dict):
        raise ValueError("rg must be an object.")
    if options.get("model_id", snapshot.model_id) != snapshot.model_id:
        raise ValueError("The supplied flow belongs to another model.")
    options = {**options, "model_id": snapshot.model_id}
    if imported:
        options = attach_relations(options, imported["relation_record"])
    if system is not None:
        if (not isinstance(system, dict) or not isinstance(system.get("flow"), dict)
                or system["flow"].get("model_id") != snapshot.model_id):
            raise ValueError("Expected a generated system bound to the requested model.")
        if "structured_input" in system and Model.from_report(system).model_id != snapshot.model_id:
            raise ValueError("Generated system field table disagrees with requested model.")
        if imported and system["flow"].get("family_id") != imported["family_id"]:
            raise ValueError("Generated flow must refer to the same parameter family as the classical report.")
        options = engine().attach_system(options, system)
    result = analyze_rg_stability(options)
    if result["model_id"] != snapshot.model_id:
        raise ValueError("RG engine returned an incompatible model identifier.")
    if imported and result["relations_id"] != imported["relations_id"]:
        raise ValueError("RG and classical relations are different.")
    result["scope"]["beta_source"] = "generated" if system is not None else "supplied"
    result["system_id"] = system.get("system_id") if system is not None else None
    return result


def _residues(discrete):
    """Keep a bounded view of the independent checks, prioritizing counterexamples."""
    rows = []
    for status in ("failed", "partial", "passed"):
        for name, result in discrete.items():
            for check in result["checks"]:
                if check["status"] != status:
                    continue
                rows.append({"factor": name, "role": result["role"],
                             **{k: check[k] for k in ("kind", "factors", "status", "numerator",
                                                      "modulus", "value", "phase_turns")}})
                if len(rows) == 12:
                    return rows
    return rows


def analyze_evidence(model, config, *, classical=None, system=None):
    """Collect results for one model. A complete audit can contain failed tests."""
    check_keys(config, {"currents", "rg", "discrete", "max_weights", "max_operations"}, "Evidence")
    snapshot = Model.from_document(model)
    max_weights = config.get("max_weights", 20_000)
    max_operations = config.get("max_operations", 2_000_000)
    if any(type(x) is not int or x <= 0 for x in (max_weights, max_operations)):
        raise ValueError("Use positive integer evidence budgets.")
    factors = config.get("discrete", [])
    if (not isinstance(factors, list) or any(not isinstance(f, str) or not f for f in factors)
            or len(set(factors)) != len(factors)):
        raise ValueError("discrete must list distinct cyclic factor identifiers.")
    imported = _classical(snapshot, classical) if classical is not None else None
    anomalies = analyze_anomalies(snapshot, max_weights=max_weights)
    parts = [("anomalies", anomalies)]
    currents, current_status = None, "not_requested"
    if "currents" in config:
        currents = analyze_currents(snapshot, config["currents"], max_weights=max_weights,
                                   max_operations=max_operations)
        parts.append(("currents", currents))
        selected = currents.get("selected", currents)
        current_status = (selected["status"] if selected else
                          ("no_direction" if currents.get("complete") else "partial"))
    discrete = {}
    for key in factors:
        discrete[key] = analyze_discrete(snapshot, key, max_weights=max_weights)
        parts.append((key, discrete[key]))
    rg, rg_status = None, "not_requested"
    diagnostics = []
    if "rg" in config or system is not None:
        try:
            rg = _check_rg(snapshot, config.get("rg", {}), imported, system)
        except ImportError as error:
            rg_status = "unavailable"
            diagnostics.append(str(error))
        else:
            rg_status = rg["status"]
            parts.append(("rg", rg))
    for label, part in parts:
        diagnostics.extend(f"{label}: {msg}" for msg in part.get("diagnostics", []))
    complete = (all(part.get("complete") for _, part in parts)
                and rg_status != "unavailable"
                and (not imported or imported["verdict"] != "undetermined"))
    return {
        "version": __version__, "task": "evidence", "status": "complete" if complete else "partial",
        "complete": complete, "source_model_sha256": snapshot.source_model_sha256,
        "model_id": snapshot.model_id, "structured_input": snapshot.to_document(),
        "configuration": deepcopy(config), "configuration_sha256": source_digest(config),
        "anomaly_status": anomalies["status"], "current_status": current_status,
        "classical_status": imported["verdict"] if imported else "not_requested",
        "discrete_status": {k: v["status"] for k, v in discrete.items()}, "rg_status": rg_status,
        "discrete_channel_count": sum(len(v["checks"]) for v in discrete.values()),
        "discrete_residues": _residues(discrete),
        "anomalies": anomalies, "currents": currents, "discrete": discrete,
        "classical": imported, "rg": rg, "diagnostics": diagnostics,
        "radiative_stability": {"all_orders": "not_established",
                                "fixed_order_invariant": rg["invariant"] if rg else None,
                                "loop_order": rg["loop_order"] if rg else None,
                                "current_identified_with_protecting_generator": False},
        "scope": {
            "completion": "Only tasks requested. A completed negative result is a completed calculation.",
            "currents": "Checked independently. Gauge consistency alone says nothing about a protecting current.",
            "discrete": "Individual cyclic factors only. No joint or noncyclic classification.",
            "classical": "Input identity and consistency only. Upstream physical claims are not re-derived.",
            "rg": "Fixed supplied or generated vector field. No finite corrections or threshold matching.",
        },
    }


def evidence_markdown(report):
    """Summarize separate verdicts without promoting them to a combined physics claim."""
    rows = ["# Quantum consistency and renormalization group evidence", "",
            f"Model ID `{report['model_id']}`", "",
            "Completion records whether the requested calculations returned results. "
            "A completed test can yield a counterexample.", "",
            "| Check | Result |", "| --- | --- |",
            f"| Calculation status | {report['status']} |",
            f"| Continuous gauge anomalies and related checks | {report['anomaly_status']} |",
            f"| Specified or selected global current | {report['current_status']} |",
            f"| Evidence for classical protection | {report['classical_status']} |",
            f"| RG invariance at the specified loop order | {report['rg_status']} |",
            "| Radiative protection to all orders | Not established |"]
    for key, value in report["discrete_status"].items():
        rows.append(f"| Independent cyclic factor {key} | {value} |")
    residues = report.get("discrete_residues", [])
    if residues:
        rows += ["", "## Independent cyclic checks", "",
                 "| Role | Channel | Residue | Phase in turns | Result |",
                 "| --- | --- | --- | --- | --- |"]
        for check in residues:
            channel = f"{check['kind']} ({', '.join(check['factors'])})"
            residue = f"{check['value']} mod {check['modulus']}" if check["value"] is not None else "unknown"
            rows.append(f"| {check['role']} | {channel} | {residue} | "
                        f"{check['phase_turns'] or 'unknown'} | {check['status']} |")
        count = report["discrete_channel_count"]
        if len(residues) < count:
            rows += ["", f"Showing {len(residues)} of {count} channels. See the JSON for all checks."]
        rows += ["", "A nonzero residue remains a failed check even when coverage is partial. "
                 "For a global symmetry it can obstruct gauging that symmetry. "
                 "Individual checks do not cover joint discrete backgrounds."]
    rg = report["rg"]
    if rg:
        rows.extend(["", f"The supplied RG flow has loop order {rg['loop_order']}. "
                     f"The recorded reason for the verdict is `{rg['reason']}`."])
        if rg["counterexample"]:
            rows.append("A derivative is nonzero at a real point satisfying all constraints. "
                        "See `rg.counterexample` in the JSON report.")
    rows += ["", "The gauge anomaly and global current checks are independent. The tested current need not "
             "coincide with the generator of classical protection. The RG evidence does not cover other "
             "loop orders, finite quantum corrections or threshold matching."]
    if report["diagnostics"]:
        rows += ["", "## Diagnostics", ""] + ["- " + str(item).replace("\n", " ") for item in report["diagnostics"]]
    return "\n".join(rows)+"\n"
