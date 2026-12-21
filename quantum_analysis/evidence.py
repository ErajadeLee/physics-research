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
    rows = ["# 量子一致性与重整化群证据", "",
            f"模型标识为 `{report['model_id']}`。", "",
            "完成状态只反映申请的计算是否得到结果。有反例的检验也可以完成。", "",
            "| 检查项 | 结果 |", "| --- | --- |",
            f"| 任务完成状态 | {report['status']} |",
            f"| 连续规范反常及相关检验 | {report['anomaly_status']} |",
            f"| 指定或选出的全局流 | {report['current_status']} |",
            f"| 经典保护证据 | {report['classical_status']} |",
            f"| 指定圈阶的 RG 保持性 | {report['rg_status']} |",
            "| 全阶辐射保护 | 未确立 |"]
    for key, value in report["discrete_status"].items():
        rows.append(f"| 独立循环因子 {key} | {value} |")
    rg = report["rg"]
    if rg:
        rows.extend(["", f"给定流的圈阶标签为 {rg['loop_order']}。判定依据为 {rg['reason']}。"])
        if rg["counterexample"]:
            rows.append("已在实约束集上找到导数非零的反例，见 JSON 中的 rg.counterexample。")
    rows += ["", "规范反常与全局流检验相互独立。程序未将所测流自动等同于经典保护生成元。"
             "给定阶的 RG 证据不覆盖其他圈阶、有限量子修正或阈值匹配。"]
    if report["diagnostics"]:
        rows += ["", "## 诊断", ""] + ["- " + str(item).replace("\n", " ") for item in report["diagnostics"]]
    return "\n".join(rows)+"\n"
