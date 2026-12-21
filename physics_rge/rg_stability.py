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
        "invariant_ideal": "已确认给定 RG 流保持全部关系。",
        "nonzero_derivative_on_real_locus": "已找到满足全部关系且至少一项方向导数非零的实点。",
        "no_real_parameters": "这些关系没有共同实解，稳定性不适用。",
        "real_existence_unknown": "实解存在性未确定，暂不作物理稳定性判断。",
        "no_real_counterexample_certified": "普通理想未封闭，尚无实点反例。关系是否保持仍未确定。",
        "missing_beta": "缺少所需的 β 函数，未将其设为零。",
        "calculation_incomplete": "计算未完成，无法判定关系是否保持。",
    }[report["reason"]]
    lines = ["# 参数关系的 RG 稳定性", "", f"**{verdict}**", "",
             f"输入将 β 函数标为 {report['loop_order']} 圈。"
             "检验固定基底和有效理论，只覆盖给定的多项式流。未检验更高阶修正或阈值匹配。", ""]
    if report["configuration"].get("reference"):
        lines += ["输入方程的来源为 " + _safe(report["configuration"]["reference"]) + "。", ""]
    for field, label in (("scheme", "重整化方案"), ("normalization", "归一化"),
                         ("model_id", "模型标识"), ("family_id", "参数族标识"),
                         ("relations_id", "参数关系标识")):
        if report.get(field):
            lines += [f"{label}为 {_safe(report[field])}。", ""]
    if report["missing_beta"]:
        lines += ["需要补充 β 函数的参数为 " + "、".join(map(_safe, report["missing_beta"])) + "。", ""]
    if report["checks"]:
        lines += ["| 置零的多项式 | RG 方向导数 | 正规余式 | 属于理想 |",
                  "| --- | --- | --- | --- |"]
        for check in report["checks"]:
            values = [_safe(check[k]) for k in ("relation", "derivative", "remainder")]
            values.append({True: "是", False: "否", None: "未定"}[check["member"]])
            lines.append("| " + " | ".join(values) + " |")
        lines.append("")
    counter = report["counterexample"]
    point = counter["point"] if counter else report["witness"]
    if point:
        coordinates = "，".join(f"{_safe(k)} = {_safe(v)}" for k, v in point.items())
        lines += [("反例点为 " if counter else "一个实解为 ") + coordinates + "。", ""]
    if counter:
        lines += ["依照上表顺序，该点的方向导数为 " + "，".join(map(_safe, counter["values"])) + "。", ""]
    if report["diagnostics"]:
        lines += ["## 诊断", ""] + ["- " + _safe(d) for d in report["diagnostics"]] + [""]
    return "\n".join(lines)
