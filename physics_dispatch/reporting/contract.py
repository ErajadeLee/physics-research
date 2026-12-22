# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""User-owned authorization and coverage for an individual research session."""
from copy import deepcopy
import json

from physics_core import Model, source_digest
from ..api import _TASKS, _check_json, _load, _prepare


# Units here are calls, not individual solver stages. Time is checked between calls.
BUDGET = {"max_runs": (12, 64), "max_controls": (4, 32), "max_notes": (24, 100),
          "max_seconds": (600, 86400)}
SCOPE_MODES = ("strict", "exploratory")

# Only these knobs can be varied in a comparison. In particular, a new config
# cannot silently redefine beta functions, a matching map, an action or a basis.
_FLOW = "initial mu_start mu_end samples scales max_abs rtol atol"
_VACUUM = "parameters gauge starts bounds tol"
CONTROL_FIELDS = {
    "running": _FLOW, "evolve": _FLOW, "events": _FLOW, "ma-parity": _FLOW,
    "thresholds": "initial", "gauge": "couplings abelian_basis",
    "inert-vacuum": "m1sq m2sq lambda1 lambda2 lambda3 lambda4 lambda5",
    "vacuum-stability": "parameters point", "background-spectrum": "parameters gauge background",
    "component-vacuum": _VACUUM, "radiative-vacuum": _VACUUM + " scale",
    "vacuum-study": _VACUUM + " scale", "coleman-weinberg": "mu",
    "evidence": "currents", "spectrum": "parameters",
}


def task_scope(task):
    return "model" if "model" in _TASKS[task]["required"] or task == "ma-parity" else "independent"


def control_fields(task):
    root = "running" if task == "ma-parity" else "config"
    fields = [root + "." + key for key in CONTROL_FIELDS.get(task, "").split()]
    return fields + {"ma-parity": ["cw", "refine"], "vacuum-study": ["precision"]}.get(task, [])


def _check_control(task, base, bound):
    allowed = control_fields(task)
    changed = []
    for key, value in bound.items():
        if key in ("config", "running"):
            previous = base.get(key, {})
            if not isinstance(value, dict):
                raise ValueError("A control configuration must be an object.")
            for name in previous.keys() | value.keys():
                if name not in previous or name not in value or source_digest(previous[name]) != source_digest(value[name]):
                    changed.append(key + "." + name)
        elif key not in base or source_digest(base[key]) != source_digest(value):
            changed.append(key)
    if not changed or any(name not in allowed for name in changed):
        raise ValueError("A control must vary permitted fields only. See control_fields in the research plan.")


QUESTIONS = {
    "inspect": ("场表与量子数", "Field content and quantum numbers"),
    "lagrangian": ("允许的经典相互作用", "Allowed classical interactions"),
    "anomalies": ("规范反常是否抵消？", "Do gauge anomalies cancel?"),
    "evidence": ("原规范群与候选流分别满足哪些条件？", "Gauge and candidate current tests"),
    "gauge": ("规范耦合的一圈 β 函数", "One-loop gauge beta functions"),
    "parameter-count": ("独立参数个数与界", "Independent parameters and bounds"),
    "break": ("破缺后的残余对称性", "Residual symmetry of the background"),
    "spectrum": ("驻点条件与质量谱", "Stationarity and mass spectra"),
    "chains": ("高低能表示与破缺链", "Representation branching and symmetry-breaking chains"),
    "classify-cp": ("作用量与真空的 CP 性质", "CP properties of the action and vacuum"),
    "protection": ("参数关系是否受经典对称性保护？", "Classical protection of parameter relations"),
    "spurions": ("破缺参数的最低允许次数", "Lowest allowed spurion order"),
    "vacuum-stability": ("势能下界与树级真空", "Boundedness and tree-level vacua"),
    "export-rge": ("正则分量作用量", "Canonical component action"),
    "matter": ("一圈物质演化与算符闭合性", "One-loop matter flow and operator closure"),
    "running": ("参数轨迹与可达尺度", "Running parameters and scales reached"),
    "background-spectrum": ("给定背景的曲率与谱", "Curvature and spectra at a fixed background"),
    "component-vacuum": ("多标量树级候选与曲率", "Tree-level scalar candidates and curvature"),
    "radiative-vacuum": ("指定方向的一圈局部稳定性", "Local one-loop stability along selected directions"),
    "vacuum-study": ("树级与固定尺度一圈真空", "Tree-level and fixed-scale one-loop vacua"),
    "ma-parity": ("Ma 模型的跑动与暗宇称", "Running and dark parity in the Ma family"),
    "inert-vacuum": ("双重态树级真空与宇称", "Tree-level doublet vacuum and parity"),
    "coleman-weinberg": ("固定背景一圈势差", "One-loop differences at fixed backgrounds"),
    "ungauged": ("无规范耦合的一圈方程", "Ungauged one-loop equations"),
    "evolve": ("给定方程的演化", "Evolution of the supplied flow"),
    "events": ("过零事件与可达尺度", "Zero crossings and scales reached"),
    "rg-stability": ("指定参数关系的 RG 稳定性", "RG invariance of the specified relations"),
    "thresholds": ("指定阈值与匹配映射", "Explicit threshold matching"),
    "contract": ("张量缩并", "Tensor contraction"),
    "real-solve": ("实多项式解", "Real polynomial solutions"),
    "orthant2": ("非负正交域的极小值", "Minimum on the nonnegative orthant"),
    "quadratic-box": ("有界区域的二次型", "Quadratic on a box"),
    "differential": ("方向导数与参数关系", "Directional derivatives and parameter relations"),
}


def check_data(data):
    _check_json(data)
    if len(json.dumps(data, ensure_ascii=False, allow_nan=False).encode("utf-8")) > 2_000_000:
        raise ValueError("Report arguments must fit in 2 MB.")
    # MCP and agent arguments must be self-contained, even for nested IR models.
    def check_inline(obj):
        if isinstance(obj, dict):
            if "data_file" in obj:
                raise ValueError("Use inline field tables without external catalog paths.")
            for value in obj.values():
                check_inline(value)
        elif isinstance(obj, list):
            for value in obj:
                check_inline(value)
    check_inline(data)


def bounded_string(value, field, limit=1200):
    if not isinstance(value, str) or not value.strip() or len(value) > limit:
        raise ValueError(f"{field} must be nonempty text of at most {limit} characters.")
    return value.strip()


def _scope(model):
    """Minimal field-only obligations and conditional branches to consider."""
    fields = model["fields"]
    gauged = any(g.get("role", "gauge") == "gauge" and g["kind"] in ("lie", "u1")
                 for g in model.get("groups", ()))
    required = ["inspect", "lagrangian"]
    suggestions = []
    if gauged:
        if any(f["statistics"] == "fermion" for f in fields):
            required.append("anomalies")
        required.append("gauge")
    if any(f["lorentz"] == ["0", "0"] for f in fields):
        suggestions.extend(["spectrum", "vacuum-stability", "vacuum-study"])
    if any(f.get("flavours", 1) > 1 for f in fields):
        suggestions.extend(["parameter-count", "classify-cp"])
    if any(g["kind"] == "cyclic" for g in model.get("groups", ())):
        suggestions.append("evidence")
    return required, suggestions


def make_contract(model, *, tasks=None, objective="Model consistency and structure",
                  inputs=None, budget=None, required_controls=None, require_interpretation=False,
                  scope_mode="strict"):
    """Freeze the requested coverage and any explicitly supplied task settings."""
    check_data([model, tasks, objective, inputs, budget, required_controls])
    if not isinstance(model, dict) or not model:
        raise ValueError("Supply the model field table as an object.")
    if type(require_interpretation) is not bool:
        raise ValueError("require_interpretation must be a boolean.")
    if scope_mode not in SCOPE_MODES:
        raise ValueError("scope_mode must be strict or exploratory.")
    field_table = Model.from_document(model)
    objective = bounded_string(objective, "objective")
    inputs = {} if inputs is None else deepcopy(inputs)
    budget = {} if budget is None else budget
    if not isinstance(budget, dict) or set(budget) - BUDGET.keys():
        raise ValueError("Unknown research budget.")
    limits = {}
    for key, (default, maximum) in BUDGET.items():
        value = budget.get(key, default)
        low = 0 if key in ("max_controls", "max_notes") else 1
        if type(value) is not int or not low <= value <= maximum:
            raise ValueError(f"{key} must be an integer in [{low}, {maximum}].")
        limits[key] = value
    if not isinstance(inputs, dict) or set(inputs) - QUESTIONS.keys():
        raise ValueError("Supply inputs keyed by catalog task.")
    normalized = field_table.to_document()
    default, possible = _scope(normalized)
    if tasks is None:
        factors = [g["id"] for g in normalized["groups"] if g["kind"] == "cyclic" and g["role"] == "gauge"]
        if factors and any(f["statistics"] == "fermion" for f in normalized["fields"]):
            inputs.setdefault("evidence", {"config": {"discrete": factors}})
        tasks = list(dict.fromkeys(default + list(inputs)))
    if (not isinstance(tasks, list) or not tasks or
            any(not isinstance(k, str) or k not in QUESTIONS for k in tasks) or
            len(set(tasks)) != len(tasks)):
        raise ValueError("Use a nonempty list of distinct catalog tasks.")
    if scope_mode == "strict" and set(inputs) - set(tasks):
        raise ValueError("Inputs outside strict scope: " + ", ".join(sorted(set(inputs) - set(tasks))))
    controls = [] if required_controls is None else required_controls
    if (not isinstance(controls, list) or
            any(t not in tasks or not control_fields(t) for t in controls) or len(controls) != len(set(controls))):
        raise ValueError("Require controls only for distinct required tasks with adjustable inputs.")
    contract = dict(model=deepcopy(model), model_id=field_table.model_id, tasks=tasks[:], scope_mode=scope_mode,
                    required_controls=controls[:], require_interpretation=require_interpretation,
                    objective=objective, inputs=inputs, budget=limits,
                    suggested=[t for t in dict.fromkeys(possible + list(inputs)) if t not in tasks])
    for task in dict.fromkeys(tasks + list(inputs)):
        prepare(contract, task)
    return dict(contract, contract_id=source_digest(contract))


def prepare(contract, task, params=None, *, control=False):
    """Bind a task to its authorized baseline. Inputs for comparisons are explicit overrides."""
    if not isinstance(task, str) or task not in QUESTIONS:
        raise ValueError("Unknown research task.")
    if contract.get("scope_mode") == "strict":
        if task not in contract["tasks"]:
            raise ValueError(f"Task {task} is outside strict scope. Start a new contract to change tasks.")
        if control and task not in contract["required_controls"]:
            raise ValueError(f"Control for {task} is outside strict scope. Check required_controls.")
    return _bind(contract, task, params, control=control)


def _bind(contract, task, params=None, *, control=False):
    """Describe input requirements, including suggestions that are not authorized to run."""
    args = contract["inputs"].get(task, {})
    base, original = _prepare(task, args)
    provided = {} if params is None else params
    if not isinstance(provided, dict) or "example" in provided:
        raise ValueError("Only the owner may select illustrative examples in contract inputs.")
    if "model" in _TASKS[task]["required"]:
        base.setdefault("model", contract["model"])
    elif task == "ma-parity":
        if Model(_load("model_analysis/ma_symmetry_fields")).model_id != contract["model_id"]:
            raise ValueError("ma-parity requires its exact field table.")
    elif task not in contract["inputs"] and task not in contract["tasks"]:
        raise ValueError("A model-independent calculation requires an explicit research scope.")
    bound = dict(base, **provided)
    if not control and source_digest(bound) != source_digest(base):
        raise ValueError("Baseline inputs are fixed. Declare a control or supply inputs in a new contract.")
    if control:
        _check_control(task, base, bound)
    data, plan = _prepare(task, bound)
    if "model" in data and Model.from_document(data["model"]).model_id != contract["model_id"]:
        raise ValueError("The field table does not match the research contract.")
    for prior in (data.get("system"), data.get("classical"), data.get("config"),
                  data.get("system", {}).get("flow")):
        if isinstance(prior, dict) and prior.get("model_id") not in (None, contract["model_id"]):
            raise ValueError("An upstream model does not match the contract.")
    if not control:
        plan["example"] = original["example"]
    return data, plan
