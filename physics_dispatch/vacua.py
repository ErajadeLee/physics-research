# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""One canonical action, separate tree and fixed-order vacuum evidence."""
from functools import lru_cache
import json
import math

import physics_core as core
import model_analysis as ma
import quantum_analysis as qa


@lru_cache(maxsize=4)
def _compiled(model, binding, backend, versions):
    # A caller must opt into in-process reuse. Return only immutable bytes.
    action = ma.AnalysisSession(json.loads(model)).export_rge(json.loads(binding))
    if action["status"] != "complete":
        raise _Incomplete(action)
    return json.dumps(action, allow_nan=False, ensure_ascii=False).encode("utf-8")


class _Incomplete(Exception):
    pass


def clear_action_cache():
    _compiled.cache_clear()


def _export(d):
    if not d.get("cache"):
        return ma.AnalysisSession(d["model"]).export_rge(d["binding"])
    # Preserve insertion order of user mappings in case an operator basis uses it.
    try:
        return json.loads(_compiled(json.dumps(d["model"]), json.dumps(d["binding"]),
                                    core.native.backend_status()["mode"],
                                    (ma.__version__, core.__version__)))
    except _Incomplete as exc:
        return exc.args[0]


def _row(p):
    if p is None:
        return None
    return {k:p[k] for k in (
        "background","potential","tree","loop_real","loop_imag","stable","stationary",
        "curvature_eigenvalues","tachyonic","parity","parity_witness","zero_modes",
        "gauge_orbit_dimension","unbroken_gauge_dimension","non_gauge_zero_modes",
        "delta_real_from_first","projected_gradient","boundary") if k in p}


def _brief(r):
    return dict(status=r["status"], best=_row(r["best"]), diagnostics=r["diagnostics"],
                scope=r["scope"], **({"scale":r["scale"], "varied_indices":r["varied_indices"],
                "real_part_only":_row(r["best_real"]) if r["best"] is None else None,
                "probes":r["probes"]} if "scale" in r else {}))


def _precision(first, second):
    # Raw components, no sign or gauge alignment. Degeneracy can give an
    # inconclusive comparison even for identical stationary energy.
    a,b = first["best"],second["best"]
    check = dict(tol=first["tol"], tighter_tol=second["tol"], agreed=None)
    if a is None or b is None:
        return check
    dx = max(abs(x-y) for x,y in zip(a["background"],b["background"],strict=True))
    s = first["field_scale"]
    dv = abs(a["delta_real_from_first"]-b["delta_real_from_first"])
    rel = min(1e-4, max(1e-7,10*first["tol"]))
    energy_limit = rel*max(abs(a["delta_real_from_first"]),abs(b["delta_real_from_first"]),1e-9*s**4)
    check.update(max_coordinate_difference=dx,energy_difference=dv,
                 coordinate_limit=rel*s,energy_limit=energy_limit,
                 agreed=dx<=rel*s and dv<=energy_limit)
    return check


def analyze(plan, d, log):
    from .execution import _summary
    task = plan["task"]
    a = log.record("model.export_rge",_export(d))
    if a["status"] != "complete":
        return "partial", _summary(a), ["Resolve incomplete component export before the vacuum calculation."]
    cfg = d["config"]
    shared = dict(model_id=a["model_id"], action_id=a["action_id"], family_id=a["family_id"],
                  fields=a["components"]["fields"])
    def stage(label, func, opts):
        result = func(a,opts)
        if any(result[k] != shared[k] for k in ("model_id","action_id")):
            raise ValueError("A vacuum calculation changed the canonical action.")
        return log.record(label,result)
    if task != "vacuum-study":
        if task=="component-vacuum":
            fn = ma.analyze_component_vacuum
        elif task=="radiative-vacuum":
            fn = qa.analyze_radiative_vacuum
        else:
            fn = core.background_spectrum
        r = stage(plan["steps"][-1],fn,cfg)
        s = _brief(r) if "best" in r else _summary(r)
        return r["status"], {**shared,**s}, ["Inspect signed curvatures and the stated scope."]

    tree_cfg = {k:v for k,v in cfg.items() if k not in ("scale","field_scale")}
    tree = stage("model.component_vacuum",ma.analyze_component_vacuum,tree_cfg)
    x = tree["best"]
    start = x["background"] if x is not None else cfg["starts"][0]
    spec = stage("core.background_spectrum",core.background_spectrum,
                 dict(parameters=cfg["parameters"],gauge=cfg["gauge"],background=start))
    if x is not None and (not math.isclose(spec["potential"],x["potential"],abs_tol=1e-10)
            or not all(math.isclose(p,q,rel_tol=1e-10,abs_tol=1e-8)
                       for p,q in zip(spec["scalar_m2"],x["scalar_m2"],strict=True))):
        raise ArithmeticError("Tree and spectrum disagree on the same background.")
    loop_cfg = {k:v for k,v in cfg.items() if k!="parity"}
    # Keep every supplied seed. A shared reference is used for energy differences.
    loop = stage("quantum.radiative_vacuum",qa.analyze_radiative_vacuum,loop_cfg)
    summary = dict(**shared, tree=_brief(tree), loop=_brief(loop),
                   spectrum_reference="tree_candidate" if x is not None else "first_seed",
                   modes={k:len(spec[k+"_m2"]) for k in ("scalar","weyl","vector")},
                   scope=plan["scope"], global_certified=False, loop_parity="not_established")
    ok = tree["status"]==loop["status"]=="complete"
    tips = []
    if "quantum.refined" in plan["steps"]:
        refined = stage("quantum.refined",qa.analyze_radiative_vacuum,
                        dict(loop_cfg,tol=loop["tol"]/10))
        check = _precision(loop,refined)
        summary.update(refined=_brief(refined),precision_check=check)
        if check["agreed"] is not True or refined["status"]!="complete":
            ok = False
            tips.append("Check convergence, equivalent minima and signed masses before interpreting shifts.")
    if x is not None and loop["best"] is not None:
        summary["coordinate_shift"]=[v-u for u,v in zip(x["background"],loop["best"]["background"],strict=True)]
    if "check_scale" in d:
        if d["check_scale"]==cfg["scale"]:
            raise ValueError("Comparison requires a different scale.")
        comparison = stage("quantum.fixed_input_scale",qa.analyze_radiative_vacuum,
                           dict(loop_cfg,scale=d["check_scale"]))
        summary.update(fixed_input_scale=_brief(comparison),running_applied=False)
        ok &= comparison["status"]=="complete"
        tips.append("Compare fixed inputs only. Use a consistent RG system for an evolved point.")
    if not ok:
        tips.append("Use the stage verdicts separately. Exclude tachyonic endpoints from a real energy ranking.")
    tips.append("Test extra directions and other seeds before drawing a global conclusion.")
    return "complete" if ok else "partial",summary,tips
