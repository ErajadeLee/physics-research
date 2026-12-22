# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Fixed handlers for offline dispatch, with a receipt for each computed result."""
from copy import deepcopy
import json
import physics_core as core
import model_analysis as ma
import quantum_analysis as qa
import physics_rge as rg

from . import __version__
from .api import _TASKS, _COMPONENT_TASKS


def _direct(task,d):
    cfg=d.get("config",{})
    if task=="quadratic-box":
        return core.quadratic_box(cfg)
    if task=="thresholds":
        return rg.evolve_thresholds(cfg)
    if task=="inspect":
        return core.Model.from_document(d["model"]).to_report()
    if task in ("real-solve","contract","differential"):
        return getattr(core,_TASKS[task]["steps"][0].split(".")[1])(cfg)
    if task=="orthant2":
        return core.minimize_orthant2(**cfg)
    if task=="inert-vacuum":
        return ma.analyze_inert_vacuum(cfg)
    if task=="coleman-weinberg":
        return qa.analyze_cw(cfg)
    if task=="anomalies":
        return qa.analyze_anomalies(core.Model.from_document(d["model"]))
    if task=="evidence":
        return qa.analyze_evidence(d["model"],cfg,classical=d.get("classical"),system=d.get("system"))
    if task=="gauge":
        return rg.generate_gauge(d["model"],cfg)
    if task=="ungauged":
        return rg.generate_matter(cfg)
    if task in ("events","evolve","rg-stability"):
        if "system" in d:
            cfg=rg.attach_system(cfg,d["system"])
        fn={"events":"locate_events","evolve":"evolve","rg-stability":"analyze_rg_stability"}[task]
        return getattr(rg,fn)(cfg)
    session=ma.AnalysisSession(d["model"])
    if task=="lagrangian":
        return session.lagrangian()
    if task=="chains":
        return session.chains(d["ir"],cfg)
    if task=="spectrum":
        return session.spectrum(d["breaking"],cfg)
    method=_TASKS[task]["steps"][0].split(".")[1]
    return getattr(session,method)(cfg)


def _summary(r):
    keep=("version","task","status","reason","model_id","basis_id","family_id","system_id","action_id",
          "diagnostics","projection","verdict","final","invariant","checks","phase","parity","minimum",
          "bounded_from_below","global_minimum","coefficients","anomaly_status","current_status","rg_status",
          "classical_status","solutions","result","comparison","minima","point_check","degree","parameter_count",
          "complete","counterexample","abelian","quartic_status","vacuum_energy_derivative","real_status",
          "best","certificate","flat_dimension","scope","scale","varied_indices","global_certified",
          "background","potential","gradient","scalar_m2","weyl_m2","vector_m2","direction")
    summary={k:r[k] for k in keep if k in r}
    if "matches" in r and r.get("task")=="thresholds":
        summary["matches"]=[{k:row[k] for k in ("mu","source","target")} for row in r["matches"]]
    if "beta" in r:
        summary["equation_count"]=len(r["beta"])
        if len(str(r["beta"]))<=12000:
            summary["beta"]=r["beta"]
    for k in ("local_terms","chains","events","points","trajectory","stationary_points","fields"):
        if isinstance(r.get(k),list):
            summary[k+"_count"]=len(r[k])
            if k in ("events","points","chains","local_terms"):
                summary[k]=[{a:b for a,b in p.items() if a not in ("spectrum","polynomial","values","components")}
                            for p in r[k][:12] if isinstance(p,dict)]
    if isinstance(r.get("evolution"),dict):
        summary["final"]=r["evolution"].get("final")
    if len(json.dumps(summary,ensure_ascii=False))>24000:
        summary={k:v for k,v in summary.items() if len(str(v))<1800}
        summary["truncated"]=True
    # Older evidence stages have no residue view. Keep their original summary
    # reproducible when validating an archived receipt.
    if "discrete_residues" in r:
        summary.update({k:r[k] for k in ("discrete_status","discrete_channel_count","discrete_residues")})
    if not summary or len(summary)<=3:
        summary["available_fields"]=sorted(r)
    return summary


class Recorder:
    def __init__(self):
        self.trace=[]
        self.reports={}

    def record(self,label,data):
        if label in self.reports:
            raise ValueError("Duplicate stage.")
        digest=core.source_digest(data)
        self.trace.append({"stage":label,"status":data.get("status","complete"),"result_id":digest})
        self.reports[label]=data
        return data


def _run(plan,d,log):
    task=plan["task"]
    if task in _COMPONENT_TASKS:
        from .vacua import analyze
        return analyze(plan,d,log)
    if task=="ma-parity":
        from .parity import analyze
        return analyze(d,log)
    if task not in ("running","matter"):
        label=plan["steps"][-1]
        result=log.record(label,_direct(task,d))
        summary=_summary(result)
        if task=="inspect":
            summary["model"]=core.Model.from_document(d["model"]).to_document()
        return result.get("status","complete"),summary,(
            ["Inspect residuals and restore any missing operator before running."] if result.get("projection",{}).get("unmatched")
            else ["Request full detail for the underlying report."])
    if "binding" in d:
        a=log.record("model.export_rge",ma.AnalysisSession(d["model"]).export_rge(d["binding"]))
        if a["status"]!="complete":
            return "partial",_summary(a),["Resolve incomplete action export."]
        flow=log.record("rge.matter",rg.generate_matter(d.get("config") if task=="matter" else None,action=a))
    else:
        flow=log.record("rge.gauge",rg.generate_gauge(d["model"]))
    if flow["status"]!="complete":
        return "partial",_summary(flow),["Resolve the missing coordinate or coupling before evolving."]
    if task=="matter":
        return "complete",_summary(flow),["Pass full output reports['rge.matter'] as system to events, evolve or rg-stability."]
    cfg=rg.attach_system(d["config"],flow)
    result=log.record("rge.events" if "monitors" in cfg else "rge.evolve",
                      rg.locate_events(cfg) if "monitors" in cfg else rg.evolve(cfg))
    return result["status"],dict(_summary(result),system_id=flow["system_id"]),[]


def execute(plan,inputs,detail):
    log=Recorder()
    versions={m.__name__:m.__version__ for m in (core,ma,qa,rg)}
    try:
        status,summary,next_steps=_run(plan,inputs,log)
    except (ValueError,TypeError,ArithmeticError,KeyError,ImportError,core.ResourceLimit) as exc:
        status="error"
        summary=dict(error=type(exc).__name__,message=str(exc))
        next_steps=["Correct the inputs or missing dependency before retrying. Do not infer a negative physics result."]
    out={**plan,"status":status,"versions":versions,"dispatcher_version":__version__,
         "trace":log.trace,"summary":summary,"next_steps":next_steps}
    out["receipt_id"]=core.source_digest(out)
    if detail=="full":
        out.update(inputs=deepcopy(inputs),reports=log.reports)
    return out
