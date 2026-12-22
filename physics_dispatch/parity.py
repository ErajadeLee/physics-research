# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Adaptive, fixed-family Ma diagnostics. No identification of RG scale with T."""
import math

from physics_core import Model
from physics_core.schema import check_keys
from model_analysis import AnalysisSession, analyze_inert_vacuum
from model_analysis.inert_vacuum import PARAMETERS
from physics_rge import evolve, attach_system, locate_events, analyze_rg_stability
from quantum_analysis import analyze_evidence, analyze_cw

from .api import _load

NAMES = (*PARAMETERS,"yt","yN","MN","g_color","g_weak","g_Y")
MONITORS = {
    "m_eta_squared":"m2sq",
    "charged_times_lambda1":"lambda1*m2sq-lambda3*m1sq",
    "neutral_real_times_lambda1":"lambda1*m2sq-(lambda3+lambda4+lambda5)*m1sq",
    "neutral_imag_times_lambda1":"lambda1*m2sq-(lambda3+lambda4-lambda5)*m1sq",
    "H_charged_times_lambda2":"lambda2*m1sq-lambda3*m2sq",
    "H_real_times_lambda2":"lambda2*m1sq-(lambda3+lambda4+lambda5)*m2sq",
    "H_imag_times_lambda2":"lambda2*m1sq-(lambda3+lambda4-lambda5)*m2sq",
    "axes_equal_energy_numerator":"lambda2*m1sq**2-lambda1*m2sq**2",
}
SCOPE = {
    "theory":"Real Ma family rg_ma_one, one active N Yukawa, top, fixed particle content. GeV.",
    "flow":"One-loop MS-bar. No decoupling, matching or higher-loop check.",
    "vacuum":"Running tree potential at sampled scales, modulo electroweak gauge transformations.",
    "events":"Each curvature requires its stationary axis to exist. Axis comparison requires both axes to exist. "
             "Sampled brackets may miss tangencies or multiple crossings.",
    "loop":"Zero-temperature Landau-gauge Coleman-Weinberg diagnostics at fixed neutral backgrounds only.",
    "physical_vacuum":"not_established","thermal_history":"not_computed","all_orders":"not_established"
}

def _validate(r):
    check_keys(r,{"initial","mu_start","mu_end","samples","scales","max_abs","max_steps",
                  "max_step","atol","rtol","event_log_tol","max_events","max_refinements",
                  "max_operations","max_event_operations","monitors"},"Ma evolution options")
    p=r["initial"]
    if not isinstance(p,dict) or set(p)!=set(NAMES) or any(type(x) not in (float,int) for x in p.values()):
        raise ValueError("Ma running requires exactly the 13 numerical coordinates listed by physics_example.")
    for key in ("mu_start","mu_end"):
        if type(r[key]) not in (int,float) or r[key]<=0:
            raise ValueError("Use positive numerical scales in GeV.")
    if type(r.get("samples",21)) is not int or not 2<=r.get("samples",21)<=256:
        raise ValueError("Use between 2 and 256 samples for ma-parity.")
    if "scales" in r and (not isinstance(r["scales"],list) or len(r["scales"])>254):
        raise ValueError("Use at most 254 intermediate scales.")
    extra=r.get("monitors",{})
    if not isinstance(extra,dict) or any(k in MONITORS and v!=MONITORS[k] for k,v in extra.items()):
        raise ValueError("Do not overwrite a standard parity monitor.")
    return dict(r,monitors={**MONITORS,**extra})

def _classify(p):
    return analyze_inert_vacuum({k:p["values"][k] for k in PARAMETERS})

def _label(v):
    return v["phase"],v["parity"],v["bounded_from_below"]

def _changes(data):
    return [(i-1,i) for i in range(1,len(data)) if _label(data[i-1][1])!=_label(data[i][1])]

def _compact(p,v):
    return dict(mu=p["mu"],m2sq=p["values"]["m2sq"],phase=v["phase"],parity=v["parity"],
                status=v["status"],energy=v["minimum"],inert=v["inert"])

def _orbit_cw(p,v):
    # Compare the inert stationary branch with neutral tree minima at this SAME scale.
    if v["status"]!="complete" or not v["minima"] or any(m["charge_breaking"] for m in v["minima"]):
        return dict(mu=p["mu"],status="skipped",reason="No unambiguous set of neutral tree minima.")
    bg=[]
    if v["inert"]:
        bg.append(dict(h=math.sqrt(2*v["inert"]["x"]),eta=0.0))
    for m in v["minima"]:
        h,e=math.sqrt(2*m["x"]),math.sqrt(2*m["y"])
        b=dict(h=h,eta=e)
        if m["orientation"]=="imaginary":
            b.update(eta=0.,eta_im=e)
        if b not in bg:
            bg.append(b)
    return analyze_cw(dict(mu=p["mu"],parameters=p["values"],backgrounds=bg))

def _tree_scan(events,settings,flow,refine,cw,log):
    evolution=events["evolution"]
    raw=list(evolution["trajectory"])
    if evolution.get("final") and (not raw or raw[-1]["mu"]!=evolution["final"]["mu"]):
        raw.append(evolution["final"])
    if not raw:
        return {"status":"incomplete","diagnostics":["No accepted initial point."],"samples":0,"cw":[]}
    pairs=[(p,_classify(p)) for p in raw]
    initial_changes=_changes(pairs)
    log.record("model.inert",dict(status="partial" if any(v["status"]!="complete" for _,v in pairs) else "complete",
                                  samples=[dict(mu=p["mu"],report=v) for p,v in pairs]))
    # One bounded second pass at new locations only when a change is seen.
    followup="not_needed" if not initial_changes else "disabled"
    if refine and initial_changes and evolution["status"]=="complete":
        followup="limited" if len(initial_changes)>16 else "complete"
        extra=set()
        for i,j in initial_changes[:16]:
            l,r=math.log(raw[i]["mu"]),math.log(raw[j]["mu"])
            for k in range(1,refine+1):
                scale=math.exp(l+(r-l)*k/(refine+1))
                if min(raw[i]["mu"],raw[j]["mu"])<scale<max(raw[i]["mu"],raw[j]["mu"]):
                    extra.add(scale)
        if extra:
            options={k:settings[k] for k in ("initial","mu_start","mu_end","rtol","atol","max_abs","max_steps",
                                              "max_step","max_operations") if k in settings}
            scales=sorted(extra|{p["mu"] for p in raw},reverse=settings["mu_end"]<settings["mu_start"])
            second=log.record("rge.refined",evolve(attach_system(dict(options,scales=scales),flow)))
            if second["status"]=="complete":
                pairs=[(p,_classify(p)) for p in second["trajectory"]]
                log.record("model.refined",dict(status="partial" if any(v["status"]!="complete" for _,v in pairs) else "complete",
                               samples=[dict(mu=p["mu"],report=v) for p,v in pairs]))
            else:
                followup="incomplete"
    changes=_changes(pairs)
    windows=[dict(bracket=[pairs[i][0]["mu"],pairs[j][0]["mu"]],before=_compact(*pairs[i]),
                  after=_compact(*pairs[j])) for i,j in changes]
    signs=events["events"]
    numbers=[]
    for e in signs:
        p=e["values"]
        valid=True if e["name"] in MONITORS else None
        if valid and e["name"].endswith("_times_lambda1"):
            valid=p["lambda1"]>0 and p["m1sq"]<0
        if valid and e["name"].endswith("_times_lambda2"):
            valid=p["lambda2"]>0 and p["m2sq"]<0
        if e["name"]=="axes_equal_energy_numerator":
            valid=p["lambda1"]>0 and p["lambda2"]>0 and max(p["m1sq"],p["m2sq"])<0
        at_root=_classify(e) if e["status"]!="unresolved" else None
        inert=at_root.get("inert") if at_root else None
        lightest=min(inert[k] for k in ("charged_m2","neutral_real_m2","neutral_imag_m2")) if inert else None
        numbers.append(dict(name=e["name"],mu=e["mu"],kind=e["kind"],status=e["status"],
                            bracket=e["bracket"],physical_branch_exists=valid,
                            min_inert_odd_m2=lightest,tree_phase_at_estimate=at_root.get("phase") if at_root else None))
    anchors={0,len(pairs)-1}
    anchors.update(k for ij in changes[:8] for k in ij)
    indices=sorted(anchors)
    comparisons=[]
    if cw:
        for k in indices:
            check=log.record("quantum.cw."+str(k),_orbit_cw(*pairs[k]))
            comparisons.append(dict(mu=check["mu"],status=check["status"],reason=check.get("reason"),
                       tachyonic=[p["tachyonic"] for p in check.get("points",[])],
                       energy_differences=check.get("comparison",[])))
    uncertain=sum(v["status"]!="complete" for _,v in pairs)
    broken=[p["mu"] for p,v in pairs if v["parity"]=="broken"]
    warnings=[]
    if uncertain: warnings.append("Some tree minima or parities are undetermined.")
    if any(v["bounded_from_below"] is False for _,v in pairs):
        warnings.append("A sampled tree potential is unbounded. No ground state there.")
    if any(c["status"]!="complete" for c in comparisons):
        warnings.append("At least one fixed-background loop comparison is unavailable or has negative curvature.")
    if evolution["status"]!="complete": warnings.append("Only the reached part of the RG interval was inspected.")
    if followup in ("incomplete","limited"): warnings.append("Only partial bracket refinement was possible.")
    return dict(status="partial" if warnings else "complete",diagnostics=warnings,
                samples=len(pairs),uncertain_samples=uncertain,broken_samples=len(broken),
                first_sampled_broken_mu=broken[0] if broken else None,refinement=followup,
                checkpoints=[_compact(*pairs[i]) for i in indices],events=numbers[:24],event_count=len(numbers),
                changes=windows[:8],change_count=len(changes),cw=comparisons,cw_requested=cw,events_truncated=len(numbers)>24,
                sampled_phases=list(dict.fromkeys(v["phase"] for _,v in pairs)))


def analyze(inputs,log):
    from physics_rge import generate_matter
    settings=_validate(inputs["running"])
    theory=Model.from_document(_load("model_analysis/ma_symmetry_fields"))
    session=AnalysisSession(theory)
    a=log.record("model.export_rge",session.export_rge(_load("model_analysis/rg_ma_one")))
    summary={"scope":SCOPE,"model_id":theory.model_id,"family_id":a.get("family_id")}
    if a["status"]!="complete":
        return "partial",dict(summary,diagnostics=a["diagnostics"]),["Inspect the action compiler."]
    flow=log.record("rge.matter",generate_matter(action=a))
    if flow["status"]!="complete" or set(flow["beta"])!=set(NAMES):
        return "partial",dict(summary,diagnostics=flow["diagnostics"]),["Check closure before evolving."]
    summary.update(system_id=flow["system_id"],projection=flow["projection"],
                   mass_beta=flow["beta"]["m2sq"],operator_basis="closed_at_one_loop")
    protection=log.record("model.protection",session.protection(_load("model_analysis/protection_ma_one")))
    joint=log.record("quantum.evidence",analyze_evidence(theory,{"rg":{}},classical=protection,system=flow))
    other=log.record("rge.lambda4",analyze_rg_stability(attach_system({"relations":["lambda4"]},flow)))
    summary.update(gauge_anomalies=joint["anomaly_status"],
                   lambda5_zero={"classical":joint["classical_status"],"one_loop":joint["rg_status"],
                                 "satisfied_at_start":settings["initial"]["lambda5"]==0},
                   lambda4_zero={"one_loop":other["status"],"checks":other["checks"],
                                 "satisfied_at_start":settings["initial"]["lambda4"]==0})
    events=log.record("rge.events",locate_events(attach_system(settings,flow)))
    summary.update(running_status=events["evolution"]["status"],reason=events["reason"],
                   reached=events["evolution"]["final"],event_status=events["status"])
    scan=_tree_scan(events,settings,flow,inputs.get("refine",8),inputs.get("cw",True),log)
    summary["scan"]=scan
    next_steps=[]
    if events["status"]!="complete":
        next_steps.append("Inspect stopping reason and limits before extending this interval.")
    if scan.get("changes"):
        next_steps.append("Check the sampled brackets with a denser grid. Scale is not temperature.")
    if scan.get("broken_samples"):
        next_steps.append("Check the effective potential around competing minima including decoupling before a physical claim.")
    if inputs.get("cw",True) and any(c["status"]!="complete" for c in scan.get("cw",[])):
        next_steps.append("Review loop spectra and negative eigenvalues. Do not rank tachyonic backgrounds.")
    if not next_steps:
        next_steps.append("No thermal or all-order inference follows from these samples.")
    complete=all(v["status"]=="complete" for v in (scan,events,joint))
    return "complete" if complete else "partial",summary,next_steps
