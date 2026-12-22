# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Allow-listed assistant tools. Operate on JSON values, never agent-supplied paths."""
from copy import deepcopy
from importlib.resources import files
import json
from math import isfinite

from physics_core import source_digest

# Required inputs, optional inputs, ordered operations and short intent.
_TASKS = {}
def _add(name, required, optional, route, help_text):
    _TASKS[name] = dict(required=required.split(),optional=optional.split(),
                        steps=route.split(),description=help_text)

_add("inspect","model","","core.model","Normalize and identify a field table.")
for task,method in [("contract","analyze_contraction"),("real-solve","analyze_real_solve"),
                    ("orthant2","minimize_orthant2"),("differential","analyze_differential")]:
    _add(task,"config","","core."+method,"Independent tensor, real algebra or polynomial calculation.")
_add("lagrangian","model","","model.lagrangian","Compile the classical Lagrangian and invariant basis.")
for task,method,help_text in [
    ("classify-cp","classify_cp","Test CP of an action and background."),
    ("vacuum-stability","vacuum_stability","Classify a classical potential."),
    ("export-rge","export_rge","Prepare canonical components for beta generation."),
    ("protection","protection","Check classical protection of parameter relations."),
    ("spurions","spurions","Determine allowed spurion powers."),
    ("parameter-count","parameter_count","Count independent parameters."),
    ("break","break_model","Apply a specified breaking pattern.")]:
    _add(task,"model config","","model."+method,help_text)
_add("chains","model ir","config","model.chains","Find candidate UV to IR chains.")
_add("spectrum","model breaking","config","model.spectrum","Compute the spectrum for a specified breaking.")
_add("inert-vacuum","config","","core.orthant2 model.inert","Classify a real Z2 two-doublet potential modulo gauge.")
_add("anomalies","model","","quantum.anomalies","Gauge anomalies of a field table.")
_add("evidence","model config","classical system","quantum.evidence","Combine classical, anomaly and RG evidence.")
_add("coleman-weinberg","config","","quantum.cw","Zero-temperature energies at fixed backgrounds.")
_add("gauge","model","config","rge.gauge","Generate one-loop gauge beta functions.")
_add("matter","model binding","config","model.export_rge rge.matter","Generate one-loop matter and gauge equations.")
_add("ungauged","config","","rge.ungauged","Generate one-loop equations from a real potential and optional Weyl matrix.")
for task in ("evolve","events","rg-stability"):
    _add(task,"config","system","rge."+task,"Use a supplied flow in config or a verified generated system.")
_add("running","model config","binding","rge.gauge rge.evolve",
     "Generate and run gauge equations. Add binding for matter or config.monitors for events.")
_add("ma-parity","running","cw refine","model.export_rge rge.matter model.protection quantum.evidence rge.lambda4 rge.events model.inert quantum.cw",
     "One active N, real Ma family. Supply running={mu_start,mu_end,initial,samples}; energy units GeV. "
     "Separate operator closure, mass signs, gauge orbits and CW. Optional cw boolean, refine integer 0..16.")

_add("quadratic-box","config","","core.quadratic_box","Box quadratic with PSD, lower bound and optimality checks.")
_add("thresholds","config","","rge.thresholds","Ordered piecewise RG evolution with explicit threshold maps.")
_COMPONENT_TASKS = {
    "background-spectrum": ("core.background_spectrum","parameters gauge background"),
    "component-vacuum": ("model.component_vacuum","parameters gauge starts bounds"),
    "radiative-vacuum": ("quantum.radiative_vacuum","parameters gauge starts bounds scale"),
    "vacuum-study": ("model.component_vacuum core.background_spectrum quantum.radiative_vacuum","parameters gauge starts bounds scale"),
}
for task,(route,keys) in _COMPONENT_TASKS.items():
    _add(task,"model binding config","cache"+(" precision check_scale" if task=="vacuum-study" else ""),
         "model.export_rge "+route, "Canonical component action. Required config: "+keys+
         (". Local tree and loop study. Optional precision=checked or standard, check_scale varies mu at fixed inputs."
          if task=="vacuum-study" else "."))

# Fixed names: tool requests cannot traverse package paths.
_EXAMPLES = {
    "complex-y3":("ungauged",{"config":"physics_rge/complex_yukawa"}),
    "box-flat":("quadratic-box",{"config":"physics_core/box_flat"}),
    "threshold-demo":("thresholds",{"config":"physics_rge/thresholds_demo"}),
    **{name:(task,{"model":"model_analysis/st_symmetry_fields","config":"model_analysis/st_vacuum"})
       for name,task in (("st-spectrum","background-spectrum"),("st-tree","component-vacuum"),
                         ("st-loop","radiative-vacuum"),("st-vacuum","vacuum-study"))},
    "ma-demo":("ma-parity", {"running":"physics_rge/events_ma_one"}),
    "ma-operators":("matter",{"model":"model_analysis/ma_symmetry_fields","binding":"model_analysis/rg_ma_one"}),
    "sm-gauge":("gauge",{"model":"physics_rge/gauge_sm"}),
    "sm-top":("running",{"model":"model_analysis/sm_fields","binding":"model_analysis/rg_sm_top","config":"physics_rge/run_sm_top"}),
    "sm-evidence":("evidence",{"model":"quantum_analysis/sm_fields","config":"quantum_analysis/evidence_sm"}),
    "sm-vacuum":("vacuum-stability",{"model":"model_analysis/sm_fields","config":"model_analysis/vacuum_sm"}),
    "two-doublets":("inert-vacuum",{"config":"model_analysis/inert_preserved"}),
    "cp-pair":("classify-cp",{"model":"model_analysis/cp_pair","config":"model_analysis/classify_cp_spontaneous"}),
    "cw-ma":("coleman-weinberg",{"config":"quantum_analysis/cw_ma"}),
    "trace":("contract",{"config":"physics_core/contract_trace"}),
    "real-system":("real-solve",{"config":"model_analysis/vacuum_real_system"}),
}

def _load(label):
    package,name = label.split("/")
    return json.loads(files(package).joinpath("examples",name+".json").read_text("utf8"))

def _example(name):
    if not isinstance(name,str) or name not in _EXAMPLES:
        raise ValueError("Unknown example. Use physics_catalog.")
    task,bundle = _EXAMPLES[name]
    inputs = {k:_load(label) for k,label in bundle.items()}
    if task in _COMPONENT_TASKS:
        cfg=inputs["config"]
        inputs["binding"]=cfg.pop("binding")
        if task=="background-spectrum":
            inputs["config"]={k:cfg[k] for k in ("parameters","gauge")}
            inputs["config"]["background"]=cfg["starts"][0]
        elif task=="component-vacuum":
            cfg.pop("scale")
        elif task=="radiative-vacuum":
            cfg.pop("parity")
    if name=="ma-demo":
        inputs["running"].pop("monitors",None)
    return {"task":task,"inputs":inputs,"example":name,"illustrative":True}

def tools_catalog():
    """OpenAI Responses function schemas, also used by the optional MCP adapter."""
    spec = {"type":"object","description":"Named task inputs or {example: name}. Use physics_catalog for required keys."}
    task = {"type":"string","enum":list(_TASKS)}
    def tool(name,desc,properties,required=()):
        return {"type":"function","name":name,"description":desc,"strict":False,
                "parameters":{"type":"object","properties":properties,"required":list(required),
                              "additionalProperties":False}}
    return [
        tool("physics_catalog","Inspect available physics tasks, required inputs and examples.",{}),
        tool("physics_example","Read a built-in illustrative input. Never silently substitute for user data.",
             {"name":{"type":"string","enum":list(_EXAMPLES)}},["name"]),
        tool("physics_plan","Plan a task and list missing inputs before calculation.",
             {"goal":task,"inputs":spec},["goal"]),
        tool("physics_run","Run a named local physics task. Read status, diagnostics, limitations and next steps.",
             {"task":task,"inputs":spec,"detail":{"type":"string","enum":["summary","full"]}},["task","inputs"])]

def _check_json(obj,level=0):
    if level>50:
        raise ValueError("JSON nesting too deep.")
    if type(obj) is dict:
        for k,v in obj.items():
            if not isinstance(k,str):
                raise ValueError("JSON keys must be strings.")
            _check_json(v,level+1)
    elif type(obj) is list:
        for v in obj:
            _check_json(v,level+1)
    elif type(obj) not in (str,int,float,bool,type(None)) or type(obj) is float and not isfinite(obj):
        raise ValueError("Only finite JSON values are accepted.")

def _prepare(task,inputs):
    if not isinstance(task,str) or task not in _TASKS or not isinstance(inputs,dict):
        raise ValueError("Use a catalog task and an input object.")
    info = _TASKS[task]
    given = deepcopy(inputs)
    example = given.pop("example",None)
    if example is not None:
        fixture = _example(example)
        if fixture["task"]!=task or set(fixture["inputs"]) & set(given):
            raise ValueError("Example task or overrides conflict. Fetch the example, then supply edited inputs directly.")
        given.update(fixture["inputs"])
    unknown = sorted(set(given)-set(info["required"]+info["optional"]))
    if unknown:
        raise ValueError("Unexpected inputs for "+task+": "+", ".join(unknown))
    for k,v in given.items():
        if k=="precision":
            if v not in ("checked","standard"): raise ValueError("Use standard or checked precision.")
        elif k=="check_scale":
            if type(v) not in (float,int) or v<=0: raise ValueError("Supply a positive comparison scale.")
        elif k=="cache":
            if type(v) is not bool: raise ValueError("cache must be boolean.")
        elif k=="cw":
            if type(v) is not bool: raise ValueError("cw must be boolean.")
        elif k=="refine":
            if type(v) is not int or not 0<=v<=16: raise ValueError("refine must be 0..16.")
        elif not isinstance(v,dict):
            raise ValueError(k+" must be an object.")
    missing=[k for k in info["required"] if k not in given]
    steps=info["steps"][:]
    if task in _COMPONENT_TASKS:
        if "config" in given:
            missing.extend("config."+k for k in _COMPONENT_TASKS[task][1].split() if k not in given["config"])
        if task=="vacuum-study":
            if given.get("precision","checked")=="checked":
                steps.append("quantum.refined")
            if "check_scale" in given:
                steps.append("quantum.fixed_input_scale")
    if task=="thresholds" and "config" in given:
        missing.extend("config."+k for k in ("mu_start","initial","regimes") if k not in given["config"])
    if task=="running":
        if "binding" in given:
            steps[:1]=["model.export_rge","rge.matter"]
        if "monitors" in given.get("config",{}):
            steps[-1]="rge.events"
    if task=="ma-parity":
        if not given.get("cw",True):
            steps.remove("quantum.cw")
        if "running" in given:
            missing.extend("running."+key for key in ("mu_start","mu_end","initial") if key not in given["running"])
            params=given["running"].get("initial")
            if isinstance(params,dict):
                from .parity import NAMES
                missing.extend("running.initial."+key for key in NAMES if key not in params)
    plan = dict(task=task,status="needs_input" if missing else "ready",missing=missing,steps=steps,
                example=example,input_id=source_digest(given))
    if task=="ma-parity":
        from .parity import NAMES
        plan["family"]="Real Ma one-active-N plus top, fixed content, unbroken basis"
        plan["running_required"]={"mu_start":"GeV","mu_end":"GeV","initial":list(NAMES)}
        plan["conditional_steps"]=["rge.refined","model.refined"] if given.get("refine",8) else []
    if task in _COMPONENT_TASKS:
        plan["config_required"]=_COMPONENT_TASKS[task][1].split()
        plan["action_cache"]=given.get("cache",False)
        if task=="vacuum-study":
            plan["precision"]=given.get("precision","checked")
            plan["scope"]="Local, fixed inputs at T=0. No automatic running or global certification."
    return given,plan

def invoke(name,arguments):
    """Single entry for CLI, MCP and function calls. No expression evaluation by the language model."""
    _check_json(arguments)
    if not isinstance(arguments,dict) or len(json.dumps(arguments))>2_000_000:
        raise ValueError("Expected an object up to 2 MB.")
    spec=next((t["parameters"] for t in tools_catalog() if t["name"]==name),None)
    if not spec or set(arguments)-set(spec["properties"]) or set(spec["required"])-set(arguments):
        raise ValueError("Unknown function or invalid arguments. Inspect physics_catalog.")
    if name=="physics_catalog":
        return {"status":"complete","tasks":deepcopy(_TASKS),
                "examples":{k:v[0] for k,v in _EXAMPLES.items()}}
    if name=="physics_example":
        return {"status":"complete",**_example(arguments["name"])}
    detail=arguments.get("detail","summary")
    if detail not in ("full","summary"): raise ValueError("Unknown detail.")
    task=arguments.get("task",arguments.get("goal"))
    inputs,plan=_prepare(task,arguments.get("inputs",{}))
    if name=="physics_plan" or plan["missing"]:
        return plan
    from .execution import execute
    return execute(plan,inputs,detail)
