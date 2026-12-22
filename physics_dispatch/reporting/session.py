# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Bounded, per-investigation tool context. No shared evidence store or agent-supplied paths."""
from copy import deepcopy
from time import monotonic

from .. import api
from .contract import BUDGET, QUESTIONS, SCOPE_MODES, bounded_string, check_data, make_contract, prepare
from .validation import assemble, coverage, finding, validate_note, validate_report


def _tool(name, description, properties):
    return dict(type="function", name=name, description=description, strict=False,
                parameters=dict(type="object", properties=properties, required=[], additionalProperties=False))


def _tools(contract):
    tools = api.tools_catalog()
    text = {"type": "string"}
    comparison = dict(control_of=dict(type="string", description="Existing baseline evidence ID."))
    for tool in tools:
        if tool["name"] in ("physics_plan", "physics_run"):
            props = tool["parameters"]["properties"]
            props["inputs"]["description"] = "Use {} for baseline. Supply only changed top-level inputs for a control."
            props.update(comparison)
            if contract and contract["scope_mode"] == "strict":
                selector = "task" if tool["name"] == "physics_run" else "goal"
                props[selector]["enum"] = contract["tasks"][:]
            if tool["name"] == "physics_run":
                props.update(reason=text, test=text)
    setup = {} if contract else dict(model={"type": "object"}, objective=text, inputs={"type": "object"},
            scope_mode={"type": "string", "enum": list(SCOPE_MODES), "default": "strict"},
            require_interpretation={"type": "boolean"},
            tasks={"type": "array", "items": {"type": "string", "enum": list(QUESTIONS)}},
            required_controls={"type": "array", "items": {"type": "string", "enum": list(QUESTIONS)}},
            budget={"type": "object", "properties": {k: {"type": "integer"} for k in BUDGET},
                    "additionalProperties": False})
    note = dict(type="object", additionalProperties=False, required=["kind", "zh", "en"],
                properties=dict(kind={"type": "string", "enum": ["hypothesis", "interpretation", "next_step"]},
                                zh=text, en=text, evidence={"type": "array", "items": text}))
    return tools + [
        _tool("physics_report_plan", "Read the fixed research contract and coverage. Supply the owner's model only to start an empty session.", setup),
        _tool("physics_report_review", "Inspect open questions and budget. Optionally append bilingual agent commentary with evidence IDs.", {"note": note}),
        _tool("physics_report_validate", "Check the evidence links and coverage without treating a negative test as a failed calculation.", {}),
        _tool("physics_report_generate", "Return the structured research report. No filesystem writes.", {}),
    ]


class ReportSession:
    """One fixed model and set of obligations. Only direct tool runs can produce evidence."""

    def __init__(self, model=None, **settings):
        self._records = []
        self._notes = []
        self._contract = None
        self._limit = None
        if model is not None or settings:
            self._start(model, **settings)

    @property
    def planned(self):
        return self._contract is not None

    def _start(self, model, **settings):
        if self.planned:
            raise ValueError("A research contract cannot be replaced during a session.")
        self._contract = make_contract(model, **settings)
        self._start_time = monotonic()

    def _scope(self):
        if not self.planned:
            raise ValueError("Create a research contract with physics_report_plan first.")
        return self._contract

    def tools_catalog(self):
        return _tools(self._contract)

    def receipts(self):
        """Return an isolated copy for a local verifier or archival storage."""
        return {m["id"]: deepcopy(r) for m, r in self._records}

    def _usage(self):
        return dict(runs=len(self._records), controls=sum("control_of" in m for m, _ in self._records),
                    notes=len(self._notes))

    def _check_budget(self, *keys):
        budget = self._scope()["budget"]
        usage = self._usage()
        reason = next(("max_" + k for k in keys if usage[k] >= budget["max_" + k]), None)
        if monotonic() - self._start_time >= budget["max_seconds"]:
            reason = "max_seconds"
        if reason:
            self._limit = reason
            return dict(status="budget_exhausted", reason=reason, usage=usage)

    def review(self):
        contract = self._scope()
        done = [finding(contract, receipt, meta) for meta, receipt in self._records]
        rows = coverage(contract, done, self._notes)
        return dict(status="complete", contract_id=contract["contract_id"], questions=rows,
                    open_tasks=[r["task"] for r in rows if r["required"] and r["status"] != "complete"],
                    budget=contract["budget"].copy(), usage=self._usage(), limit=self._limit,
                    evidence=[{k: f[k] for k in ("id", "task", "execution", "verdict", "control_of")
                               if k in f} for f in done])

    def generate(self, stop_reason="requested"):
        """Derive a fresh report, keeping unverified prose separate from calculated findings."""
        contract = self._scope()
        reason = self._limit or bounded_string(stop_reason, "stop_reason", 100)
        if (reason in ("requested", "answered") and len(self._records) >= contract["budget"]["max_runs"]
                and any(q["required"] and q["status"] in ("ready", "needs_control")
                        for q in self.review()["questions"])):
            reason = "max_runs"
        return assemble(contract, self._records, self._notes, reason)

    def validate(self):
        return validate_report(self.generate(), {m["id"]: r for m, r in self._records})

    def export(self, directory, *, stop_reason="requested", language="en"):
        """Explicit local host operation. Not a tool in the LLM or MCP catalog."""
        from .bundle import export_report
        return export_report(directory, self.generate(stop_reason), self.receipts(), language=language)

    def _plan_calculation(self, name, args, records):
        contract = self._scope()
        if not isinstance(args.get("inputs", {}), dict):
            raise ValueError("Task inputs must be an object.")
        task = args["goal" if name == "physics_plan" else "task"]
        meta = {"id": f"E{len(records)+1}"}
        if "control_of" in args:
            for target, baseline in records:
                if target["id"] == args["control_of"]:
                    if target.get("control_of") or baseline["task"] != task or baseline["status"] == "error":
                        raise ValueError("Controls require a valid baseline for this task.")
                    meta["control_of"] = target["id"]
                    break
            else:
                raise ValueError("Unknown evidence reference.")
        data, plan = prepare(contract, task, args.get("inputs", {}), control="control_of" in meta)
        if name == "physics_run":
            if args.get("detail", "summary") not in ("summary", "full"):
                raise ValueError("Unknown detail level.")
            for k in ("reason", "test"):
                if k in args or "control_of" in meta or task not in contract["tasks"]:
                    meta[k] = bounded_string(args.get(k), k)
        return data, plan, meta

    def preflight(self, actions):
        """Check a complete offline sequence without creating receipts or calling a solver."""
        if not isinstance(actions, list) or len(actions) > 256:
            raise ValueError("Provide a list of at most 256 research actions.")
        records, plans = list(self._records), []
        for index, action in enumerate(actions, 1):
            try:
                if not isinstance(action, dict):
                    raise ValueError("A research action must be a task or note object.")
                if "note" in action:
                    self._validate_arguments("physics_report_review", action)
                    note = action["note"]
                    validate_note(note, {m["id"]: r["status"] for m, r in records})
                    plans.append(dict(index=index, note=note["kind"], evidence=list(note.get("evidence", []))))
                else:
                    args = {"inputs": {}, **action}
                    self._validate_arguments("physics_run", args)
                    _, plan, meta = self._plan_calculation("physics_run", args, records)
                    if not plan["missing"]:
                        # These projected positions only check references. Actual
                        # controls and notes must still pass against real receipts.
                        records.append((meta, plan))
                    plans.append(dict(index=index, **plan, **{k: v for k, v in meta.items() if k != "id"}))
            except ValueError as exc:
                raise ValueError(f"Action {index}: {exc}") from exc
        return plans

    def _calculate(self, name, args):
        data, plan, meta = self._plan_calculation(name, args, self._records)
        if name == "physics_plan" or plan["missing"]:
            return plan
        contract = self._scope()
        task = plan["task"]
        detail = args.get("detail", "summary")
        limit = self._check_budget("runs", "controls") if "control_of" in meta else self._check_budget("runs")
        if limit:
            return limit
        # Keep the full local result even if a client only requests the short response.
        supplied = contract["inputs"][task] if plan["example"] else data
        raw = api.invoke("physics_run", dict(task=task, inputs=supplied, detail="full"))
        finding(contract, raw, meta)  # Reject incompatible receipts before they enter the session.
        self._records.append((meta, raw))
        output = {k: v for k, v in raw.items() if detail == "full" or k not in ("inputs", "reports")}
        return dict(deepcopy(output), evidence_id=meta["id"])

    def _validate_arguments(self, name, arguments):
        check_data(arguments)
        spec = next((t["parameters"] for t in self.tools_catalog() if t["name"] == name), None)
        if (not spec or not isinstance(arguments, dict) or set(arguments) - set(spec["properties"])
                or set(spec["required"]) - set(arguments)):
            raise ValueError("Unknown report tool or invalid arguments.")

    def invoke(self, name, arguments):
        self._validate_arguments(name, arguments)
        if name in ("physics_catalog", "physics_example"):
            return api.invoke(name, arguments)
        if name == "physics_report_plan":
            if not self.planned:
                if not arguments.get("model"):
                    return dict(status="needs_input", missing=["model"])
                self._start(**arguments)
            review = self.review()
            review.update(contract=deepcopy(self._contract), status="ready")
            return review
        self._scope()
        if name in ("physics_run", "physics_plan"):
            return self._calculate(name, arguments)
        if name == "physics_report_review":
            if "note" in arguments:
                note = arguments["note"]
                validate_note(note, {m["id"]: r["status"] for m, r in self._records})
                limit = self._check_budget("notes")
                if limit:
                    return limit
                self._notes.append(deepcopy(note))
            return self.review()
        if name == "physics_report_validate":
            return self.validate()
        return self.generate()
