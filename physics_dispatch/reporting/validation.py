# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Reconstruct the report from local full receipts. Digests check consistency, not authorship."""
from copy import deepcopy
import json

from physics_core import Model, source_digest
from .contract import QUESTIONS, _bind, bounded_string, control_fields, make_contract, prepare, task_scope
from .evidence import evaluate


def _diff(a, b, path=""):
    if isinstance(a, dict) and isinstance(b, dict):
        for key in sorted(a.keys() | b.keys()):
            child = path + "/" + key.replace("~", "~0").replace("/", "~1")
            if key in a and key in b:
                yield from _diff(a[key], b[key], child)
            else:
                yield child
    elif isinstance(a, list) and isinstance(b, list) and len(a) == len(b):
        for index, (before, after) in enumerate(zip(a, b)):
            yield from _diff(before, after, path + "/" + str(index))
    elif type(a) is not type(b) or a != b:
        yield path


def _at(data, pointer):
    if pointer != "/status" and not pointer.startswith(("/summary/", "/reports/", "/inputs/")):
        raise ValueError("Evidence must reference a receipt field.")
    for segment in pointer[1:].split("/"):
        key = segment.replace("~1", "/").replace("~0", "~")
        data = data[int(key)] if isinstance(data, list) and key.isdigit() else data[key]
    return data


def validate_note(note, available):
    if not isinstance(note, dict) or set(note) - {"kind", "zh", "en", "evidence"}:
        raise ValueError("Expected an agent note, not a physics verdict.")
    if note.get("kind") not in ("hypothesis", "interpretation", "next_step"):
        raise ValueError("Unknown note kind.")
    for language in ("zh", "en"):
        bounded_string(note.get(language), language, 2400)
    refs = note.get("evidence", [])
    if (not isinstance(refs, list) or any(not isinstance(k, str) or k not in available for k in refs)
            or len(set(refs)) != len(refs) or (note["kind"] == "interpretation" and
                (not refs or any(available[k] in ("error", "needs_input") for k in refs)))):
        raise ValueError("An interpretation must cite evidence from a calculation without a tool error.")


def _check_stages(receipt, plan):
    stages = receipt["reports"]
    names = [r["stage"] for r in receipt["trace"]]
    if len(stages) != len(names) or set(names) != set(stages):
        raise ValueError("Stage list mismatch.")
    task = plan["task"]
    expected = plan["steps"]
    status = receipt["status"]
    if task == "inert-vacuum":
        # The orthant search is internal to the single recorded model stage.
        expected = expected[-1:]
    if task == "ma-parity":
        # Refinements and individual CW comparisons depend on the sampled trajectory.
        # The seven unconditional steps end at the sampled tree scan.
        expected_count = expected.index("model.inert") + 1
        tail = names[expected_count:]
        extras = list(plan["conditional_steps"])
        if extras and tail[:1] == extras[:1]:
            tail = tail[2:] if tail[:2] == extras else tail[1:]
        if any("quantum.cw" not in expected or not n.startswith("quantum.cw.") or
               not n.removeprefix("quantum.cw.").isdigit() for n in tail):
            raise ValueError("Unexpected Ma follow-up.")
        expected = expected[:expected_count]
        names = names[:expected_count]
    if (names != expected[:len(names)] or (status != "error" and not names) or
            (status not in ("error", "partial") and names != expected)):
        raise ValueError("Recorded stages do not follow the task plan.")
    for row in receipt["trace"]:
        result = stages[row["stage"]]
        if (source_digest(result) != row["result_id"] or
                result.get("status", "complete") != row["status"]):
            raise ValueError("Stage content or outcome mismatch.")
    if len(expected) == 1 and names and receipt["trace"][0]["status"] != status:
        raise ValueError("Task outcome differs from its calculation.")
    if len(expected) == 1 and names:
        from ..execution import _summary
        summary = _summary(stages[names[0]])
        if task == "inspect":
            summary["model"] = Model.from_document(receipt["inputs"]["model"]).to_document()
        if source_digest(summary) != source_digest(receipt["summary"]):
            raise ValueError("Task summary differs from its calculation.")


def _check_receipt(contract, receipt, control):
    task = receipt["task"]
    raw = receipt["inputs"]
    baseline, plan = prepare(contract, task)
    if control:
        allowed = {k: v for k, v in raw.items() if k not in baseline or
                   source_digest(baseline[k]) != source_digest(v)}
        _, plan = prepare(contract, task, allowed, control=True)
    if plan["status"] != "ready" or plan["input_id"] != source_digest(raw):
        raise ValueError("Receipt inputs do not match the authorized point.")
    for key in plan.keys() - {"status"}:
        if receipt[key] != plan[key]:
            raise ValueError("Receipt plan mismatch.")
    header = {k: v for k, v in receipt.items() if k not in ("receipt_id", "reports", "inputs")}
    if source_digest(header) != receipt["receipt_id"]:
        raise ValueError("Receipt header mismatch.")
    _check_stages(receipt, plan)
    for data in (receipt["summary"], *receipt["reports"].values()):
        if any(data.get(k) not in (None, contract["model_id"]) for k in ("model_id", "uv_model_id")):
            raise ValueError("Model identity changed within the calculation.")
    return baseline


def finding(contract, receipt, meta):
    baseline = _check_receipt(contract, receipt, "control_of" in meta)
    data = evaluate(receipt)
    for obs in data["observations"]:
        if source_digest(_at(receipt, obs["path"])) != source_digest(obs["value"]):
            raise ValueError("Observation differs from the referenced data.")
    changes = list(_diff(baseline, receipt["inputs"])) if "control_of" in meta else []
    if changes:
        # Keep a compact before/after comparison. Full inputs remain in the two receipts.
        rows = []
        for path in changes[:48]:
            row = {"path": path}
            for key, inputs in (("baseline", baseline), ("control", receipt["inputs"])):
                try:
                    value = _at({"inputs": inputs}, "/inputs" + path)
                except KeyError:
                    continue
                if len(json.dumps(value, ensure_ascii=False)) <= 600:
                    row[key] = deepcopy(value)
                else:
                    row[key] = "详见回执 / See receipt"
            rows.append(row)
        data["input_comparison"] = rows
    return dict(**meta, task=receipt["task"], scope=task_scope(receipt["task"]), input_id=receipt["input_id"],
                receipt_id=receipt["receipt_id"], stages=deepcopy(receipt["trace"]),
                changes=changes, **data)


def coverage(contract, findings, notes=()):
    """A control never discharges an obligation at the original parameter point."""
    baseline = {f["task"]: f for f in findings if "control_of" not in f}
    required = contract["tasks"]
    interpretations = [set(n["evidence"]) for n in notes if n["kind"] == "interpretation"]
    rows = []
    strict = contract.get("scope_mode") == "strict"
    for key in dict.fromkeys(required + contract["suggested"] + list(baseline)):
        _, plan = _bind(contract, key)
        zh, en = QUESTIONS[key]
        if "scope_mode" not in contract and key == "gauge":
            # Keep previously exported v1 reports verifiable byte-for-byte.
            zh, en = "规范耦合的一圈演化", "One-loop gauge running"
        status = plan["status"]
        needs_control = key in contract["required_controls"]
        if key in baseline:
            f = baseline[key]
            status = f["execution"]
            if status == "complete" and f["verdict"] in ("undetermined", "not_evaluated"):
                status = "undetermined"
            controls = {c["id"] for c in findings if c.get("control_of") == f["id"] and
                        c["execution"] == "complete" and c["verdict"] not in ("undetermined", "not_evaluated")}
            if needs_control and status == "complete" and not controls:
                status = "needs_control"
            if (status == "complete" and key in required and contract["require_interpretation"] and
                    not any(f["id"] in refs and (not needs_control or controls & refs) for refs in interpretations)):
                status = "needs_interpretation"
        rows.append(dict(task=key, scope=task_scope(key), en=en, zh=zh, status=status, required=key in required,
                         requires_control=needs_control, control_fields=control_fields(key) if needs_control or not strict else [],
                         missing=plan["missing"], evidence=[f["id"] for f in findings if f["task"] == key]))
        if "scope_mode" in contract:
            rows[-1]["authorized"] = key in required or not strict
    return rows


def _status(questions, findings, stop_reason):
    states = {q["status"] for q in questions if q["required"]}
    if not findings:
        execution = "not_run"
    elif all(f["execution"] == "complete" for f in findings):
        execution = "complete"
    elif all(f["execution"] == "error" for f in findings):
        execution = "error"
    else:
        execution = "partial"
    if stop_reason in ("max_runs", "max_controls", "max_notes", "max_seconds", "tool_call_limit", "turn_limit"):
        research = "budget_exhausted"
    elif states == {"complete"}:
        research = "completed"
    elif "needs_input" in states:
        research = "needs_input"
    elif execution == "error" or (not findings and stop_reason in ("client_request_failed", "invalid_response")):
        research = "error"
    else:
        research = "partial"
    return execution, research


def assemble(contract, records, notes, stop_reason):
    """Use only recorded runs as evidence. No caller-provided verdicts or arbitrary result keys."""
    findings, sources, versions = [], {}, {}
    for i, (meta, receipt) in enumerate(records, start=1):
        if meta["id"] != f"E{i}" or set(meta) - {"id", "reason", "test", "control_of"}:
            raise ValueError("Unexpected evidence reference.")
        for field in ("reason", "test"):
            if field in meta or "control_of" in meta or receipt["task"] not in contract["tasks"]:
                bounded_string(meta.get(field), field)
        if "control_of" in meta:
            origin = sources[meta["control_of"]]
            if (origin["task"] != receipt["task"] or "control_of" in origin or
                    origin["execution"] == "error" or not meta.get("reason") or not meta.get("test")):
                raise ValueError("Invalid control comparison.")
        item = finding(contract, receipt, meta)
        if "control_of" in meta and not item["changes"]:
            raise ValueError("A control needs an input change.")
        found_versions = dict(receipt["versions"], physics_dispatch=receipt["dispatcher_version"])
        if versions and versions != found_versions:
            raise ValueError("Mixed package versions.")
        versions = found_versions
        findings.append(item)
        sources[meta["id"]] = item
    outcomes = {k: f["execution"] for k, f in sources.items()}
    for note in notes:
        validate_note(note, outcomes)
    usage = dict(runs=len(records), controls=sum("control_of" in f for f in findings), notes=len(notes))
    if any(n > contract["budget"]["max_" + key] for key, n in usage.items()):
        raise ValueError("Research budget exceeded.")
    questions = coverage(contract, findings, notes)
    execution, research = _status(questions, findings, stop_reason)
    reasons = [key for key, applies in (
        ("agent_commentary", bool(notes)),
        ("control_comparison", any("control_of" in f for f in findings)),
        ("open_questions", any(q["required"] and q["status"] != "complete" for q in questions)),
        ("mixed_evidence", any(f["verdict"] == "mixed" for f in findings)),
        ("conditional_evidence", any(f["verdict"] in ("conditional", "undetermined") or
                                     f["execution"] != "complete" for f in findings)),
        ("independent_results", any(f["scope"] == "independent" for f in findings)),
    ) if applies]
    result = dict(schema="physics_dispatch.report.v1", status="complete",
                  review_required=bool(reasons), review_reasons=reasons,
                  contract=deepcopy(contract), normalized_model=Model.from_document(contract["model"]).to_document(),
                  findings=findings,
                  notes=deepcopy(notes), questions=questions, usage=usage, versions=versions,
                  execution_status=execution, research_status=research, stop_reason=stop_reason,
                  report_status="complete", issues=[])
    return dict(result, report_id=source_digest(result))


def validate_report(report, receipts):
    """Validate the complete structured output against the supplied E1, E2, ... receipt map."""
    try:
        c = report["contract"]
        contract = make_contract(scope_mode=c.get("scope_mode", "exploratory"),
                                 **{k: c[k] for k in ("objective", "model", "tasks", "inputs", "budget",
                                                      "required_controls", "require_interpretation")})
        if "scope_mode" not in c:
            # Reconstruct the older digest only for verification. Never infer this
            # permission when a new session starts from a replay or model file.
            del contract["scope_mode"], contract["contract_id"]
            contract["contract_id"] = source_digest(contract)
        if source_digest(contract) != source_digest(c):
            raise ValueError("Contract identity mismatch.")
        if set(receipts) != {f"E{i+1}" for i in range(len(report["findings"]))}:
            raise ValueError("Missing or extra evidence files.")
        records = []
        for row in report["findings"]:
            meta = {k: row[k] for k in ("id", "reason", "test", "control_of") if k in row}
            records.append((meta, receipts[row["id"]]))
        expected = assemble(contract, records, report["notes"], bounded_string(report["stop_reason"], "stop_reason"))
        if source_digest(expected) != source_digest(report):
            raise ValueError("Report content or decision differs from the recorded evidence.")
    except (ValueError, TypeError, IndexError, KeyError, AttributeError, RecursionError, ArithmeticError) as exc:
        return dict(status="error", report_status="invalid", issues=[str(exc)[:500]])
    return dict(status="complete", report_status="complete", report_id=expected["report_id"],
                review_required=expected["review_required"], review_reasons=expected["review_reasons"],
                research_status=expected["research_status"], execution_status=expected["execution_status"],
                issues=[], open_tasks=[q["task"] for q in expected["questions"]
                                       if q["required"] and q["status"] != "complete"])
