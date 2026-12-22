# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Local-only publication and verification. Never accept a report path from the LLM."""
from pathlib import Path
import json

from physics_core import read_model_document, source_digest
from ..release import environment
from .render import check_language, render_html, render_markdown
from .session import ReportSession
from .validation import validate_report


def _json(data):
    return json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2) + "\n"


def _save(path, text):
    with path.open("x", encoding="utf-8", newline="\n") as stream:
        stream.write(text)


def _replay_inputs(report, receipts):
    contract = report["contract"]
    actions = []
    for f in report["findings"]:
        action = {k: f[k] for k in ("task", "reason", "test", "control_of") if k in f}
        if "control_of" in action:
            point = receipts[f["id"]]["inputs"]
            action["inputs"] = {k: point[k] for k in point if k not in ("model", "ir", "binding", "system", "classical")}
        actions.append(action)
    actions.extend({"note": note} for note in report["notes"])
    return dict({k: contract[k] for k in ("model", "tasks", "inputs", "budget", "objective",
                                         "required_controls", "require_interpretation", "scope_mode") if k in contract},
                actions=actions)


def export_report(directory, report, receipts, *, language="en"):
    """Write only a new directory. report.json is the last file, marking a finished export."""
    check_language(language)
    result = validate_report(report, receipts)
    if result["issues"]:
        raise ValueError("Report validation failed. " + " ".join(result["issues"]))
    root = Path(directory)
    root.mkdir(parents=True, exist_ok=False)
    (root / "evidence").mkdir()
    for key, data in receipts.items():
        _save(root / "evidence" / (key + ".json"), _json(data))
    _save(root / "replay.json", _json(_replay_inputs(report, receipts)))
    _save(root / "report.md", render_markdown(report, language=language))
    _save(root / "report.html", render_html(report, language=language))
    provenance = dict(report_id=report["report_id"], environment=environment(), language=language)
    _save(root / "environment.json", _json(dict(provenance, digest=source_digest(provenance))))
    _save(root / "report.json", _json(report))
    return dict(result, directory=str(root.resolve()))


def verify_directory(directory):
    """Verify links, typed findings, stages, replay inputs and both rendered views."""
    try:
        return _verify(Path(directory))
    except (OSError, ValueError, RecursionError) as exc:
        return dict(status="error", report_status="invalid", issues=[str(exc)[:500]])


def _verify(root):
    report = read_model_document(root / "report.json")
    receipts = {p.stem: read_model_document(p) for p in (root / "evidence").glob("*.json")}
    outcome = validate_report(report, receipts)
    if outcome["issues"]:
        return outcome
    # Earlier bundles only supported the original Chinese/English view.
    language = "both"
    if "scope_mode" in report["contract"] or (root / "environment.json").exists():
        manifest = read_model_document(root / "environment.json")
        digest = manifest.pop("digest", None) if isinstance(manifest, dict) else None
        if (not isinstance(manifest, dict) or manifest.get("report_id") != report["report_id"]
                or not isinstance(manifest.get("environment"), dict)
                or digest != source_digest(manifest)):
            return dict(status="error", report_status="invalid", issues=["Invalid environment.json."])
        language = manifest.get("language", "both")
    expected = {"report.md": render_markdown(report, language=language),
                "report.html": render_html(report, language=language),
                "replay.json": _json(_replay_inputs(report, receipts))}
    for filename, content in expected.items():
        if (root / filename).read_text(encoding="utf-8") != content:
            return dict(status="error", report_status="invalid", issues=[filename + " differs from the report."])
    return outcome


def run_local(settings, *, plan_only=False, directory=None, language="en"):
    """Execute a user-supplied sequence offline. No implicit LLM calls or invented inputs."""
    check_language(language)
    if not isinstance(settings, dict):
        raise ValueError("Expected a research contract object.")
    settings = settings.copy()
    declared = "actions" in settings
    actions = settings.pop("actions", None)
    if not settings.get("model"):
        return dict(status="needs_input", missing=["model"])
    session = ReportSession(**settings)
    plan = session.invoke("physics_report_plan", {})
    if not declared:
        actions = [{"task": key} for key in plan["contract"]["tasks"]]
    plan["planned_actions"] = session.preflight(actions)
    if plan_only:
        return plan
    if directory is not None and Path(directory).exists():
        raise FileExistsError("Choose a new report directory. Existing outputs are preserved.")
    for action in actions:
        if "note" in action:
            result = session.invoke("physics_report_review", action)
        else:
            result = session.invoke("physics_run", {"inputs": {}, **action})
        if result["status"] == "budget_exhausted":
            break
    return session.export(directory, language=language) if directory is not None else session.generate()
