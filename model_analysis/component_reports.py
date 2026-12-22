# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Reports for the classical component-action commands."""
import json
import tempfile
from pathlib import Path
from physics_core import Model, read_model_document
from .structural_reports import _table, _payload, _format


def run_component(args):
    model = Model.from_file(args.model)
    config = read_model_document(args.settings) if args.settings else {}
    if args.command == "classify-cp":
        from .cp_classification import classify_cp
        report = classify_cp(model, config)
        title = "Classical CP classification"
        keys = ("verdict", "action_cp_invariant", "vacuum_cp_invariant")
        sections = ("minimum", "gauge_compensation", "certificate")
    elif args.command == "vacuum-stability":
        from .vacuum_stability import analyze_vacuum_stability
        report = analyze_vacuum_stability(model, config)
        title = "Tree-level vacuum stability"
        keys = ("bounded_from_below", "quartic_status")
        sections = ("global_minimum", "point_check", "stationary_points")
    else:
        from .export_rge import export_rge
        report = export_rge(model, config)
        title = "Canonically normalized classical action"
        keys = ("action_id", "family_id", "scalar_count", "weyl_count")
        sections = ("coordinates", "bindings", "conventions")
    summary = {k:report.get(k) for k in keys}
    title_rows = [("Task status", report["status"]), ("Model ID", model.model_id), *summary.items()]
    lines = ["# " + title, ""] + _table(title_rows)
    for key in (*sections, "scope"):
        if report.get(key) is not None:
            lines += ["## " + key, ""] + _payload(report[key])
    if report.get("diagnostics"):
        lines += ["## Diagnostics", ""] + ["- " + _format(d) for d in report["diagnostics"]]
    args.output_dir.mkdir(parents=True, exist_ok=True)
    base = Path(tempfile.mkdtemp(prefix=args.command+"-", dir=args.output_dir)).resolve()
    data, markdown = base/(args.command+".json"), base/(args.command+".md")
    data.write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)+"\n", encoding="utf8")
    markdown.write_text("\n".join(lines)+"\n", encoding="utf8")
    return dict(status=report["status"], model_id=model.model_id, report_json=str(data),
                report_markdown=str(markdown), **summary)
