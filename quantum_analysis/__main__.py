# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Run anomaly checks and test supplied polynomial RG equations."""
import argparse
import json
from pathlib import Path
import sys
import tempfile

from physics_core import native
from physics_core.lie import ResourceLimit
from physics_core.model import Model, read_model_document, source_digest

from . import __version__, analyze_anomalies, analyze_currents, analyze_discrete
from .restrictions import analyze_joint, analyze_twisted, match_discrete
from .render import write_markdown


def scope():
    return {"version": __version__, "mode": "quantum_analysis_only",
            "phenomenology_enabled": False, "external_task_fallback": False,
            "quantum_tasks": ["anomalies", "currents", "discrete", "joint", "twisted", "match", "rg-stability", "evidence", "coleman-weinberg", "radiative-vacuum"], "utilities": ["scope"],
            "coverage": ["fixed-scale local one-loop searches from canonical component actions", "zero-temperature one-loop energies at specified backgrounds", "continuous gauge and gravitational anomalies", "ordinary SU(2)/Sp Witten parity",
                         "one global current with two gauge currents or gravity",
                         "rational combinations of candidate multiplet phases",
                         "one independent Spin x Z_n factor and mixed product-background tests",
                         "restrictions to cyclic subgroups of a product",
                         "pure Spin x_{Z2} Z_{2m} Weyl invariants",
                         "discrete anomaly matching on a supplied cyclic subgroup",
                         "fixed-order stability of polynomial relations under supplied beta functions"],
            "not_tested": ["arbitrary discrete gauge anomalies", "general global forms",
                           "spectator mixed anomalies on twisted backgrounds", "general mixed bordism classification",
                           "loop amplitudes", "automatic RGE generation", "Wilson coefficient matching", "all-order radiative protection"]}


def _input(args):
    if args.model is not None:
        if args.allow_unverified_report:
            raise ValueError("--allow-unverified-report applies only to --report.")
        return Model.from_file(args.model), None
    source = read_model_document(args.report)
    if not isinstance(source, dict) or not isinstance(source.get("structured_input"), dict):
        raise ValueError("Expected a report with a single structured_input field table.")
    if args.allow_unverified_report and "model_id" not in source:
        model = Model.from_document(source["structured_input"])
    else:
        model = Model.from_report(source)
    return model, {"sha256": source_digest(source), "field_table": "structured_input",
                   "upstream_source_model_sha256": source.get("source_model_sha256"),
                   "model_id_verified": "model_id" in source}


def _run(args):
    if args.command == "scope":
        return scope()
    native.configure(args.backend)
    if args.command == "radiative-vacuum":
        from physics_core import read_model_document as load_input
        from .radiative_vacuum import radiative_vacuum
        report = radiative_vacuum(load_input(args.action), load_input(args.config))
        args.output_dir.mkdir(parents=True, exist_ok=True)
        dest = Path(tempfile.mkdtemp(prefix=args.command+"-",dir=args.output_dir)).resolve()
        target = dest/(args.command+".json")
        target.write_text(json.dumps(report,ensure_ascii=False,allow_nan=False,indent=2)+"\n",encoding="utf8")
        result = dict(task=args.command,status=report["status"],version=__version__,
                      action_id=report["action_id"],eligible=report["best"] is not None,report_json=str(target))
        return result
    if args.command == "coleman-weinberg":
        from .effective_potential import analyze_cw, cw_markdown
        report = analyze_cw(read_model_document(args.config))
        args.output_dir.mkdir(parents=True, exist_ok=True)
        base = Path(tempfile.mkdtemp(prefix="coleman-weinberg-",dir=args.output_dir)).resolve()
        data = base/"coleman-weinberg.json"
        data.write_text(json.dumps(report,ensure_ascii=False,allow_nan=False,indent=2)+"\n",encoding="utf8")
        note = data.with_suffix(".md")
        note.write_text(cw_markdown(report),encoding="utf8")
        return dict(version=__version__,status=report["status"],task=report["task"],mu=report["mu"],
                    report_json=str(data),report_markdown=str(note))
    if args.command == "evidence":
        from .evidence import analyze_evidence, evidence_markdown
        report = analyze_evidence(Model.from_file(args.model), read_model_document(args.config),
                                  classical=read_model_document(args.classical) if args.classical else None,
                                  system=read_model_document(args.system) if args.system else None)
        args.output_dir.mkdir(exist_ok=True, parents=True)
        base = Path(tempfile.mkdtemp(prefix="evidence-", dir=args.output_dir)).resolve()
        data, markdown = base/"evidence.json", base/"evidence.md"
        data.write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        markdown.write_text(evidence_markdown(report), encoding="utf-8")
        return {**{k:report[k] for k in ("status", "complete", "task", "model_id", "anomaly_status",
                                         "current_status", "classical_status", "rg_status", "discrete_status",
                                         "discrete_channel_count", "discrete_residues")},
                "report_json":str(data), "report_markdown":str(markdown)}
    if args.command == "rg-stability":
        from physics_core import attach_relations
        from .rg_stability import analyze_rg_stability, rg_markdown, engine
        config = read_model_document(args.config)
        generated = read_model_document(args.system) if args.system else None
        if args.system:
            config = engine().attach_system(config, generated)
        if args.relations:
            config = attach_relations(config, read_model_document(args.relations))
        report = analyze_rg_stability(config)
        if args.system:
            report["input_system_id"] = generated["system_id"]
        args.output_dir.mkdir(exist_ok=True, parents=True)
        base = Path(tempfile.mkdtemp(prefix="rg-stability-", dir=args.output_dir)).resolve()
        data, markdown = base/"rg-stability.json", base/"rg-stability.md"
        data.write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)+"\n", encoding="utf-8")
        markdown.write_text(rg_markdown(report), encoding="utf-8")
        return {**{k: report[k] for k in ("version", "task", "status", "complete", "reason", "model_id",
                                         "relations_id", "loop_order", "ideal_closed", "invariant")},
                "report_json": str(data), "report_markdown": str(markdown)}
    model, provenance = _input(args)
    limits = {"max_weights": args.max_weights} if hasattr(args, "max_weights") else {}
    if args.command == "anomalies":
        report = analyze_anomalies(model, **limits)
    elif args.command == "discrete":
        report = analyze_discrete(model, args.factor, **limits)
    elif args.command == "joint":
        limits = {"max_elements": args.max_elements, "max_checks": args.max_checks}
        report = analyze_joint(model, args.factors, **limits)
    elif args.command == "twisted":
        limits = {}
        report = analyze_twisted(model, args.factor)
    elif args.command == "match":
        limits = {}
        report = match_discrete(model, Model.from_file(args.ir_model), read_model_document(args.embedding))
    else:
        config = read_model_document(args.current_config)
        limits["max_operations"] = args.max_operations
        report = analyze_currents(model, config, **limits)
        report.update(configuration=config, configuration_sha256=source_digest(config))
    if provenance:
        report["input_report"] = provenance
    report.update(backend=native.backend_status(), limits=limits, structured_input=model.to_document())
    args.output_dir.mkdir(exist_ok=True, parents=True)
    run = Path(tempfile.mkdtemp(prefix=args.command+"-", dir=args.output_dir)).resolve()
    data = run/(args.command+".json")
    markdown = write_markdown(report, run/(args.command+".md"))
    data.write_text(json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    return {**{k: report[k] for k in ("version", "status", "complete", "task", "model_id",
                                     "source_model_sha256", "backend")},
            "report_json": str(data), "report_markdown": str(markdown)}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument("--backend", choices=("auto", "native", "python"), default="auto")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("scope", help="show available checks and exclusions")
    vac = commands.add_parser("radiative-vacuum",help="local vacuum search from a canonical component action")
    vac.add_argument("--action", type=Path, required=True)
    vac.add_argument("--config", type=Path, required=True)
    vac.add_argument("--output-dir", type=Path, default=Path.cwd()/"quantum_analysis_runs")
    cw = commands.add_parser("coleman-weinberg",help="compare one-loop energies at fixed zero-temperature backgrounds")
    cw.add_argument("--config",type=Path,required=True)
    cw.add_argument("--output-dir",type=Path,default=Path.cwd()/"quantum_analysis_runs")
    ev = commands.add_parser("evidence", help="coordinate independent anomaly and stability evidence")
    ev.add_argument("--model", type=Path, required=True)
    ev.add_argument("--config", type=Path, required=True)
    ev.add_argument("--classical", type=Path)
    ev.add_argument("--system", type=Path)
    ev.add_argument("--output-dir", type=Path, default=Path.cwd()/"quantum_analysis_runs")
    rg = commands.add_parser("rg-stability", help="test supplied beta functions on polynomial relations")
    rg.add_argument("--config", type=Path, required=True)
    rg.add_argument("--system", type=Path)
    rg.add_argument("--relations", type=Path, help="identified relations file from a separate calculation")
    rg.add_argument("--output-dir", type=Path, default=Path.cwd()/"quantum_analysis_runs")
    for action, help_text in (("anomalies", "check gauge consistency in the supported channels"),
                              ("currents", "check or combine specified global currents"),
                              ("discrete", "test one independent Spin x Z_n factor"),
                              ("joint", "screen cyclic subgroups of a product"),
                              ("twisted", "check pure Spin x_{Z2} Z_(2m) Weyl anomalies"),
                              ("match", "compare anomalies for a supplied unbroken cyclic generator")):
        sub = commands.add_parser(action, help=help_text, allow_abbrev=False)
        inputs = sub.add_mutually_exclusive_group(required=True)
        inputs.add_argument("--model", type=Path, help="original model JSON")
        inputs.add_argument("--report", type=Path,
                            help="use the input field table in an existing report, not a broken spectrum")
        sub.add_argument("--allow-unverified-report", action="store_true",
                         help="explicitly accept legacy input reports that have no model_id")
        sub.add_argument("--output-dir", type=Path, default=Path.cwd()/"quantum_analysis_runs")
        if action in ("currents", "anomalies", "discrete"):
            sub.add_argument("--max-weights", type=int, default=20_000)
        if action in ("discrete", "twisted"):
            sub.add_argument("--factor", required=True, help="ID of a declared cyclic factor")
        if action == "joint":
            sub.add_argument("--factors", nargs="+", required=True)
            sub.add_argument("--max-elements", type=int, default=4096)
            sub.add_argument("--max-checks", type=int, default=20_000)
        if action == "match":
            sub.add_argument("--ir-model", type=Path, required=True)
            sub.add_argument("--embedding", type=Path, required=True)
        if action == "currents":
            sub.add_argument("--current-config", type=Path, required=True)
            sub.add_argument("--max-operations", type=int, default=2_000_000)
    args = parser.parse_args(argv)
    try:
        print(json.dumps(_run(args), ensure_ascii=False, indent=2))
        return 0
    except (ValueError, TypeError, KeyError, ArithmeticError, ResourceLimit, OSError, MemoryError, ImportError) as error:
        print(json.dumps({"status": "error", "type": type(error).__name__, "message": str(error)}), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
