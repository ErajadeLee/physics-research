# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Generate, inspect and evolve one-loop systems independently."""
import argparse
import json
from pathlib import Path
import sys
import tempfile
from physics_core import Model, ResourceLimit, read_model_document, native, attach_relations
from . import __version__
from .render import equations
from .system import attach_system


def run(args):
    if args.command == "scope":
        return dict(version=__version__, commands=["gauge","matter","evolve","events","rg-stability","thresholds"],
                    required_packages=["physics_core"], symbolic_extra=["matter","rg-stability","evolve","events","thresholds"],
                    automatic_loop_orders=[1], threshold_matching="explicit_maps_only", phenomenology_enabled=False)
    native.configure(args.backend)
    config = read_model_document(args.config) if args.config else {}
    fmt = equations
    if args.command == "gauge":
        from .gauge import generate_gauge
        data = generate_gauge(Model.from_file(args.model), config)
    elif args.command == "thresholds":
        from .thresholds import evolve_thresholds
        data = evolve_thresholds(config)
        def fmt(report):
            return "\n".join(["# Piecewise RG evolution","", "Matching maps are supplied by the user.",
                              "", "Status = "+report["status"], "Completed matches = "+str(len(report["matches"])),
                              *map(str,report["diagnostics"]), ""])
    elif args.command == "matter":
        from .matter import generate_matter
        if not args.config and not args.action:
            raise ValueError("Supply --action or --config.")
        data = generate_matter(config, action=read_model_document(args.action) if args.action else None)
    else:
        generated = None
        if args.system:
            generated = read_model_document(args.system)
            config = attach_system(config, generated)
        if args.command == "events":
            from .events import locate_events, events_markdown
            data = locate_events(config)
            fmt = events_markdown
        elif args.command == "evolve":
            from .evolution import evolve, evolution_markdown
            data = evolve(config)
            fmt = evolution_markdown
        else:
            from .rg_stability import analyze_rg_stability, rg_markdown
            if args.relations:
                config = attach_relations(config, read_model_document(args.relations))
            data = analyze_rg_stability(config)
            fmt = rg_markdown
        if generated:
            data["input_system_id"] = generated["system_id"]
    root = args.output_dir
    root.mkdir(parents=True, exist_ok=True)
    folder = Path(tempfile.mkdtemp(prefix=args.command+"-", dir=root)).resolve()
    path = folder/(args.command+".json")
    note = path.with_suffix(".md")
    path.write_text(json.dumps(data, ensure_ascii=False, allow_nan=False, indent=2)+"\n", encoding="utf8")
    note.write_text(fmt(data), encoding="utf8")
    keys = ("status","task","model_id","system_id","relations_id","invariant","final","coefficients","reason")
    return {**{k:data[k] for k in keys if k in data}, "version":__version__,
            "report_json":str(path), "report_markdown":str(note)}


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--version",action="version",version=__version__)
    parser.add_argument("--backend",choices=("auto","python","native"),default="auto")
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("scope")
    for name in ("gauge","matter","evolve","events","rg-stability","thresholds"):
        p = commands.add_parser(name, allow_abbrev=False)
        p.add_argument("--config", type=Path, required=name in {"evolve","events","rg-stability","thresholds"})
        p.add_argument("--output-dir", type=Path, default=Path.cwd()/"physics_rge_runs")
        if name == "gauge":
            p.add_argument("--model", type=Path, required=True)
        if name == "matter":
            p.add_argument("--action", type=Path)
        if name in {"evolve","events","rg-stability"}:
            p.add_argument("--system", type=Path)
        if name == "rg-stability":
            p.add_argument("--relations",type=Path)
    try:
        print(json.dumps(run(parser.parse_args(argv)),ensure_ascii=False,allow_nan=False,indent=2))
        return 0
    except (ValueError,TypeError,KeyError,ArithmeticError,OSError,ImportError,MemoryError,ResourceLimit) as e:
        print(json.dumps({"status":"error","type":type(e).__name__,"message":str(e)}),file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
