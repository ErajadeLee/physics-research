# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Inspect shared model identity, exact representations and backend capabilities."""
import argparse
import json
from pathlib import Path
import sys

from . import __version__, Model, Basis, ParameterPoint, read_model_document, LieGroup, ResourceLimit, native


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument("--backend", choices=("auto", "native", "python"), default="auto")
    tasks = parser.add_subparsers(dest="task", required=True)
    tasks.add_parser("scope", help="available common operations")
    tasks.add_parser("backend", help="probe the shared C99 backend")
    model = tasks.add_parser("model", help="normalize fields and compute a reproducible model ID")
    model.add_argument("--model", type=Path, required=True)
    for name in ("basis", "point"):
        task = tasks.add_parser(name, help="inspect the canonical basis" if name == "basis" else "identify exact parameter bindings")
        task.add_argument("--model", type=Path, required=True)
        task.add_argument("--max-generators", type=int, default=4096)
        if name == "point":
            task.add_argument("--config", type=Path, required=True)
    for name, help_text in (("contract", "contract sparse tensors with explicit index dimensions"),
                            ("quadratic-box", "certify quadratic minimization on a bounded box"),
                            ("orthant2", "minimize a quadratic on the nonnegative quadrant"),
                            ("real-solve", "solve exact real polynomial constraints"),
                            ("minimum-degree", "minimum nonnegative integer degree under equalities and congruences"),
                            ("differential", "test directional derivatives modulo a polynomial ideal")):
        cmd = tasks.add_parser(name, help=help_text)
        cmd.add_argument("--config", type=Path, required=True)
    spectrum = tasks.add_parser("background-spectrum", help="evaluate the spectrum of an exported component action")
    spectrum.add_argument("--action", type=Path, required=True)
    spectrum.add_argument("--config", type=Path, required=True)
    relations = tasks.add_parser("relations", help="reduce polynomial queries modulo exact parameter relations")
    relations.add_argument("--config", type=Path, required=True)
    relations.add_argument("--max-degree", type=int, default=32)
    relations.add_argument("--max-terms", type=int, default=5000)
    relations.add_argument("--max-operations", type=int, default=200000)
    group = tasks.add_parser("group", help="dimension and conjugate of a simple Lie algebra representation")
    group.add_argument("family")
    group.add_argument("rank", type=int)
    group.add_argument("--labels", nargs="+", type=int, required=True)
    args = parser.parse_args()
    try:
        native.configure(args.backend)
        if args.task == "model":
            result = Model.from_file(args.model).to_report()
        elif args.task in ("basis", "point"):
            basis = Basis(Model.from_file(args.model), max_generators=args.max_generators)
            result = (basis.to_report() if args.task == "basis" else
                      ParameterPoint(basis, read_model_document(args.config)).to_report())
        elif args.task == "contract":
            from .contractions import analyze_contraction
            result = analyze_contraction(read_model_document(args.config))
        elif args.task == "background-spectrum":
            from .background import background_spectrum
            result = background_spectrum(read_model_document(args.action), read_model_document(args.config))
        elif args.task == "quadratic-box":
            from .minimize import quadratic_box
            result = quadratic_box(read_model_document(args.config))
        elif args.task == "orthant2":
            from .orthant2 import minimize_orthant2
            result = minimize_orthant2(**read_model_document(args.config))
            result.update(task=args.task, version=__version__)
        elif args.task == "real-solve":
            from .real_algebra import analyze_real_solve
            result = analyze_real_solve(read_model_document(args.config))
        elif args.task == "minimum-degree":
            from .integer_minimum import minimum_degree
            result = minimum_degree(**read_model_document(args.config))
            result.update(task=args.task, version=__version__)
        elif args.task == "differential":
            from .differential import analyze_differential
            result = analyze_differential(read_model_document(args.config))
        elif args.task == "relations":
            from .algebra import analyze_relations
            result = analyze_relations(read_model_document(args.config), max_degree=args.max_degree,
                                       max_terms=args.max_terms, max_operations=args.max_operations)
            result["version"] = __version__
        elif args.task == "group":
            g = LieGroup(args.family, args.rank)
            result = {"family": g.family, "rank": g.rank, "labels": args.labels,
                      "dimension": g.dimension(args.labels), "conjugate": list(g.conjugate(args.labels))}
        elif args.task == "backend":
            result = native.backend_status(load=True)
        else:
            result = {"version": __version__, "commands": list(tasks.choices),
                      "schema": 2, "legacy_input": True, "native_optional": True,
                      "model_analysis_required": False, "quantum_analysis_required": False}
        print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))
        return 0
    except (ValueError, KeyError, TypeError, OSError, ArithmeticError, ResourceLimit, MemoryError, ImportError) as error:
        print(json.dumps({"status": "error", "type": type(error).__name__, "message": str(error)}), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
