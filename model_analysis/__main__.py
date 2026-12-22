# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Command-line entry points for portable Model Analysis."""

from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys
import tempfile

from . import __version__, native
from physics_core.lie import LieGroup, ResourceLimit
from .scope import MODEL_TASKS, UTILITIES, analysis_scope


def _action_arguments(parser, *, required_model=True):
    parser.add_argument("--model", type=Path, required=required_model)
    _resource_arguments(parser)


def _resource_arguments(parser):
    parser.add_argument("--output-dir", type=Path, default=Path.cwd() / "model_analysis_runs")
    parser.add_argument("--max-weights", type=int, default=20000)
    parser.add_argument("--max-monomials", type=int, default=5000)
    parser.add_argument("--max-components", type=int, default=4096)
    parser.add_argument("--max-entries", type=int, default=2_000_000)
    parser.add_argument("--max-rep-dimension", type=int, default=128)
    parser.add_argument("--max-gauge-generators", type=int, default=128)


def main():
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False,
                                     epilog="Model analysis only. Process calculations are disabled.")
    parser.add_argument("--version", action="version", version=__version__)
    parser.add_argument("--backend", choices=("auto", "native", "python"), default="auto")
    sub = parser.add_subparsers(dest="command", required=True)
    group = sub.add_parser("group", help="exact Lie representations")
    group.add_argument("family")
    group.add_argument("rank", type=int)
    group.add_argument("--labels", type=int, nargs="+")
    group.add_argument("--tensor", type=int, nargs="+")
    group.add_argument("--weights", action="store_true")
    group.add_argument("--max-weights", type=int, default=20000)
    analyze = sub.add_parser("analyze", help="fields and derivative-free invariant interactions")
    analyze.add_argument("--model", type=Path, required=True)
    analyze.add_argument("--max-dimension", type=int, default=4)
    analyze.add_argument("--max-weights", type=int, default=20000)
    analyze.add_argument("--max-monomials", type=int, default=5000)
    analyze.add_argument("--output-dir", type=Path, default=Path.cwd() / "model_analysis_runs")
    anomaly = sub.add_parser("anomalies", help="compatibility entry for the optional quantum-analysis package")
    phases = sub.add_parser("symmetries", help="Abelian rephasings, minimal symmetry limits and protected couplings")
    for command in (anomaly, phases):
        command.add_argument("--model", type=Path, required=True)
        command.add_argument("--output-dir", type=Path, default=Path.cwd() / "model_analysis_runs")
        command.add_argument("--max-weights", type=int, default=20000)
    phases.add_argument("--symmetry-config", type=Path)
    phases.add_argument("--quantum", choices=("auto", "off", "required"), default="auto",
                        help="include optional Quantum Analysis checks, skip them or require them")
    phases.add_argument("--max-monomials", type=int, default=20000)
    phases.add_argument("--max-operations", type=int, default=2_000_000)
    phases.add_argument("--max-removed", type=int, default=2)
    phases.add_argument("--max-trials", type=int, default=4096)
    for key, flag in (("classify-cp","cp-config"), ("vacuum-stability","vacuum-config"), ("export-rge","config")):
        task = sub.add_parser(key, help={"classify-cp": "classify CP of a bound action and vacuum",
                              "vacuum-stability":"check a tree-level scalar potential",
                              "export-rge":"export a canonically normalized classical component action"}[key])
        task.add_argument("--model", type=Path, required=True)
        task.add_argument("--"+flag, dest="settings", type=Path, required=key!="export-rge")
        task.add_argument("--output-dir", type=Path, default=Path.cwd() / "model_analysis_runs")
    spurions = sub.add_parser("spurions", help="lowest degree allowed by Abelian rephasings")
    spurions.add_argument("--model", type=Path, required=True)
    spurions.add_argument("--spurion-config", type=Path, required=True)
    spurions.add_argument("--output-dir", type=Path, default=Path.cwd() / "model_analysis_runs")
    for flag, default in (("degree", 12), ("solutions", 256), ("operations", 2_000_000),
                          ("weights", 20_000), ("monomials", 20_000)):
        spurions.add_argument("--max-" + flag, type=int, default=default)
    for name, description in (("parameter-count", "count independent classical local-action parameters"),
                              ("protection", "test which relations follow from connected flavour symmetry"),
                              ("equivalence", "compare covariant fields or fixed local actions"),
                              ("strata", "exact stabilizer jumps along an affine parameter line"),
                              ("multistrata", "dimensional strata of a constrained real parameter family"),
                              ("search-cp", "seek and verify a generalized CP transformation"),
                              ("search-equivalence", "seek and verify a continuous change of basis"),
                              ("cp", "test a specified generalized CP transformation")):
        task = sub.add_parser(name, help=description)
        _action_arguments(task)
        task.set_defaults(max_monomials=20000)
        key = "count" if name == "parameter-count" else name.removeprefix("search-")
        task.add_argument("--" + key + "-config", type=Path,
                          required=name in ("strata", "multistrata", "protection", "search-equivalence"))
        task.add_argument("--max-flavour-generators", type=int, default=64)
        task.add_argument("--max-operations", type=int, default=2_000_000)
        if name in ("equivalence", "search-equivalence"):
            task.add_argument("--right-model", type=Path, required=True)
            task.add_argument("--max-mappings", type=int, default=256)
        if name.startswith("search-"):
            task.add_argument("--max-trials", type=int, default=64)
            task.add_argument("--max-candidates", type=int, default=64)
        if name == "protection":
            task.add_argument("--max-degree", type=int, default=32)
            task.add_argument("--max-terms", type=int, default=5000)
        if name == "multistrata":
            task.add_argument("--max-degree", type=int, default=32)
            task.add_argument("--max-minors", type=int, default=4096)
            task.add_argument("--max-terms", type=int, default=5000)
            task.add_argument("--max-points", type=int, default=32)
        if name == "strata":
            task.add_argument("--max-degree", type=int, default=32)
            task.add_argument("--max-candidates", type=int, default=64)
    flavour = sub.add_parser("flavour", help="exact flavour rotations and continuous stabilizers")
    _action_arguments(flavour)
    flavour.set_defaults(max_monomials=20000)
    flavour.add_argument("--flavour-config", type=Path)
    flavour.add_argument("--max-flavour-generators", type=int, default=64)
    flavour.add_argument("--max-operations", type=int, default=2_000_000)
    lagrangian = sub.add_parser("lagrangian", help="compile the classical renormalizable Lagrangian from a field table")
    _action_arguments(lagrangian)
    breaking = sub.add_parser("break", help="derive a model at specified VEVs or continuous subgroup embedding")
    _action_arguments(breaking)
    breaking.add_argument("--breaking", type=Path, required=True)
    breaking.add_argument("--max-discrete-elements", type=int, default=4096)
    breaking.add_argument("--max-expansion-entries", type=int, default=2_000_000)
    breaking.add_argument("--max-candidates", type=int, default=32)
    spectrum = sub.add_parser("spectrum", help="derive tadpoles, canonical masses and the mass-basis classical action")
    _action_arguments(spectrum, required_model=False)
    spectrum.add_argument("--breaking", type=Path)
    spectrum.add_argument("--broken-model", type=Path)
    spectrum.add_argument("--spectrum-config", type=Path)
    spectrum.add_argument("--max-coordinates", type=int, default=512)
    spectrum.add_argument("--max-discrete-elements", type=int, default=4096)
    spectrum.add_argument("--max-expansion-entries", type=int, default=2_000_000)
    spectrum.add_argument("--max-candidates", type=int, default=32)
    chains = sub.add_parser("chains", help="find verified scalar-VEV chains between independent UV and IR models")
    _resource_arguments(chains)
    chains.add_argument("--uv-model", type=Path, required=True)
    chains.add_argument("--ir-model", type=Path, required=True)
    chains.add_argument("--chain-config", type=Path)
    chains.add_argument("--export-cyclic", metavar="IR_FACTOR", help="export a certified cyclic generator map")
    chains.add_argument("--solution-id", help="solution for --export-cyclic if more than one exists")
    chains.add_argument("--max-embeddings", type=int, default=32)
    chains.add_argument("--max-candidates", type=int, default=16)
    chains.add_argument("--max-nodes", type=int, default=256)
    chains.add_argument("--max-chains", type=int, default=32)
    chains.add_argument("--max-depth", type=int, default=8)
    chains.add_argument("--max-discrete-elements", type=int, default=4096)
    finite = sub.add_parser("finite", help="finite-group representations from portable data")
    finite.add_argument("order", type=int)
    finite.add_argument("catalog_id", type=int)
    finite.add_argument("--data-file", type=Path)
    finite.add_argument("--tensor", type=int, nargs="+")
    tensors = sub.add_parser("tensors", help="exact invariants from explicit generator matrices")
    tensors.add_argument("--input", type=Path, required=True)
    tensors.add_argument("--max-components", type=int, default=4096)
    vac = sub.add_parser("component-vacuum",help="local vacuum search from a canonical component action")
    vac.add_argument("--action", type=Path, required=True)
    vac.add_argument("--config", type=Path, required=True)
    vac.add_argument("--output-dir", type=Path, default=Path.cwd()/"model_analysis_runs")
    inert = sub.add_parser("inert-vacuum", help="classify the Z2-symmetric two-doublet tree potential")
    inert.add_argument("--config", type=Path, required=True)
    inert.add_argument("--output-dir", type=Path, default=Path.cwd() / "model_analysis_runs")
    sub.add_parser("scope", help="list enabled model-analysis tasks and scope restrictions")
    sub.add_parser("backend", help="build and inspect the C backend")
    sub.add_parser("uvbuilder-interface", help="inspect the explicit optional interface")
    args = parser.parse_args()
    if args.command not in MODEL_TASKS + UTILITIES:
        parser.error("Task disabled in model-analysis-only mode.")
    if args.command == "scope":
        print(json.dumps({"version": __version__, **analysis_scope()}, indent=2))
        return 0
    native.configure(args.backend)
    try:
        if args.command == "component-vacuum":
            from physics_core import read_model_document as load_input
            from .component_vacuum import component_vacuum
            report = component_vacuum(load_input(args.action), load_input(args.config))
            args.output_dir.mkdir(parents=True, exist_ok=True)
            dest = Path(tempfile.mkdtemp(prefix=args.command+"-",dir=args.output_dir)).resolve()
            target = dest/(args.command+".json")
            target.write_text(json.dumps(report,ensure_ascii=False,allow_nan=False,indent=2)+"\n",encoding="utf8")
            result = dict(task=args.command,status=report["status"],version=__version__,
                          action_id=report["action_id"],eligible=report["best"] is not None,report_json=str(target))
        elif args.command == "inert-vacuum":
            from physics_core import read_model_document
            from .inert_vacuum import analyze_inert_vacuum
            report = analyze_inert_vacuum(read_model_document(args.config))
            args.output_dir.mkdir(parents=True, exist_ok=True)
            base = Path(tempfile.mkdtemp(prefix="inert-vacuum-", dir=args.output_dir)).resolve()
            out = base/"inert-vacuum.json"
            out.write_text(json.dumps(report, ensure_ascii=False, allow_nan=False, indent=2)+"\n",encoding="utf8")
            note = out.with_suffix(".md")
            lines = ["# Tree-level vacuum for two doublets", "", "This comparison uses the classical potential at the specified parameter point only.", ""]
            lines += [f"- {k} = {report[k]}" for k in ("status","phase","parity","minimum","bounded_from_below")]
            lines.extend("- "+v for v in report["diagnostics"])
            note.write_text("\n".join(lines)+"\n",encoding="utf8")
            result = {k:report[k] for k in ("version","task","status","phase","parity","minimum")}
            result.update(report_json=str(out),report_markdown=str(note))
        elif args.command == "group":
            algebra = LieGroup(args.family, args.rank)
            result = {"family": algebra.family, "rank": algebra.rank,
                      "positive_root_count": algebra.positive_root_count}
            if args.labels is not None:
                result.update(labels=args.labels, dimension=algebra.dimension(args.labels),
                              conjugate=list(algebra.conjugate(args.labels)))
            if args.weights:
                if args.labels is None:
                    raise ValueError("--weights requires --labels.")
                result["weights"] = [{"weight": list(weight), "multiplicity": count}
                                     for weight, count in algebra.weights(args.labels, args.max_weights).items()]
            if args.tensor is not None:
                if args.labels is None:
                    raise ValueError("--tensor requires --labels.")
                result["tensor_product"] = [{"labels": list(label), "multiplicity": count}
                    for label, count in algebra.tensor_product(args.labels, args.tensor, args.max_weights).items()]
            result["backend"] = native.backend_status()
        elif args.command == "finite":
            from physics_core.finite import FiniteGroup
            algebra = FiniteGroup(args.order, args.catalog_id, data_path=args.data_file)
            result = {"order": algebra.order, "catalog_id": algebra.catalog_id,
                      "dimensions": list(algebra.dimensions), "trivial_irrep": algebra.trivial_irrep}
            if args.tensor:
                result["tensor_product"] = algebra.tensor_product(args.tensor)
        elif args.command == "analyze":
            from .analysis import analyze as analyze_model, read_model_document, save_report, source_digest
            document = read_model_document(args.model)
            report = analyze_model(document, max_dimension=args.max_dimension, max_weights=args.max_weights,
                                   max_monomials=args.max_monomials)
            report["source_model_sha256"] = source_digest(document)
            path = save_report(report, args.output_dir)
            result = {"status": report["status"], "report_json": str(path),
                      "report_html": str(path.with_suffix(".html")), "backend": report["backend"]}
        elif args.command in ("classify-cp","vacuum-stability","export-rge"):
            from .component_reports import run_component
            result = run_component(args)
        elif args.command in ("spurions", "parameter-count", "protection", "equivalence", "strata", "cp", "multistrata", "search-cp", "search-equivalence"):
            from .structural_reports import run_structural
            result = run_structural(args)
        elif args.command == "flavour":
            from .analysis import read_model_document
            from .flavour import analyze_flavour
            from .lagrangian import save_lagrangian
            from .render_flavour import write_flavour_markdown
            document = read_model_document(args.model)
            config = read_model_document(args.flavour_config) if args.flavour_config else {}
            if not isinstance(config, dict):
                raise ValueError("Flavour configuration must be a JSON object.")
            keys = ("max_weights", "max_monomials", "max_components", "max_entries", "max_rep_dimension",
                    "max_gauge_generators", "max_flavour_generators", "max_operations")
            report = analyze_flavour(document, config, **{key: getattr(args, key) for key in keys})
            report["backend"] = native.backend_status()
            args.output_dir.mkdir(parents=True, exist_ok=True)
            run = Path(tempfile.mkdtemp(prefix="flavour-", dir=args.output_dir))
            markdown = write_flavour_markdown(report, run/"flavour.md")
            path = save_lagrangian(report, run/"flavour.json")
            result = {"status": report["status"], "report_json": str(path), "report_markdown": str(markdown),
                      "action_dimension": (report["action"] or {}).get("dimension"),
                      "vacuum_dimension": (report["vacuum"] or {}).get("dimension"),
                      "backend": report["backend"]}
        elif args.command in ('anomalies', 'symmetries'):
            from .analysis import read_model_document, normalize_model, source_digest
            from .anomalies import analyze_anomalies
            from .lagrangian import save_lagrangian
            from .render_symmetries import write_symmetry_markdown
            document = read_model_document(args.model)
            if args.command == 'anomalies':
                report = analyze_anomalies(document, max_weights=args.max_weights)
                report.update(structured_input=normalize_model(document), source_model_sha256=source_digest(document))
            else:
                from .symmetries import analyze_symmetries
                config = read_model_document(args.symmetry_config) if args.symmetry_config else {}
                options = {key: getattr(args, key) for key in ('max_weights', 'max_monomials',
                           'max_operations', 'max_removed', 'max_trials')}
                report = analyze_symmetries(document, config, quantum=args.quantum, **options)
            report['backend'] = native.backend_status()
            args.output_dir.mkdir(parents=True, exist_ok=True)
            run = Path(tempfile.mkdtemp(prefix=args.command+'-', dir=args.output_dir))
            markdown = write_symmetry_markdown(report, run / (args.command+'.md'))
            path = save_lagrangian(report, run / (args.command+'.json'))
            result = {'status': report['status'], 'report_json': str(path), 'report_markdown': str(markdown),
                      'gauge_anomalies': report.get('gauge_anomalies', report)['status'],
                      'backend': report['backend']}
        elif args.command == 'chains':
            from .analysis import read_model_document
            from .lagrangian import save_lagrangian
            from .chains import find_breaking_chains
            if args.solution_id is not None and args.export_cyclic is None:
                raise ValueError("--solution-id requires --export-cyclic.")
            from .render_chains import write_chains_markdown
            configuration = read_model_document(args.chain_config) if args.chain_config else {}
            options = {key: getattr(args, key) for key in ('max_embeddings', 'max_candidates', 'max_nodes',
                       'max_chains', 'max_depth', 'max_entries', 'max_rep_dimension', 'max_gauge_generators',
                       'max_weights', 'max_discrete_elements', 'max_monomials', 'max_components')}
            report = find_breaking_chains(read_model_document(args.uv_model), read_model_document(args.ir_model),
                                          configuration, **options)
            args.output_dir.mkdir(parents=True, exist_ok=True)
            run = Path(tempfile.mkdtemp(prefix='chains-', dir=args.output_dir))
            path = save_lagrangian(report, run/'chains.json')
            markdown = write_chains_markdown(report, run/'chains.md')
            result = {'status': report['status'], 'chains_json': str(path), 'chains_markdown': str(markdown),
                      'verified_chains': len(report['chains']), 'scope': report['scope'], 'backend': report['backend']}
            if args.export_cyclic is not None:
                from .chain_export import export_cyclic_embedding
                try:
                    mapping = export_cyclic_embedding(report, args.export_cyclic, solution_id=args.solution_id,
                                                      max_elements=args.max_discrete_elements)
                except (ValueError, ResourceLimit) as exc:
                    raise ValueError(f"Chains saved at {path}. Cyclic export unavailable. {exc}") from exc
                result["embedding_json"] = str(save_lagrangian(mapping.to_report(), run/"embedding.json"))
                result["embedding_id"] = mapping.embedding_id
        elif args.command == 'spectrum':
            from .analysis import read_model_document
            from .lagrangian import save_lagrangian
            from .spectrum import analyze_spectrum, spectrum_model
            from .render_spectrum import write_spectrum_latex
            if args.broken_model and (args.model or args.breaking):
                raise ValueError('Use either --broken-model or both --model and --breaking.')
            configuration = read_model_document(args.spectrum_config) if args.spectrum_config else {}
            spectrum_options = {'max_coordinates': args.max_coordinates,
                                'max_expansion_entries': args.max_expansion_entries}
            if args.broken_model:
                report = analyze_spectrum(read_model_document(args.broken_model), configuration, **spectrum_options)
            else:
                if not args.model or not args.breaking:
                    raise ValueError('spectrum needs --broken-model or both --model and --breaking.')
                options = {key: getattr(args, key) for key in ('max_weights', 'max_monomials', 'max_components',
                           'max_entries', 'max_rep_dimension', 'max_gauge_generators', 'max_discrete_elements', 'max_candidates')}
                report = spectrum_model(read_model_document(args.model), read_model_document(args.breaking),
                                        configuration, **spectrum_options, **options)
            args.output_dir.mkdir(parents=True, exist_ok=True)
            run = Path(tempfile.mkdtemp(prefix='spectrum-', dir=args.output_dir))
            path = save_lagrangian(report, run / 'spectrum.json')
            latex = write_spectrum_latex(report, run / 'spectrum.tex')
            result = {'status': report['status'], 'spectrum_json': str(path), 'spectrum_tex': str(latex),
                      'stationarity': report['stationarity']['status'],
                      'vacuum_assessment': report['vacuum_assessment']['status'],
                      'basis_status': {key: value['status'] for key, value in report['mass_basis'].items()},
                      'backend': report['backend']}
        elif args.command in ("lagrangian", "break"):
            from .analysis import read_model_document
            from .lagrangian import compile_lagrangian, save_lagrangian
            document = read_model_document(args.model)
            options = {key: getattr(args, key) for key in ('max_weights', 'max_monomials', 'max_components',
                       'max_entries', 'max_rep_dimension', 'max_gauge_generators')}
            if args.command == 'lagrangian':
                from .render_lagrangian import write_latex
                report = compile_lagrangian(document, **options)
                name = 'lagrangian'
                summary = {'local_terms': len(report['local_terms'])}
            else:
                from .breaking import break_model
                from .render_breaking import write_breaking_latex as write_latex
                report = break_model(document, read_model_document(args.breaking), **options,
                                     max_discrete_elements=args.max_discrete_elements,
                                     max_expansion_entries=args.max_expansion_entries,
                                     max_candidates=args.max_candidates)
                name = 'broken_model'
                symmetry = report.get('residual_symmetry', {}).get('continuous', {})
                summary = {'unbroken_gauge_dimension': symmetry.get('gauge_dimension'),
                           'broken_gauge_dimension': symmetry.get('broken_gauge_dimension')}
            args.output_dir.mkdir(parents=True, exist_ok=True)
            run = Path(tempfile.mkdtemp(prefix=name+'-', dir=args.output_dir))
            path = save_lagrangian(report, run / (name+".json"))
            latex = write_latex(report, run / (name+".tex"))
            result = {"status": report["status"], name+"_json": str(path), name+"_tex": str(latex),
                      **summary, "backend": report["backend"]}
        elif args.command == "tensors":
            from .analysis import read_model_document
            from physics_core.schema import check_keys
            from physics_core.tensors import invariant_tensors
            data = read_model_document(args.input)
            check_keys(data, {"generators", "dimensions", "exchanges", "metadata"}, "Tensor input")
            result = invariant_tensors(data["generators"], data["dimensions"],
                                       exchanges=data.get("exchanges", ()), max_components=args.max_components)
        elif args.command == "uvbuilder-interface":
            from .adapters.uvbuilder import interface_description
            result = interface_description()
        elif args.command == "backend":
            result = native.backend_status(load=True)
        else:
            parser.error("No handler for the requested model analysis task.")
        print(json.dumps(result, ensure_ascii=False, indent=2))
        return 0
    except (ValueError, TypeError, KeyError, ArithmeticError, ResourceLimit, OSError, MemoryError, ImportError) as error:
        print(json.dumps({"status": "error", "type": type(error).__name__, "message": str(error)}), file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
