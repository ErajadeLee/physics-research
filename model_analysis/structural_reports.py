# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""CLI reports for structural comparisons, symmetry enhancement and specified CP."""
from pathlib import Path
import json
import tempfile

from physics_core import Model, native, read_model_document
from .lagrangian import save_lagrangian


def _format(value):
    if value is None:
        return "Undetermined"
    if value is True:
        return "Yes"
    if value is False:
        return "No"
    return str(value).replace("|", "&#124;").replace("\n", " ").replace("\r", " ").replace("<", "&lt;")


def _table(rows):
    return ["| Check | Result |", "| --- | --- |",
            *[f"| {k} | {_format(v)} |" for k, v in rows], ""]


def _payload(data):
    text = json.dumps(data, ensure_ascii=False, indent=2)
    return ["~~~json", text.replace("~~~", "\\u007e\\u007e\\u007e"), "~~~", ""]


def render(report):
    name = report["task"]
    title = {"parameter_count": "Independent real parameters", "spurions": "Lowest allowed degree in explicit symmetry-breaking parameters",
             "protection": "Parameter relations imposed by classical continuous symmetries", "strata": "Continuous symmetries along a parameter line", "cp": "Specified generalized CP transformation",
             "equivalence": "Model equivalence", "multistrata": "Continuous symmetry strata across parameter space",
             "search_cp": "Generalized CP search", "search_equivalence": "Search for continuous changes of basis"}[name]
    status = report["status"]
    lines = ["# "+title, "", f"Calculation status · **{status}**", "",
             f"Input model ID · `{report['model_id']}`", ""]
    if status != "complete":
        lines += ["The calculation is incomplete. Other solutions or symmetries may exist.", ""]
    if name == "parameter_count":
        lines += _table([("Independent real coordinates", report.get("real_parameters")),
                         ("Dimension of allowed basis transformations", report.get("basis_dimension")),
                         ("Generic stabilizer dimension", report.get("generic_stabilizer_dimension")),
                         ("Generic orbit dimension", report.get("orbit_dimension")),
                         ("Physical parameter count", report.get("physical_parameters")),
                         ("Bounds on the physical parameter count", report.get("physical_parameters_bounds"))])
        lines += ["The count covers the selected action and basis blocks. It excludes realification of complex scalars and mixing of fields with their conjugates. The generic dimension does not distinguish masses, mixing angles and phases.", ""]
    elif name == "spurions":
        lines += ["Rephasing selection rules constrain the degree in an analytic expansion. They neither guarantee a nonzero term nor determine the loop order. "
                  "The prefix ~ denotes the complex conjugate of the coefficient.", ""]
        for target in report.get("targets", []):
            lines += ["## " + _format(target["id"]), ""]
            for key, title in (("action", "Classical action"), ("vacuum", "Specified nonzero background")):
                if key == "vacuum" and not report.get("vev_fields"):
                    continue
                row = target[key]
                lines += ["### " + title, ""] + _table([
                    ("Verdict", row["status"]), ("Constant term forbidden", row.get("protected_at_zero")),
                    ("Lowest allowed total degree", row.get("minimum_degree")),
                    ("All lowest-degree combinations listed", row.get("solutions_complete"))])
                if row.get("monomials"):
                    lines += _payload(row["monomials"])
    elif name == "protection":
        captions = {"protected": "Continuous symmetries enforce all listed nontrivial relations",
                    "partly_protected": "Evidence supports protection of some relations", "empty": "Empty parameter domain",
                    "identity": "Identities only", "not_established": "No evidence of protection by the continuous symmetries tested",
                    "undetermined": "Undetermined"}
        lines += _table([("Conclusion", captions[report["verdict"]]),
                         ("Increase in common continuous symmetry dimension", report.get("dimension_gain")),
                         ("Constraints from reapplying the generators", report.get("enforced_relations")),
                         ("Real point", report.get("witness"))])
        lines += ["Only variations within the selected parameter family were tested. Quantum corrections, vacuum properties and discrete transformations require separate analysis.", ""]
        if report.get("checks"):
            lines += ["## Evidence by relation", ""] + _payload(report["checks"])
    elif name in ("search_cp", "search_equivalence"):
        outcome = {"found": "Found and verified", "undetermined": "Undetermined", "inequivalent": "Proven inequivalent within scope"}
        lines += _table([("Verdict", outcome.get(report.get("verdict"))),
                         ("Method", report.get("method") or report.get("reason") or "No verifiable transformation found")])
        if report.get("witness") is not None:
            lines += ["## Transformation verified term by term", ""] + _payload(report["witness"])
        verification = report.get("verification") or {}
        keys = ("canonical_cp_invariant", "cp_invariant", "vacuum_invariant", "verdict", "reason")
        if verification:
            lines += ["## Independent verification", ""] + _table([(key, verification[key]) for key in keys if key in verification])
        lines += ["A finite search can miss a continuous basis transformation or a generalized CP symmetry.", ""]
    elif name == "multistrata":
        domain = report.get("domain_status")
        description = {"witnessed": "Real point found", "empty": "Proven empty",
                       "unknown": "Existence of a real point remains open"}.get(domain, "Incomplete")
        lines += _table([("Real parameters", ", ".join(report.get("real_symbols", []))),
                         ("Parameter domain", description),
                         ("Rank upper bound", "Not applicable" if domain == "empty" else report.get("rank_upper_bound")),
                         ("Remaining independent real coordinates", len(report.get("independent_symbols") or []))])
        if report.get("independent_symbols"):
            lines += ["At each parameter point, the dimension counts continuous symmetries common to all values of the remaining independent coefficients.", ""]
        if report.get("strata"):
            lines += ["## Rank and dimension", "", "All polynomials in the equations column must vanish. At least one entry in the nonzero column must be nonzero. A blank column adds no condition.", "",
                      "| Rank | Dimension | Equations | Nonzero | Real point |", "| --- | --- | --- | --- | --- |"]
            for row in report["strata"]:
                def cell(key):
                    terms = row.get(key) or []
                    return ", ".join("`"+_format(v)+"`" for v in terms) if terms else "—"
                status_text = {"witnessed": "Verified", "unknown": "Unknown", "empty": "Empty"}.get(row.get("real_status"), "Unknown")
                lines.append(f"| {row['rank']} | {row['dimension']} | {cell('equations')} | {cell('nonzero_any')} | {status_text} |")
            lines += ["", "Strata with unresolved real feasibility give conditional results only. The upper bound may exceed the maximum rank attainable over the reals.", ""]
        if report.get("points"):
            lines += ["## Checks at specified points", ""] + _payload([{k: row.get(k) for k in ("values", "rank", "dimension", "point_id")} for row in report["points"]])
    elif name == "equivalence":
        verdict = {"equivalent": "Equivalence map verified", "inequivalent": "Inequivalent within scope",
                   "undetermined": "Undetermined"}.get(report.get("verdict"))
        lines += [f"Second model ID · `{report['right_model_id']}`", ""]
        lines += _table([("Scope", "Field content and group representations" if report["mode"] == "structure" else "Local action at the specified parameter values"),
                         ("Verdict", verdict), ("Reason", report.get("reason"))])
        if report.get("witness") is not None:
            lines += ["## Verified map", ""] + _payload(report["witness"])
        lines += ["Field table isomorphism covers only the specified groups and representations. A finite search may miss a continuous change of basis.", ""]
    elif name == "cp":
        lines += _table([("Canonical CP preserves the action", report.get("canonical_cp_invariant")),
                         ("Specified CP preserves the action", report.get("cp_invariant")),
                         ("Specified vacuum preserves the transformation", report.get("vacuum_invariant"))])
        if report.get("cp_square") is not None:
            lines += ["## Applying CP twice", ""] + _payload(report["cp_square"])
        lines += ["The verdict applies to the specified transformation and conventions. A failed test leaves other generalized CP transformations open.", ""]
    else:
        common, generic = report.get("common") or {}, report.get("generic") or {}
        lines += _table([("Parameter", report.get("parameter")), ("Dimension of symmetries shared by the entire family", common.get("dimension")),
                         ("Dimension at a generic point", generic.get("dimension")),
                         ("Generic rank", generic.get("rank"))])
        if report.get("independent_symbols") and report.get("independent_mode") == "common":
            count = len(report["independent_symbols"])
            lines += [f"At each parameter value, the calculation finds continuous symmetries shared by all values of the remaining {count} independent real coefficients.", ""]
        if report.get("special_points"):
            lines += ["## Points of enhanced dimension", "", "| Parameter value | Rank drop | Dimension | Lie algebra |",
                      "| --- | --- | --- | --- |"]
            for point in report["special_points"]:
                lie = point["action"].get("lie_algebra")
                lines.append(f"| {_format(point['value'])} | {point['rank_drop']} | {point['dimension']} | {_format(lie)} |")
            lines += [""]
        elif status == "complete":
            lines += ["The dimension of the continuous symmetry never increases along this line.", ""]
        lines += ["These conclusions concern dimension changes within the specified real affine family. Changes of Lie algebra type at fixed dimension require separate checks.", ""]
    if report.get("diagnostics"):
        lines += ["## Diagnostics", ""] + ["- "+_format(d) for d in report["diagnostics"]] + [""]
    return "\n".join(lines + ["## Scope", ""] + _payload(report.get("scope", {})))


def run_structural(args):
    name = args.command
    config_key = {"parameter-count": "count", "spurions": "spurion"}.get(name, name.removeprefix("search-"))
    path = getattr(args, config_key+"_config")
    config = read_model_document(path) if path else {}
    if not isinstance(config, dict):
        raise ValueError("The task configuration must be a JSON object.")
    model = Model.from_file(args.model)
    limits = {k: v for k, v in vars(args).items() if k.startswith("max_")}
    if name == "parameter-count":
        from .parameter_count import analyze_parameter_count
        report = analyze_parameter_count(model, config, **limits)
        summary = {k: report.get(k) for k in ("real_parameters", "physical_parameters", "physical_parameters_bounds")}
    elif name == "spurions":
        from .spurions import analyze_spurions
        report = analyze_spurions(model, config, **limits)
        summary = {"targets": [{"id": t["id"], "action": t["action"].get("minimum_degree"),
                                "vacuum": t["vacuum"].get("minimum_degree")} for t in report["targets"]]}
    elif name == "protection":
        from .protection import analyze_protection
        report = analyze_protection(model, config, **limits)
        summary = {k: report.get(k) for k in ("verdict", "dimension_gain", "relations_id")}
    elif name in ("search-cp", "search-equivalence"):
        from .basis_search import search_cp, search_equivalence
        report = (search_cp(model, config, **limits) if name == "search-cp" else
                  search_equivalence(model, Model.from_file(args.right_model), config, **limits))
        summary = {"verdict": report["verdict"]}
    elif name == "multistrata":
        from .multistrata import analyze_multistrata
        report = analyze_multistrata(model, config, **limits)
        summary = {"rank_upper_bound": report.get("rank_upper_bound"), "domain_status": report.get("domain_status"),
                   "witnessed_dimensions": [row["dimension"] for row in report.get("strata", [])
                                            if row["real_status"] == "witnessed"],
                   "dimensions": [row["dimension"] for row in report.get("strata", [])]}
    elif name == "equivalence":
        from .equivalence import compare_models
        report = compare_models(model, Model.from_file(args.right_model), config, **limits)
        summary = {"verdict": report["verdict"], "mode": report["mode"]}
    elif name == "cp":
        from .generalized_cp import analyze_cp
        report = analyze_cp(model, config, **limits)
        summary = {key: report.get(key) for key in ("cp_invariant", "canonical_cp_invariant", "vacuum_invariant")}
    else:
        from .strata import analyze_strata
        report = analyze_strata(model, config, **limits)
        summary = {"generic_dimension": (report.get("generic") or {}).get("dimension"),
                   "special_values": [p["value"] for p in report.get("special_points", [])]}
    report["backend"] = native.backend_status()
    markdown = render(report)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix=name+"-", dir=args.output_dir))
    output = save_lagrangian(report, run/(name+".json"))
    if report.get("relation_record"):
        path = output.with_name("relations.json")
        path.write_text(json.dumps(report["relation_record"], ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
        summary["relations_json"] = str(path.resolve())
    md = output.with_suffix(".md")
    md.write_text(markdown, encoding="utf-8")
    return dict(status=report["status"], model_id=model.model_id, report_json=str(output),
                report_markdown=str(md), backend=report["backend"], **summary)
