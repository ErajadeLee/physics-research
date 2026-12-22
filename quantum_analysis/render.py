# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Lightweight Markdown reporting, with channel-level and per-field evidence."""
from html import escape
from pathlib import Path


def _safe(text):
    result = escape(" ".join(str(text).split()))
    for char in ("\\", "|", "*", "_", "$", chr(96), "[", "]"):
        result = result.replace(char, "\\"+char)
    return result


def _charges(entries):
    return ", ".join(f"{_safe(f)} = {_safe(q)}" for f, q in entries.items()) or "all zero"


def _contributions(item):
    return ", ".join(f"{_safe(e['field'])} = {e['value'] if e['value'] is not None else 'unknown'}"
                     for e in item["contributions"]) or "No chiral fermions"


def _phase_values(item):
    return " | ".join("unknown" if item[k] is None else str(item[k])
                      for k in ("numerator", "modulus", "value", "phase_turns"))


def _checks(lines, report):
    states = {"passed": "All tested coefficients vanish.", "failed": "At least one coefficient is nonzero.",
              "partial": "Some checks are incomplete."}
    lines.extend([f"**{states[report['status']]}**", ""])
    if "charges" in report:
        lines.extend(["The multiplets have charges " + _charges(report["charges"]) + ".", ""])
    if report["checks"]:
        lines.extend(["| Channel | Group factors | Total coefficient | Contributions by field |",
                      "| --- | --- | ---: | --- |"])
    for item in report["checks"]:
        channels = " × ".join(_safe(f) for f in item["factors"]) or "Gravity"
        total = "unknown" if item["value"] is None else item["value"]
        lines.append(f"| {_safe(item['kind'])} | {channels} | {total} | {_contributions(item)} |")
    if not report["checks"]:
        lines.append("This model has no gauge channels supported by this version.")
    lines.append("")
    if report["diagnostics"]:
        lines.extend(["Coverage gaps and diagnostics", ""])
        lines.extend("- "+_safe(d) for d in report["diagnostics"])
        lines.append("")


def _discrete(lines, report):
    states = {"passed": "All listed residues vanish.", "failed": "At least one residue is nonzero.",
              "partial": "Some checks are incomplete."}
    role = "gauge" if report["role"] == "gauge" else "global"
    lines.extend([f"The {role} symmetry factor {_safe(report['factor'])} has order {report['order']}.", "",
                  f"**{states[report['status']]}**", ""])
    if report["checks"]:
        lines.extend(["| Channel | Factors | Numerator | Modulus | Residue | Phase (turns) | Numerators by field |",
                      "| --- | --- | ---: | ---: | ---: | ---: | --- |"])
    for item in report["checks"]:
        factors = " × ".join(_safe(f) for f in item["factors"])
        lines.append(f"| {_safe(item['kind'])} | {factors} | {_phase_values(item)} | {_contributions(item)} |")
    if report["fermions"]:
        lines.extend(["", "## Fermion charges and multiplicities", "",
                      "| Field | Chirality | Discrete charge | Integer U(1) charges | Total multiplicity |",
                      "| --- | --- | ---: | --- | ---: |"])
        for f in report["fermions"]:
            chirality = {1: "Left", -1: "Right", None: "Unsupported"}[f["sign"]]
            charges = _charges(f["Q"]) if f["Q"] else "None"
            lines.append(f"| {_safe(f['field'])} | {chirality} | {f['s']} | {charges} | {f['copies']} |")
    if report["diagnostics"]:
        lines.extend(["", "**Incomplete coverage**", ""])
        lines.extend("- " + _safe(d) for d in report["diagnostics"])
    lines.extend(["", "## Scope", "",
                  "The calculation assumes an ordinary four-dimensional spin manifold with a cyclic group "
                  "independent of fermion parity. Left-handed Weyl fermions enter with a positive sign and "
                  "right-handed ones with a negative sign. Counts include flavor multiplicities and spectator "
                  "representation dimensions. Each Dirac field counts as two left-handed Weyl fields.", "",
                  "The two spin and cyclic symmetry indices test the cubic and mixed gravitational terms. "
                  "Mixed anomalies with continuous gauge groups are tested only on selected product backgrounds "
                  "with unit instantons on the simply connected cover, integer fluxes or three-dimensional lens spaces. "
                  "These necessary conditions do not cover all backgrounds or group quotients."])
    units = report["scope"]["u1_charge_units"]
    if units:
        lines.extend(["", "The U(1) charge units are " + _charges(units) + ". "
                      "Physics Core infers unspecified units from the field spectrum. "
                      "The results assume this charge lattice."])
    if role == "global":
        lines.extend(["", "A nonzero index may obstruct gauging this global symmetry. "
                      "It does not by itself invalidate the existing gauge theory."])
    lines.extend(["", "Only the supplied fermions contribute. The calculation excludes additional cancellation "
                  "mechanisms. It does not test the continuous gauge group itself, other mixed discrete anomalies "
                  "or diagonal quotients of spin and internal symmetries.", "",
                  "See [Hsieh, Eqs. 2.31–2.32](https://arxiv.org/abs/1808.02881)"
                  " and [García-Etxebarria and Montero, Eqs. 4.2, 4.5 and 4.19](https://arxiv.org/abs/1808.00009)."])


def _restrictions(lines, report):
    labels = {"passed": "All listed channels vanish.", "failed": "At least one channel is nonzero.",
              "partial": "Some checks are incomplete.", "matched": "All listed phases match.",
              "mismatched": "At least one phase differs."}
    lines.extend(["**"+labels[report["status"]]+"**", ""])
    if report["task"] == "joint":
        lines.extend(["The selected factors are " + ", ".join(map(_safe, report["factors"])) + ". "
                      f"Of the {report['subgroups_tested']} nontrivial cyclic subgroups tested, "
                      f"{report['failed_subgroups']} have at least one nonzero channel.", "",
                      "| Generator | Subgroup order | Subgroup type | Result | Nonzero phases (turns) |",
                      "| --- | ---: | --- | --- | --- |"])
        for item in report["subgroups"]:
            nonzero = ", ".join(_safe(c["kind"])+
                               ("("+",".join(_safe(k) for k in c["factors"][:-1])+")" if len(c["factors"]) > 1 else "")+
                               " = "+c["phase_turns"] for c in item["checks"] if c["status"] == "failed")
            kind = "Diagonal" if item["diagonal"] else "Single factor"
            lines.append(f"| {_charges(item['generator'])} | {item['order']} | {kind} | "
                         f"{labels[item['status']]} | {nonzero or '—'} |")
        lines.extend(["", "The test uses one generator per cyclic subgroup and includes the specified mixed "
                      "continuous gauge backgrounds. Anomalies on more general product-group backgrounds "
                      "may remain even if all these checks pass."])
    elif report["task"] == "twisted":
        lines.extend([f"The internal factor {_safe(report['factor'])} has order {report['order']} with "
                      f"m = {report['m']}. The central element of order two equals fermion parity. "
                      "The test checks charge parity for every field.", "",
                      "| Spin index | Numerator | Modulus | Residue | Phase (turns) |",
                      "| --- | ---: | ---: | ---: | ---: |"])
        for item in report["checks"]:
            lines.append(f"| {_safe(item['kind'])} | {_phase_values(item)} |")
        lines.extend(["", "Both indices must vanish, though they may be related. Other groups enter only "
                      "through representation dimensions. Their mixed anomalies remain untested.",
                      "", "See [Hsieh, Eqs. 2.49–2.50](https://arxiv.org/abs/1808.02881)."])
    else:
        lines.extend(["The IR model ID is " + _safe(report["ir_model_id"]) + ".", "",
                      "The residual generator " + _safe(report["embedding"]["ir_factor"]) + " maps to "
                      + _charges(report["embedding"]["uv_generator"]) + ". "
                      + f"It has order {report['order']} and uses the structure {_safe(report['scope']['structure'])}.", "",
                      "| Channel | Factors | Restricted UV phase | IR phase | Difference (mod 1) | Result |",
                      "| --- | --- | ---: | ---: | ---: | --- |"])
        for item in report["checks"]:
            values = " | ".join(item[k] or "unknown" for k in ("uv_phase_turns", "ir_phase_turns", "difference_turns"))
            lines.append("| "+_safe(item["kind"])+" | "+" × ".join(map(_safe, item["factors"]))+
                         " | "+values+" | "+labels[item["status"]]+" |")
        lines.extend(["", "Matching means that the two fermion spectra have equal phases on the specified "
                      "backgrounds. Both phases can be nonzero. The calculation does not derive a symmetry-breaking "
                      "vacuum or a low-energy spectrum. It omits Wess–Zumino terms and topological sectors."])
    if report["diagnostics"]:
        lines.extend(["", "**Incomplete coverage**", ""])
        lines.extend("- "+_safe(message) for message in report["diagnostics"])
    lines.extend(["", "Phases are measured in turns. The JSON report includes numerators by field, symmetry roles, "
                  "assumptions and scope. A nonzero index for a global symmetry does not by itself invalidate "
                  "the gauge theory."])


def write_markdown(report, path):
    gauge = report["task"] == "anomalies"
    topic = {"anomalies": "Gauge anomalies", "discrete": "Anomalies of an independent cyclic group",
             "joint": "Anomaly restrictions for products of cyclic groups", "twisted": "Anomalies of a twisted spin structure",
             "match": "Anomaly matching for a residual cyclic subgroup"}.get(report["task"], "Mixed anomalies of candidate global currents")
    lines = [f"# Quantum Analysis {report['version']} · {topic}", "",
             f"Model ID {_safe(report['model_id'])}", ""]
    if "input_report" in report:
        lines.extend(["This test uses the input field table from the upstream report. "
                      "Supply the broken-phase spectrum separately.", ""])
        if not report["input_report"]["model_id_verified"]:
            lines.extend(["**The upstream report lacks a model ID. The input field table was revalidated as requested.**", ""])
    if report["task"] in ("discrete", "joint", "match", "twisted"):
        (_discrete if report["task"] == "discrete" else _restrictions)(lines, report)
        path = Path(path)
        path.write_text("\n".join(lines)+"\n", encoding="utf-8")
        return path
    if report["task"] == "currents":
        lines.extend(["## Target and selected current", "",
                      "The target field product is " + " ".join(map(_safe, report["target"])) + ".", ""])
        choice = report["selected"]
        if choice is None:
            lines.append("The target is neutral throughout the supplied span." if report["complete"]
                         else "The test is incomplete and selects no direction.")
        else:
            summary = {
                "all_tested": "All tested mixed gauge and mixed gravitational terms vanish for this direction.",
                "gauge_only": "The tested mixed gauge terms vanish for this direction. The mixed gravitational term is nonzero.",
                "charged_only": "The target carries charge and at least one mixed gauge term is nonzero.",
                "partial": "The available results do not establish that all relevant mixed terms vanish.",
            }
            lines.extend([summary[choice["kind"]], "",
                          "The coefficients of the candidate currents are " + _charges(choice["coefficients"]) + ".",
                          f"The target charge is {choice['target_charge']}.", ""])
            _checks(lines, choice)
        if not report["complete"]:
            lines.extend(["", "**Incomplete search or coverage**", ""])
            lines.extend("- "+_safe(d) for d in report["diagnostics"])
        for key, current in report["candidates"].items():
            lines.extend(["", f"## Candidate current {_safe(key)}", ""])
            _checks(lines, current)
    else:
        _checks(lines, report)
    lines.extend(["", "## Scope", "",
                  "In four dimensions, left-handed Weyl fermions enter with a positive sign and right-handed ones "
                  "with a negative sign. A Dirac field contributes as two left-handed Weyl fields. Counts include "
                  "flavor multiplicities and spectator representation dimensions. The SU(N) fundamental has "
                  "quadratic index 1/2 and, for N ≥ 3, cubic index 1."])
    if gauge:
        lines.append("Checks include the applicable continuous gauge and mixed gravitational anomaly coefficients "
                     "and the ordinary mod-two Witten tests for SU(2) and Sp. No other cancellation sectors enter.")
    else:
        lines.append("The test covers one global current insertion with two continuous gauge currents or gravity. "
                     "A nonzero mixed coefficient for a global current does not by itself invalidate the gauge theory. "
                     "The test leaves open whether the classical action and vacuum preserve the current, "
                     "whether protection holds to all orders and whether the current can be gauged.")
    lines.append("The checks do not cover all discrete gauge anomalies, global group quotients or non-spin manifolds.")
    path = Path(path)
    path.write_text("\n".join(lines)+"\n", encoding="utf-8")
    return path
