# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""English overview for a machine-checkable flavour analysis."""
from pathlib import Path

from .render_symmetries import _table, _text


def _summary(item):
    return [item["dimension"], item["center_dimension"], item["derived_dimension"],
            item["lie_algebra"], "Yes" if item["non_abelian"] else "No"]


def _entries(matrix):
    return ", ".join(f"({i},{j})={x}" for i, row in enumerate(matrix)
                     for j, x in enumerate(row) if x != "0")


def write_flavour_markdown(report, destination):
    title = _text(report["structured_input"].get("name", "Field model"))
    lines = [f"# Flavour rotations and continuous symmetries of {title}", "",
             "Model Analysis " + report["version"] + " · Four-dimensional classical action", ""]
    if report["status"] != "complete":
        lines.extend(["**Calculation incomplete. Symmetry remains undetermined.**", ""])
        lines.extend(_text(x) for x in report["diagnostics"])
    else:
        c, a, v, rotation = (report[k] for k in ("constraints", "action", "vacuum", "rotation"))
        fixed = c["interpretation"] == "fixed_coefficients"
        if fixed:
            lines.extend(["The solution uses the specified exact coupling values.", ""])
        else:
            lines.extend(["Each generator must preserve the action for all values of the independent real parameters. Special points may admit additional generators.", ""])
        lines.extend([f"The kinetic terms allow {c['columns']} directions. The action constraints have real rank {c['rank']}. "
                      f"Removing {a['gauge_dimension']} independent gauge phases leaves {a['dimension']} directions.", ""])
        rows = [["Action", *_summary(a)]]
        if v is not None:
            rows.append(["Specified background", *_summary(v)])
        _table(lines, ["System", "Dimension", "Centre dimension", "Derived algebra dimension", "Lie algebra", "Non-Abelian"], rows)
        if v is not None:
            b = v["background"]
            lines.extend([f"For the chosen representatives, {b['direct_dimension']} independent directions preserve the background directly. "
                          f"A further {b['compensated_dimension']} directions require compensating gauge transformations. "
                          f"The unbroken gauge algebra has dimension {b['unbroken_gauge_dimension']}. "
                          "Stationarity and minimum conditions were not tested.", ""])
        else:
            lines.extend(["No VEV was specified, so the vacuum stabilizer was not tested.", ""])
        if "parameter_count" in c:
            count = c["parameter_count"]
            lo, hi = count["local_real_parameters_after_basis_changes_bounds"]
            estimate = str(lo) if lo == hi else f"{lo} to {hi}"
            lines.extend([f"The general interaction contains {c['real_local_coefficients']} real coefficients. "
                          f"After accounting for basis changes at a generic point, the count of independent real parameters in the local interactions is {estimate}. "
                          "This excludes gauge couplings and vacuum energy. An interval means the count remains unresolved.", ""])
        lines.extend(["## Fields that can mix", ""])
        _table(lines, ["Block ID", "Kinetic symmetry group", "Flavour components in matrix order"],
               ((b["id"], b["group"], ", ".join(f"{f}[{i}]" for f, i in b["members"]))
                for b in report["blocks"]))
        if report["matrices"]:
            lines.extend(["## Supplied mass and Yukawa matrices", ""])
            _table(lines, ["Field order", "Rank", "Conditions"],
                   ((" ".join(m["factors"]), m["rank"], "Generic parameters" if m["rank_kind"] == "generic"
                     else "Fixed parameters") for m in report["matrices"]))
        lines.extend(["## Generators", "", "Indices start at zero. The table shows only nonzero matrix elements.", ""])
        _table(lines, ["System", "Index", "Matrix elements"],
               ((label, i, _entries(g)) for label, item in [("Action", a), ("Specified background", v)]
                if item is not None for i, g in enumerate(item["generators"])), limit=24)
        if not a["dimension"]:
            lines.extend(["No continuous flavour generators remain after removing gauge redundancy.", ""])
        if a["structure_constants"]:
            lines.extend(["Structure constants satisfy [Xi,Xj] = Σk fijk Xk. The table lists nonzero terms with i < j.", ""])
            _table(lines, ["i", "j", "k", "fijk"],
                   ((e["i"], e["j"], e["k"], e["value"]) for e in a["structure_constants"]), limit=24)
        if rotation is not None:
            lines.extend(["## Finite change of basis", "", "The old fields equal U times the new fields. Operator reconstruction, inverse transformation and generator checks passed.", "",
                          "This transformation preserves the supplied action." if rotation["preserves_action"]
                          else "The coupling coefficients change in the new basis.", ""])
            _table(lines, ["Coefficient", "Original basis", "New basis"],
                   ((k, x, rotation["parameters"][k]) for k, x in report["parameters"].items()
                    if x != "0" or rotation["parameters"][k] != "0"))
        lines.extend(["## Scope", "", "The analysis includes only flavour transformations that commute with all declared group actions. It uses unitary transformations for complex fields and orthogonal transformations for real scalars. "
                      "The results retain declared global phases. The analysis omits additional mixing of fields with their conjugates, generalized CP, "
                      "disconnected transformations, global group quotients, quantum anomalies and all-order radiative stability. The accompanying JSON contains the full matrices and coefficients.", ""])
    target = Path(destination)
    target.write_text("\n".join(lines)+"\n", encoding="utf-8")
    return target
