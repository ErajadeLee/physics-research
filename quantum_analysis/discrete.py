# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Spin x Z_n Weyl anomalies and explicit mixed product-background tests.

Hsieh 1808.02881 (2.31)-(2.32) gives the two pure Spin x Z_n invariants.
The mixed tests evaluate relative eta phases on product manifolds using
Garcia-Etxebarria & Montero 1808.00009 (4.2), (4.5), (4.19).  See README
for the derivation and the limits of these necessary conditions.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement

from physics_core import LieGroup, Model

from . import __version__
from .anomalies import _fermions, _quadratic


def _check(fields, kind, factors, modulus, formula, coefficient):
    """Retain the unreduced numerator, residue and phase in turns separately."""
    terms = []
    total = 0
    known = True
    for field in fields:
        if field["sign"] is None:
            value = None
            known = False
        else:
            value = field["sign"] * coefficient(field)
            total += value
        terms.append({"field": field["id"], "value": None if value is None else str(value)})
    residue = total % modulus if known else None
    return {"kind": kind, "factors": factors, "modulus": modulus, "formula": formula,
            "numerator": str(total) if known else None, "value": str(residue) if known else None,
            "phase_turns": str(Fraction(residue, modulus)) if known else None,
            "status": "partial" if not known else "failed" if residue else "passed",
            "contributions": terms}


def analyze_discrete(model, factor, *, max_weights=20_000):
    """Test one independent cyclic factor, treating other global factors as spectators.

    The mixed tests are necessary product-background checks. Their completion
    does not imply absence of all anomalies. No weight enumeration is needed.
    """
    if type(max_weights) is not int or max_weights < 1:
        raise ValueError("max_weights must be a positive integer.")
    snapshot = Model.from_document(model)
    table = snapshot.to_document()
    groups = {g["id"]: g for g in table["groups"]}
    if not isinstance(factor, str) or factor not in groups:
        raise ValueError("Choose a declared cyclic factor by ID.")
    selected = groups[factor]
    if selected["kind"] not in ("cyclic", "finite"):
        raise ValueError("The selected factor is continuous. Choose a declared cyclic factor.")
    n = selected["order"]
    scope = {
        "dimension": 4, "structure": "Spin x Z_n", "spin_charge_identification": False,
        "pure": "Weyl-fermion invariants for a single independent Spin x Z_n symmetry.",
        "mixed": "Necessary relative eta tests on product backgrounds with continuous gauge factors.",
        "normalization": "Left minus right, including flavours and spectator dimensions. "
                         "Charges s are residues 0 <= s < n. Long roots have length squared 2. "
                         "Q = U(1) charge / Physics Core charge_unit, possibly inferred from the spectrum.",
        "assumptions": ["Ordinary spin manifolds with an independent, unitary internal Z_n.",
                        "Independent gauge bundles and unit instantons of simply connected covers.",
                        "Integral flux in each recorded U(1) lattice. No additional cancelling sectors."],
        "not_tested": ["Spin x_{Z2} Z_{2m}", "other discrete or joint discrete backgrounds",
                       "non-liftable quotient bundles", "general mixed bordism classification",
                       "purely continuous gauge consistency", "classical action and vacuum invariance"],
        "global_spectators": [k for k, g in groups.items() if k != factor and g["role"] == "global"],
        "u1_charge_units": {}, "lie_forms": {},
    }
    checks, diagnostics = [], []
    result = {
        "version": __version__, "task": "discrete", "model_id": snapshot.model_id,
        "source_model_sha256": snapshot.source_model_sha256,
        "factor": factor, "order": n, "role": selected["role"], "status": "partial",
        "complete": False, "scope": scope, "checks": checks, "diagnostics": diagnostics,
        "fermions": [],
        "references": [
            {"url": "https://arxiv.org/abs/1808.02881", "equations": ["2.31", "2.32"]},
            {"url": "https://arxiv.org/abs/1808.00009", "equations": ["4.2", "4.5", "4.19"]},
        ],
    }
    if selected["kind"] != "cyclic":
        diagnostics.append("A finite-group irrep index is not a cyclic charge. "
                           "This test requires an explicit cyclic factor.")
        return result

    fields = _fermions(table, {})
    for field in fields:
        field["s"] = field["reps"][factor] % n
    _ordinary(groups, {factor}, fields, factor, n, scope, diagnostics, checks)
    result["fermions"] = [_field_row(f) for f in fields]
    result["complete"] = not diagnostics
    result["status"] = ("failed" if any(row["status"] == "failed" for row in checks)
                        else "partial" if diagnostics else "passed")
    return result


def _field_row(field):
    return {"field": field["id"], "s": field["s"], "Q": field.get("Q", {}), "sign": field["sign"],
            "copies": field["copies"], "dimensions": field["dimensions"]}


def _ordinary(groups, restricted, fields, factor, n, scope, diagnostics, checks):
    """A single source for all ordinary cyclic tests on assigned charges s."""
    algebras, units = {}, {}
    for key, group in groups.items():
        if key in restricted:
            continue
        if group["kind"] in ("cyclic", "finite"):
            diagnostics.append(f"No joint discrete anomaly tests with {key}.")
        elif group["role"] == "gauge":
            if group["kind"] == "u1":
                units[key] = Fraction(group["charge_unit"])
                scope["u1_charge_units"][key] = str(units[key])
            elif group["kind"] == "lie":
                algebras[key] = LieGroup(group["family"], group["rank"])
                form = group.get("global_form", "simply_connected")
                quotient = group.get("center_quotient_order", 1)
                scope["lie_forms"][key] = {"global_form": form, "center_quotient_order": quotient,
                                           "background": "unit instanton of simply connected cover"}
                if form.startswith("SO(") or quotient > 1:
                    diagnostics.append(f"{key}: tested liftable bundles only. Other quotient bundles are untested.")
    for field in fields:
        if field["sign"] is None:
            diagnostics.append(f"Field {field['id']} has unsupported non-Weyl Lorentz spin.")
        charges = {}
        for key, unit in units.items():
            q = Fraction(field["reps"][key]) / unit
            if q.denominator != 1:
                raise ValueError(f"Non-integral charge for {key} in the supplied lattice.")
            charges[key] = q.numerator
        field["Q"] = charges

    checks.append(_check(fields, "Zn_cubic", [factor], 6*n, "(n+1)(n+2) d s^3",
                         lambda f: (n+1)*(n+2)*f["copies"]*f["s"]**3))
    checks.append(_check(fields, "gravity2_Zn", [factor], n, "2 d s",
                         lambda f: 2*f["copies"]*f["s"]))

    @lru_cache(maxsize=None)
    def instanton_index(key, labels, dim):
        value = 2 * _quadratic(algebras[key], labels, dim)
        if value.denominator != 1:
            raise ArithmeticError(f"Nonintegral instanton index for {key}.")
        return value.numerator

    def nonabelian(field, key):
        dim = field["dimensions"][key]
        return (field["copies"] // dim * field["s"]
                * instanton_index(key, tuple(field["reps"][key]), dim))

    for key in algebras:
        checks.append(_check(fields, "G2_Zn", [key, factor], n, "2 T_G(R) (d/dim_G) s",
                             lambda f, k=key: nonabelian(f, k)))
    # Relative eta on S^1 x S^2 x S^2. For distinct factors put a unit
    # of flux of each on different spheres. The cross term occurs once.
    for a, b in combinations_with_replacement(units, 2):
        checks.append(_check(fields, "U1_U1_Zn", [a, b, factor], n, "d Q_a Q_b s",
                             lambda f, i=a, j=b: f["copies"]*f["Q"][i]*f["Q"][j]*f["s"]))
    # Relative eta on L^3(n;1,1) x S^2, choosing sqrt(det tau) = lambda.
    # The lens-space contribution is s(n-s)/(2n), also for even n.
    for key in units:
        checks.append(_check(fields, "U1_Zn2", [key, factor], 2*n, "d Q s (n-s)",
                             lambda f, k=key: f["copies"]*f["Q"][k]*f["s"]*(n-f["s"])))
