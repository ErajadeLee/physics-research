# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""One-loop gauge running from normalized field tables, with rational arithmetic.

The matrix convention is q^T G A. No action compiler, computer algebra
package or anomaly analysis is required by the gauge generator.
"""
from __future__ import annotations

from copy import deepcopy
from fractions import Fraction
from functools import lru_cache
import keyword
from math import prod
import re

from physics_core import LieGroup, Model, ResourceLimit, finite_group, source_digest
from physics_core.indices import adjoint_casimir, quadratic_index
from physics_core.schema import check_keys

from .system import NORMALIZATION, system_id


def _spin_factor(field):
    spin = tuple(field["lorentz"])
    if spin == ("0", "0") and field["canonical_dimension"] == "1":
        return Fraction(1, 6) if field["reality"] == "real" else Fraction(1, 3)
    if spin in (("1/2", "0"), ("0", "1/2")) and field["canonical_dimension"] == "3/2":
        return Fraction(2, 3)
    return None


def _symbol(name):
    if (not isinstance(name, str) or not re.fullmatch("[A-Za-z][A-Za-z0-9_]{0,63}", name)
            or name in {"I", "pi", "sqrt", "conjugate", "re", "im", "sin", "cos"}
            or keyword.iskeyword(name) or name.startswith("c_")):
        raise ValueError("Use plain, non-reserved real coupling names of at most 64 characters.")
    return name


def _coordinate_names(simple, abelian, config, mode):
    names = config.get("couplings", {})
    check_keys(names, set(simple) | set(abelian), "Gauge coupling names")
    for k in names:
        if k in abelian and mode == "inverse_metric":
            raise ValueError("Use abelian_symbols to name inverse-metric entries.")
    mapping = {k: _symbol(names.get(k, "g_" + k)) for k in simple}
    n = len(abelian)
    if mode == "matrix":
        diagonal = [_symbol(names.get(k, "g_" + k)) for k in abelian]
        block = [[diagonal[i] if i == j else f"g_mix_{i+1}_{j+1}" for j in range(n)] for i in range(n)]
    else:
        block = [[f"h_{min(i,j)+1}_{max(i,j)+1}" for j in range(n)] for i in range(n)]
    if "abelian_symbols" in config:
        custom = config["abelian_symbols"]
        if (not n or not isinstance(custom, list) or len(custom) != n
                or any(not isinstance(row, list) or len(row) != n for row in custom)):
            raise ValueError("abelian_symbols must be a square array for the gauged U(1) factors.")
        if any(k in names for k in abelian):
            raise ValueError("Name Abelian couplings using couplings or abelian_symbols only once.")
        block = [[_symbol(v) for v in row] for row in custom]
        if mode == "inverse_metric" and any(block[i][j] != block[j][i] for i in range(n) for j in range(i)):
            raise ValueError("The inverse-metric coordinate array must be symmetric.")
    variables = list(mapping.values()) + [v for i, row in enumerate(block)
                                         for j, v in enumerate(row) if mode == "matrix" or i <= j]
    if len(set(variables)) != len(variables):
        raise ValueError("Each independent gauge coordinate needs its own name.")
    return mapping, block, variables


def _scaled(c, s):
    if not c:
        return "0"
    if c == 1:
        return s
    if c == -1:
        return "-" + s
    return f"{c}*{s}"


def _matrix_running(g, b):
    """D G = (G G^T) (B G), with no scale-dependent triangular rotation."""
    n = len(g)
    if n == 1:
        return {g[0][0]: _scaled(b[0][0], g[0][0]+"**3")}
    # Factor the matrix products so the output stays compact enough for
    # the bounded arithmetic parser and can be reused in exact-flow tests.
    h = [["("+"+".join(f"{g[i][k]}*{g[a][k]}" for k in range(n))+")"
          for a in range(n)] for i in range(n)]
    bg = [["+".join(_scaled(b[a][k], g[k][j]) for k in range(n) if b[a][k]).replace("+-", "-")
           for j in range(n)] for a in range(n)]
    return {g[i][j]: "+".join(f"{h[i][a]}*({bg[a][j]})" for a in range(n) if bg[a][j]) or "0"
            for i in range(n) for j in range(n)}


def _charge_matrix(charges, weight):
    return [[weight*qi*qj for qj in charges] for qi in charges]


def _number(value):
    # The common bounded polynomial parser accepts exact rational coefficients
    # up to 8192 bits. Do not export an unreadable or rounded equation.
    if max(value.numerator.bit_length(), value.denominator.bit_length()) > 8192:
        raise ResourceLimit("A gauge coefficient exceeds the shared exact integer budget.")
    return str(value)


def _strings(matrix):
    return [[_number(x) for x in row] for row in matrix]


def _compute(model, config, report):
    simple = {}
    abelian = []
    groups = {g["id"]: g for g in model["groups"]}
    algebras = {}
    for k, group in groups.items():
        if group["kind"] == "lie":
            algebras[k] = LieGroup(group["family"], group["rank"])
        if group["role"] == "gauge":
            if group["kind"] == "lie":
                simple[k] = algebras[k]
            elif group["kind"] == "u1":
                abelian.append(k)
    n = len(abelian)
    mode = config.get("abelian_basis", "matrix" if n <= 3 else "inverse_metric")
    if mode not in ("matrix", "inverse_metric"):
        raise ValueError("abelian_basis must be matrix or inverse_metric.")
    if n > 3 and mode == "matrix":
        raise ResourceLimit("Full G polynomials are limited to three U(1)s. Use inverse_metric.")
    if not simple and not abelian:
        report["diagnostics"].append("The model has no continuous gauge factors.")
        return
    limit = report["limits"]["max_entries"]
    if (len(groups)+len(simple)+n*n+1)*(len(model["fields"])+1) > limit:
        raise ResourceLimit("Gauge contribution tables exceed max_entries.")
    names, block, variables = _coordinate_names(simple, abelian, config, mode)
    pure = {k: adjoint_casimir(g) for k, g in simple.items()}
    coefficients = {k: -Fraction(11, 3)*v for k, v in pure.items()}
    b = _charge_matrix([Fraction(0)]*n, 0)
    report["adjoint_casimir"] = {k: str(v) for k, v in pure.items()}
    report["vector_contributions"] = {k: str(v) for k, v in coefficients.items()}
    report["simple_symbols"] = names
    report["abelian"] = {"order": abelian, "basis": mode, "symbols": block, "b_matrix": None}

    @lru_cache(maxsize=None)
    def dimension(key, rep):
        if key in algebras:
            if not any(rep):
                return 1
            return algebras[key].dimension(rep)
        spec = groups[key]
        group = finite_group(spec["order"], spec["catalog_id"], spec.get("data_file"))
        return group.dimensions[rep-1]

    @lru_cache(maxsize=None)
    def index(key, labels):
        return quadratic_index(simple[key], labels, dimension(key, labels))

    for field in model["fields"]:
        key, reps = field["id"], field["representations"]
        charges = [Fraction(reps[k]) for k in abelian]
        weight = _spin_factor(field)
        if weight is None:
            if any(charges) or any(any(reps[k]) for k in simple):
                report["diagnostics"].append(f"Unsupported charged Lorentz field or dimension: {key}.")
            else:
                report["ignored_neutral_fields"].append(key)
            continue
        dims = {k: dimension(k, tuple(reps[k]) if k in algebras else reps[k])
                for k, g in groups.items() if g["kind"] in ("lie", "finite")}
        multiplicity = field["flavours"] * prod(dims.values())
        if multiplicity.bit_length() > 8192:
            raise ResourceLimit("Representation multiplicity exceeds the exact integer budget.")
        row = {"field": key, "dimension_factors": dims, "flavours": field["flavours"],
               "spin_factor": str(weight), "simple": {}, "charges": list(map(_number, charges)),
               "total_multiplicity": multiplicity}
        for k in simple:
            spectators = multiplicity // dims[k]
            t = index(k, tuple(reps[k]))
            value = weight * spectators * t
            coefficients[k] += value
            row["simple"][k] = {"index": _number(t), "spectators": spectators, "contribution": _number(value)}
        delta = _charge_matrix(charges, weight * multiplicity)
        row["abelian"] = _strings(delta)
        for i in range(n):
            for j in range(n):
                b[i][j] += delta[i][j]
        report["contributions"].append(row)

    if report["diagnostics"]:
        return
    for c in coefficients.values():
        _number(c)
    b_text = _strings(b)
    beta = {names[k]: _scaled(c, names[k]+"**3") for k, c in coefficients.items()}
    if mode == "matrix":
        beta.update(_matrix_running(block, b))
    else:
        # For full-rank G, D (GG^T)^(-1) = -2B.
        beta.update({block[i][j]: _number(-2*b[i][j]) for i in range(n) for j in range(i, n)})
    if n == 1 and mode == "matrix":
        coefficients[abelian[0]] = b[0][0]
    if any(len(expr) > 4096 for expr in beta.values()):
        raise ResourceLimit("Gauge polynomial exceeds the shared input length. Use inverse_metric or shorter names.")
    report["abelian"]["b_matrix"] = b_text
    report["coefficients"] = {k: str(c) for k, c in coefficients.items()}
    report.update(status="complete", complete=True, real_symbols=variables, beta=beta)
    report["flow"] = {k: deepcopy(report[k]) for k in
                      ("model_id", "loop_order", "normalization", "real_symbols", "beta")}
    report["system_id"] = system_id(report["flow"])


def generate_gauge(model, config=None):
    """Generate the gauge-only one-loop flow from normalized four-dimensional matter.

    An incomplete report deliberately has no reusable flow. The full normalized
    field table and individual contributions are available for auditing.
    """
    from . import __version__

    config = {} if config is None else deepcopy(config)
    check_keys(config, {"couplings", "abelian_basis", "abelian_symbols", "max_entries"},
               "Gauge configuration")
    limit = config.get("max_entries", 200_000)
    if type(limit) is not int or limit < 1:
        raise ValueError("max_entries must be a positive integer.")
    snapshot = Model.from_document(model)
    fields = snapshot.to_document()
    report = {
        "version": __version__, "task": "gauge", "status": "partial", "complete": False,
        "structured_input": fields, "model_id": snapshot.model_id,
        "source_model_sha256": snapshot.source_model_sha256, "configuration": config,
        "configuration_sha256": source_digest(config), "limits": {"max_entries": limit},
        "loop_order": 1, "normalization": NORMALIZATION, "real_symbols": [],
        "beta": {}, "coefficients": {}, "flow": None, "system_id": None,
        "contributions": [], "diagnostics": [], "ignored_neutral_fields": [],
        "scope": {
            "sector": "Continuous gauge couplings only, 4D MS-bar with the listed fields active.",
            "representation": "Canonical scalars and Weyl fermions. Dirac entries expand into two Weyl fields.",
            "simple": "Dg = b*g**3. Long roots have length squared two. T(SU fundamental) = 1/2.",
            "abelian": "Input charges unchanged. q^T G A, DG = G G^T B G. Inverse metric H = (GG^T)^(-1), DH = -2B.",
            "excluded": "No thresholds, matter beta functions, anomaly verdict, or strong-coupling test."
        },
    }
    try:
        _compute(fields, config, report)
    except ResourceLimit as exc:
        report["diagnostics"].append(str(exc))
    return report
