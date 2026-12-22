# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Kinetic flavour generators and exact coordinates for the continuous stabilizer."""
import sympy as sp

from physics_core.basis import kinetic_blocks
from physics_core.symbolic import exact_scalar, flavour_symbols, rotation_matrix, zero
from physics_core.schema import check_keys


def kinetic_basis(blocks, n):
    for block in blocks:
        start = block["offset"]
        for i in range(start, start+block["size"]):
            if block["reality"] != "real":
                yield sp.SparseMatrix(n, n, {(i, i): sp.I})
            for j in range(start, i):
                yield sp.SparseMatrix(n, n, {(i, j): 1, (j, i): -1})
                if block["reality"] != "real":
                    yield sp.SparseMatrix(n, n, {(i, j): sp.I, (j, i): sp.I})


def gauge_basis(model, order):
    if not order:
        return []
    catalog = {f["id"]: f for f in model["fields"]}
    return [sp.diag(*(sp.I*sp.Rational(catalog[name]["representations"][g["id"]])
                     for name, _ in order))
            for g in model["groups"] if g["kind"] == "u1" and g["role"] == "gauge"]


def real_coordinates(lag, config, max_entries):
    symbols = flavour_symbols(config.get("real_symbols", []))
    parse = lambda x: exact_scalar(x, symbols)
    kinds = {t["coefficient"]: t["add_hermitian_conjugate"] for t in lag["local_terms"]}
    parameters = config.get("parameters", {})
    check_keys(parameters, set(kinds), "Local flavour parameters")
    given = {key: parse(value) for key, value in parameters.items()}
    matrices = config.get("matrices", [])
    if not isinstance(matrices, list):
        raise ValueError("matrices must be a list.")
    updates, summary = {}, []
    if matrices:
        from .flavour_matrices import resolve_matrices
        updates, summary = resolve_matrices(lag, matrices, parse, max_entries=max_entries)
    if given.keys() & updates.keys():
        raise ValueError("The same coefficient cannot be set by both matrices and parameters.")
    given.update(updates)
    mode = config.get("unspecified", "independent")
    if mode not in ("independent", "zero", "error"):
        raise ValueError("unspecified must be independent, zero or error.")
    values = {}
    for label, complex_coefficient in kinds.items():
        if label in given:
            real, imag = sp.expand(given[label]).as_real_imag()
        elif mode == "independent":
            real = sp.Symbol(label + ("_re" if complex_coefficient else ""), real=True)
            imag = sp.Symbol(label + "_im", real=True) if complex_coefficient else sp.S.Zero
        elif mode == "zero":
            real = imag = sp.S.Zero
        else:
            raise ValueError(f"Missing coefficient {label} in strict parameter input.")
        if complex_coefficient:
            values[label+".re"], values[label+".im"] = real, imag
        elif not zero(imag):
            raise ValueError(f"Hermitian term {label} requires a real coefficient.")
        else:
            values[label] = real
    return values, summary


def complex_coordinates(values):
    return {key.removesuffix(".re"): str(sp.expand(value + sp.I*values[key[:-3]+".im"]))
            if key.endswith(".re") else str(value)
            for key, value in values.items() if not key.endswith(".im")}
