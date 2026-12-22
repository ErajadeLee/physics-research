# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Translate conventional flavour matrices into the compiler's coefficient basis."""

from itertools import product
from math import prod

import sympy as sp

from .flavour_polynomial import PolynomialSpace
from physics_core.interactions import _field_catalog
from physics_core.lie import ResourceLimit
from .mass_common import exact, matrix_strings, tensor_matrix, zero
from physics_core.schema import check_keys


def _scalar(lagrangian, terms, name, matrix, real, budget):
    """Build -S^dagger m² G S, including the real-field 1/2 and reality map."""
    n = matrix.rows
    if len(terms) != (n*(n+1)//2 if real else n*n):
        raise ValueError("Scalar mass matrix needs a unique invariant internal metric.")
    if not all(zero(x) for x in matrix-matrix.H):
        raise ValueError("Scalar mass-squared matrix must be Hermitian.")
    if real and not all(zero(sp.im(x)) for x in matrix):
        raise ValueError("Real scalar mass-squared matrix must be real symmetric.")
    basis = next(b for b in lagrangian["field_basis"] if b["field"] == name)
    dims = [f["dimension"] for f in basis["internal_factors"]]
    count = (prod(dims)*n)**2
    if count > budget:
        raise ResourceLimit("Scalar flavour mass projection exceeds max_entries.")
    metric = tensor_matrix(basis["internal_factors"])
    if real:
        metric = tensor_matrix(basis["reality_factors"]).T * metric / 2
    indices = list(product(*(range(d) for d in dims)))
    poly, entries = {}, matrix.todok()
    for (a, b), weight in metric.todok().items():
        for (i, j), value in entries.items():
            left = (name if real else "~"+name, i, 0, 0, *indices[a])
            right = (name, j, 0, 0, *indices[b])
            key = tuple(sorted((left, right)))
            poly[key] = poly.get(key, 0) - weight*value
    order = [(f["id"], i) for f in lagrangian["structured_input"]["fields"]
             for i in range(f["flavours"])]
    space = PolynomialSpace({**lagrangian, "local_terms": terms}, order, max_operations=budget)
    convention = "-1/2 S^dagger m² G S (real)" if real else "-S^dagger m² G S"
    return space.project(poly), convention, count+space.operations


def _weyl(terms, factors, matrix, conjugated, budget):
    """Read epsilon_01 after Grassmann reordering, in the requested slot order.

    Each compiled complex column must span exactly one unordered (Majorana)
    or ordered (distinct fields) flavour pair. Normalize the common internal
    contraction by its lexicographically first nonzero component. The factor
    of two on a diagonal Weyl bilinear is already in its component polynomial.
    """
    same = factors[0] == factors[1]
    n, m = matrix.shape
    if same and not all(zero(x) for x in matrix-matrix.T):
        raise ValueError("Identical Weyl fields require a symmetric flavour matrix.")
    required = n*(n+1)//2 if same else n*m
    if len(terms) != required:
        raise ValueError("A unique internal contraction of the requested exchange symmetry is required.")
    seen, updates, template = set(), {}, None
    work = 0
    for term in terms:
        pair, tensor = None, {}
        rows = term["conjugate_polynomial" if conjugated else "polynomial"]
        work += len(rows)
        if work > budget:
            raise ResourceLimit("Weyl flavour matrix projection exceeds max_entries.")
        for row in rows:
            fermions = [c for c in row["components"] if c[0] in factors[:2]]
            a, b = fermions
            # Canonical ordering may transpose the two Grassmann variables.
            sign = 1
            if a[2] == 1:
                a, b, sign = b, a, -1
            if [a[0], b[0]] != factors[:2] or (same and a[1] > b[1]):
                continue
            if pair is not None and pair != (a[1], b[1]):
                raise ValueError("A Weyl column mixes flavour pairs. Use explicit coefficients.")
            pair = (a[1], b[1])
            slots = [a, b]
            if len(factors) == 3:
                slots.append(next(c for c in row["components"] if c[0] == factors[2]))
            key = tuple(tuple(c[4:]) for c in slots)
            tensor[key] = -sign*term["lagrangian_sign"]*exact(row["coefficient"])
        if not tensor or pair in seen:
            raise ValueError("Weyl matrix has a missing or ambiguous contraction. Use explicit coefficients.")
        seen.add(pair)
        scale = tensor[min(tensor)]
        shape = {k: sp.simplify(v/scale) for k, v in tensor.items()}
        if template is None:
            template = shape
        if template.keys() != shape.keys() or any(not zero(shape[k]-template[k]) for k in shape):
            raise ValueError("Inconsistent internal tensor across the Weyl flavour matrix.")
        value = sp.simplify(matrix[pair]/scale)
        updates[term["coefficient"]] = sp.conjugate(value) if conjugated else value
    prefactor = "1/2 " if same else ""
    convention = ("-" + prefactor + "M_ij eps_ab psi_ia chi_jb" +
                  (" H" if len(factors) == 3 else "") +
                  " + h.c., eps_01=+1, first nonzero internal component=1")
    return updates, convention, work


def resolve_matrices(lagrangian, matrices, parse, *, max_entries=2_000_000):
    """Return complex coefficient assignments and a JSON record for each matrix."""
    if not isinstance(matrices, list):
        raise ValueError("matrices must be a list.")
    if type(max_entries) is not int or max_entries < 1:
        raise ValueError("max_entries must be a positive integer.")
    if lagrangian.get("status") != "complete" or lagrangian.get("task") != "lagrangian":
        raise ValueError("Flavour matrices require a complete compiled Lagrangian.")
    fields, opposite = _field_catalog(lagrangian["structured_input"])
    catalogue = {}
    for term in lagrangian["local_terms"]:
        catalogue.setdefault(tuple(sorted(term["factors"])), []).append(term)
    updates, summaries = {}, []
    remaining = max_entries
    for index, entry in enumerate(matrices):
        check_keys(entry, {"factors", "matrix"}, f"matrices[{index}]")
        factors = entry.get("factors")
        if (not isinstance(factors, list) or len(factors) not in (2, 3)
                or any(not isinstance(f, str) or f not in fields for f in factors)):
            raise ValueError("Matrix factors must name two fields and an optional single-flavour scalar.")
        first, second = factors[:2]
        n, m = (fields[f]["flavours"] for f in (first, second))
        data = entry.get("matrix")
        if (not isinstance(data, list) or len(data) != n
                or any(not isinstance(row, list) or len(row) != m for row in data)):
            raise ValueError(f"Expected a {n} by {m} matrix for {factors}.")
        remaining -= n*m
        if remaining <= 0:
            raise ResourceLimit("Flavour matrix input exceeds max_entries.")
        key = tuple(sorted(factors))
        conjugated = key not in catalogue
        if conjugated:
            key = tuple(sorted(opposite[f] for f in factors))
        terms = catalogue.get(key)
        if not terms:
            raise ValueError(f"No invariant contraction for {factors}.")
        if any(t["coefficient"] in updates for t in terms):
            raise ValueError(f"Duplicate matrix assignment for {factors}.")
        matrix = sp.Matrix([[parse(value) for value in row] for row in data])
        if fields[first]["statistics"] == "boson":
            real = fields[first]["reality"] == "real"
            if len(factors) != 2 or opposite[second] != first or second.startswith("~"):
                raise ValueError("Use ['~S','S'] for a complex scalar or ['S','S'] for a real scalar.")
            current, convention, work = _scalar(lagrangian, terms, second, matrix, real, remaining)
        else:
            if any(fields[f]["lorentz"] != ["1/2", "0"] for f in factors[:2]):
                raise ValueError("Use two left Weyl fields. Write ~R for a right-handed source.")
            if len(factors) == 3:
                scalar = fields[factors[2]]
                if scalar["statistics"] != "boson" or scalar["flavours"] != 1:
                    raise ValueError("The Yukawa scalar must be a single-flavour field.")
            current, convention, work = _weyl(terms, factors, matrix, conjugated, remaining)
        remaining -= work
        if remaining < 0:
            raise ResourceLimit("Flavour matrix projection exceeds max_entries.")
        updates.update(current)
        summaries.append({
            "factors": factors, "matrix": matrix_strings(matrix), "rank": matrix.rank(),
            "rank_kind": "generic" if matrix.free_symbols else "exact",
            "convention": convention, "coefficients": {k: str(v) for k, v in current.items()},
        })
    return updates, summaries
