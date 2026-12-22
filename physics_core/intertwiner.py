# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact simultaneous unitary intertwiners. No action or CP semantics here."""
from __future__ import annotations

from itertools import islice, product

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from .lie import ResourceLimit
from .symbolic import exact_scalar, zero


def _bound(n):
    if type(n) is not int or n < 1:
        raise ValueError("Positive integer budget required.")
    return n


def _matrix(raw):
    if isinstance(raw, sp.MatrixBase):
        a = sp.Matrix(raw)
    elif isinstance(raw, (list, tuple)) and raw and all(
            isinstance(row, (list, tuple)) and len(row) == len(raw) for row in raw):
        a = sp.Matrix([[exact_scalar(v) for v in row] for row in raw])
    else:
        raise ValueError("Expected exact square matrices.")
    if not a.rows or a.rows != a.cols or any(
            x.has(sp.Float) or x.free_symbols or x.is_algebraic is not True or x.is_finite is not True
            for x in a):
        raise ValueError("Matrices must contain finite exact algebraic numbers.")
    if any(not zero(v) for v in a - a.H):
        raise ValueError("Expected Hermitian matrices.")
    return a


def _matrices(values):
    if not isinstance(values, (list, tuple)) or not values:
        raise ValueError("Supply a nonempty tuple of Hermitian matrices.")
    family = [_matrix(a) for a in values]
    if any(m.rows != family[0].rows for m in family):
        raise ValueError("Every matrix must have the same size.")
    return family


def _invariants(family):
    n = family[0].rows
    polynomials = [list(map(sp.simplify, a.charpoly().all_coeffs())) for a in family]
    gram = [[sp.simplify(sp.trace(a*b)) for b in family] for a in family]
    return {"size": n, "characteristic_polynomials": polynomials, "gram": gram}


def basis_invariants(matrices, *, max_operations=200000):
    """Exact characteristic coefficients and pair traces, not a complete invariant set."""
    family = _matrices(matrices)
    m, n = len(family), family[0].rows
    if (m*n+m*m)*n**3 > _bound(max_operations):
        raise ResourceLimit("Matrix invariant budget exceeded.")
    data = _invariants(family)
    for key in ("characteristic_polynomials", "gram"):
        data[key] = [[str(v) for v in row] for row in data[key]]
    return data


def _orthonormal(a):
    """A deterministic ordered eigenbasis where explicit eigenvectors are tractable."""
    if a.rows >= 3 and not a.is_diagonal():
        # Avoid explicit cubic/quartic root blow-up. Simple rational spectra
        # and split quadratics, including degeneracies, remain supported.
        if any(p.degree() > 2 for p, _ in a.charpoly().as_poly().factor_list()[1]):
            return None
    eig = a.eigenvects(simplify=True)
    if sum(len(rows) for _, _, rows in eig) != a.rows:
        return None
    columns = []
    for _, _, group in sorted(eig, key=lambda e: sp.default_sort_key(sp.simplify(e[0]))):
        for raw in group:
            v = raw
            for q in columns:
                v = (v - q*(q.H*v)[0]).applyfunc(sp.simplify)
            norm = sp.simplify((v.H*v)[0])
            if norm.is_positive is not True:
                return None
            columns.append((v / sp.sqrt(norm)).applyfunc(sp.simplify))
    return sp.Matrix.hstack(*columns)


def _polar(v):
    """For an invertible intertwiner V the polar factor is another intertwiner."""
    g = (v.H*v).applyfunc(sp.simplify)
    if g.is_diagonal():
        w = sp.eye(g.rows)
    else:
        w = _orthonormal(g)
        if w is None:
            return None
    diagonal = (w.H*g*w).applyfunc(sp.simplify)
    norms = list(diagonal.diagonal())
    if any(s.is_positive is not True for s in norms):
        return None
    return (v*w*sp.diag(*(1/sp.sqrt(s) for s in norms))*w.H).applyfunc(sp.simplify)


def _kernel(left, right):
    n = left[0].rows
    eye = sp.eye(n)
    # Row-major vectorization of A U - U B.
    matrix = sp.Matrix.vstack(*(sp.kronecker_product(a, eye)-sp.kronecker_product(eye, b.T)
                                for a, b in zip(left, right)))
    system = DomainMatrix.from_Matrix(matrix, extension=True).to_field()
    if not (system.domain.is_QQ or system.domain.is_AlgebraicField or system.domain.is_GaussianField):
        return None
    kernel = system.nullspace()
    if not (system*kernel.transpose()).is_zero_matrix:
        raise ArithmeticError("Intertwiner kernel failed replay.")
    return [sp.Matrix(n, n, row) for row in kernel.to_Matrix().tolist()]


def _candidates(kernel, trials):
    yield from kernel
    if len(kernel) < 2:
        return
    # A bounded deterministic set. A singular sample cannot prove non-equivalence.
    n = kernel[0].rows
    for k in range(min(trials, 8)):
        # Vary all kernel coordinates before a lexicographic grid (which
        # otherwise freezes the leading coefficients on large spaces).
        weights = [((j+2)**(k+1) % 17)-8 for j in range(len(kernel))]
        yield sum((c*x for x, c in zip(kernel, weights) if c), sp.zeros(n))
    for coefficients in islice(product((1, -1, 2, 0), repeat=len(kernel)), trials):
        yield sum((c*x for x, c in zip(kernel, coefficients) if c), sp.zeros(n))


def unitary_intertwiner(left, right, *, real=False, max_trials=64, max_operations=200000):
    """Seek U with U^H A_i U = B_i. Only return an independently verified exact map."""
    if type(real) is not bool:
        raise ValueError("real must be a boolean.")
    _bound(max_trials)
    _bound(max_operations)
    left, right = _matrices(left), _matrices(right)
    if len(left) != len(right) or left[0].rows != right[0].rows:
        raise ValueError("Provide equally many matched matrices of the same size.")
    n, count = left[0].rows, len(left)
    if real and any(not zero(sp.im(x)) for a in left+right for x in a):
        raise ValueError("The real solver requires real symmetric matrices.")
    trials, spent = 0, 0

    def charge(cost):
        nonlocal spent
        spent += cost
        if spent > max_operations:
            raise ResourceLimit("Intertwiner budget exceeded.")

    def result(status, reason, matrix=None):
        return {"status": status, "matrix": matrix, "reason": reason, "trials": trials,
                "operations": spent}

    def verified(u):
        nonlocal trials
        if u is None or trials >= max_trials:
            return False
        charge((2*count+1)*n**3)
        trials += 1
        if any(x.has(sp.Float) or x.is_finite is not True for x in u):
            return False
        if real and any(not zero(sp.im(x)) for x in u):
            return False
        return (all(zero(v) for v in u.H*u-sp.eye(n)) and
                all(zero(v) for a, b in zip(left, right) for v in u.H*a*u-b))

    if verified(sp.eye(n)):
        return result("found", "identity", sp.eye(n))
    charge(2*(count*n+count**2)*n**3)
    first, second = _invariants(left), _invariants(right)
    for key in ("characteristic_polynomials", "gram"):
        for a, b in zip(first[key], second[key]):
            if any(sp.simplify(x-y).is_zero is False for x, y in zip(a, b)):
                return result("inequivalent", key)
    try:
        if trials < max_trials:
            charge(2*n**4)
            x, y = _orthonormal(left[0]), _orthonormal(right[0])
            if x is not None and y is not None:
                u = (x*y.H).applyfunc(sp.simplify)
                if verified(u):
                    return result("found", "orthonormal_eigenbases", u)
        if trials >= max_trials:
            return result("undetermined", "trial_limit")
        charge(count*n**6)
        kernel = _kernel(left, right)
        if kernel is None:
            return result("undetermined", "unsupported_number_field")
        if not kernel:
            return result("inequivalent", "zero_intertwiner_space")
        for v in islice(_candidates(kernel, max_trials), max_trials-trials):
            charge(n**4)
            u = _polar(v)
            if u is None:
                trials += 1
            elif verified(u):
                return result("found", "polar_intertwiner", u)
    except (NotImplementedError, sp.polys.polyerrors.BasePolynomialError):
        return result("undetermined", "exact_decomposition_unavailable")
    return result("undetermined", "bounded_intertwiner_search")
