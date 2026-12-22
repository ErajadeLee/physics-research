# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact zero-dimensional real loci and quadratic optimization on an orthant."""
from __future__ import annotations

from itertools import combinations
from math import comb

import sympy as sp

from . import __version__
from .algebra import (_Budget, _parse, _positive, _positive_definite, _samples,
                      _symbols, PolynomialIdeal)
from .lie import ResourceLimit
from .schema import check_keys


def exact_sign(value):
    """Return -1, 0, +1 only with exact evidence. Never use a float cutoff."""
    x = sp.sympify(value, strict=True)
    if x.free_symbols or x.has(sp.Float):
        raise ValueError("Sign checks require exact real numbers.")
    if x.is_zero is True:
        return 0
    if x.is_positive is True:
        return 1
    if x.is_negative is True:
        return -1
    # Algebraic substitutions (especially RootOf) need not simplify to zero.
    if sp.minpoly(x, polys=True).as_expr().is_Symbol:
        return 0
    raise ResourceLimit("Unable to certify the sign of a real algebraic expression.")


def _roots(p, budget):
    """Isolate every real root of one specialized eliminant."""
    budget.charge(p.degree() + 1)
    if p.degree() <= 1:
        return [-p.nth(0)/p.nth(1)] if p.degree() == 1 else []
    if p.degree() == 2:
        a, b, c = p.all_coeffs()
        d = sp.expand(b*b - 4*a*c)
        sign = exact_sign(d)
        if sign < 0:
            return []
        if not sign:
            return [-b/(2*a)]
        return [sp.simplify((-b+s*sp.sqrt(d))/(2*a)) for s in (-1, 1)]
    if p.domain.is_QQ or p.domain.is_ZZ:
        return [r for r, _ in p.real_roots(multiple=False, radicals=False)]
    # Support SymPy 1.13 as well, where real_roots over extensions is limited.
    if p.degree() > 4:
        raise ResourceLimit("Algebraic eliminant of unsupported degree.")
    roots = sp.roots(p)
    if sum(roots.values()) != p.degree() or any(r.is_real is None for r in roots):
        raise ResourceLimit("Real algebraic roots could not be enumerated completely.")
    return [r for r in roots if r.is_real]


def real_points(symbols, relations, *, nonnegative=(), positive=(), max_degree=32,
                max_terms=5000, max_operations=200000, max_points=256, max_variables=8):
    """Return dictionaries of exact SymPy coordinates and the enumeration scope."""
    symbols = _symbols(symbols)
    budget = _Budget(max_degree, max_terms, max_operations)
    _positive(max_points)
    _positive(max_variables)
    if any(not isinstance(a, (list, tuple)) for a in (relations, nonnegative, positive)):
        raise ValueError("Equations and inequality filters must be lists.")
    out = dict(status="partial", real_status="unknown", solutions=[], groebner_basis=[],
               zero_dimensional=None, diagnostics=[])
    try:
        if len(symbols) > min(32, max_variables):
            raise ResourceLimit("Real system exceeds max_variables.")
        forms, weak, strict = [[_parse(f, symbols, budget) for f in items]
                               for items in (relations, nonnegative, positive)]
        ideal = PolynomialIdeal(symbols, forms, max_degree=max_degree, max_terms=max_terms,
                                max_operations=max_operations)
        budget.charge(ideal.operations)
        basis = ideal.groebner_basis
        out["groebner_basis"] = list(map(str, basis))
        if ideal.unit_ideal:
            out.update(status="complete", real_status="empty")
            return out

        def accept(point):
            for seq, threshold in [(forms, None), (weak, 0), (strict, 1)]:
                for f in seq:
                    budget.charge()
                    s = exact_sign(f.xreplace(point))
                    if (threshold is None and s != 0) or (threshold is not None and s < threshold):
                        return False
            return True

        # A pure power of each variable in the leading ideal certifies finiteness.
        heads = [sp.Poly(f, *symbols, domain="EX").monoms()[0] for f in basis]
        out["zero_dimensional"] = all(any(m[i] and sum(m) == m[i] for m in heads)
                                      for i in range(len(symbols)))
        if not out["zero_dimensional"]:
            if any(_positive_definite(p) for p in ideal._basis):
                out.update(status="complete", real_status="empty")
                return out
            for values in _samples(ideal._basis, symbols):
                budget.charge()
                point = dict(zip(symbols, values))
                if accept(point):
                    out.update(real_status="witnessed", solutions=[point])
                    break
            raise ResourceLimit("The equality ideal has positive dimension. Exhaustive enumeration unavailable.")

        # Lexicographic elimination fixes the last variable first. Any one
        # nonzero univariate equation supplies a superset of possible roots.
        # Every candidate is subsequently checked against the original input.
        def visit(i, point):
            if i < 0:
                if accept(point):
                    if len(out["solutions"]) >= max_points:
                        raise ResourceLimit("Enumerating real solutions exceeds max_points.")
                    out["solutions"].append({s: point[s] for s in symbols})
                    out["real_status"] = "witnessed"
                return
            s = symbols[i]
            choices = []
            for f in basis:
                budget.charge()
                remaining = f.free_symbols - point.keys()
                if remaining == {s}:
                    p = sp.Poly(f.xreplace(point), s, extension=True)
                    if p.is_zero:
                        continue
                    if not p.degree():
                        return
                    choices.append(p)
                elif not remaining and exact_sign(f.xreplace(point)):
                    return
            if not choices:
                raise ResourceLimit("Unable to construct a univariate eliminant.")
            for value in _roots(min(choices, key=lambda p: p.degree()), budget):
                visit(i-1, {**point, s: value})

        visit(len(symbols)-1, {})
        out.update(status="complete", real_status="witnessed" if out["solutions"] else "empty")
    except (ResourceLimit, NotImplementedError, sp.polys.polyerrors.BasePolynomialError) as error:
        out["diagnostics"].append(str(error) or "Real-root certification unavailable.")
    return out


def analyze_real_solve(config, **overrides):
    """JSON entry for zero-dimensional equations with real polynomial filters."""
    keys = {"max_degree", "max_terms", "max_operations", "max_points", "max_variables"}
    check_keys(config, {"real_symbols", "relations", "nonnegative", "positive"} | keys, "Real system")
    check_keys(overrides, keys, "Real solver budgets")
    if not isinstance(config.get("real_symbols"), list) or any(type(v) is not str for v in config["real_symbols"]):
        raise ValueError("Supply real_symbols as a list of names.")
    options = {k: v for k, v in config.items() if k in keys}
    options.update(overrides)
    result = real_points(config["real_symbols"], config.get("relations"),
                         nonnegative=config.get("nonnegative", []), positive=config.get("positive", []), **options)
    result.update(version=__version__, task="real-solve", real_symbols=config["real_symbols"],
                  scope="Distinct exact real solutions of a finite equality ideal, filtered by signs. Partial lists are witnesses only.")
    result["solutions"] = [{str(s): str(v) for s,v in point.items()} for point in result["solutions"]]
    return result


def _supports(n, start=1):
    for size in range(start, n+1):
        yield from combinations(range(n), size)


def _strict_linear(a, b, budget):
    """A relative-interior representative of A t = b, t > 0, with its dimension.

    If the active system is singular, homogenize using an extra positive
    coordinate w and intersect the nonnegative kernel with a simplex. A
    strictly positive point exists exactly when the union of vertex supports
    covers all coordinates. The barycentre then supplies a witness.
    """
    m, n = a.shape
    budget.charge((n+1)**2)
    ref, pivots = a.row_join(b).rref()
    if n in pivots:
        return None
    if len(pivots) == n:
        point = ref[:n, n]
        if any(exact_sign(u) for u in a*point-b):
            raise ArithmeticError("Stationary solution has a nonzero residual.")
        return (point, 0) if all(exact_sign(u) > 0 for u in point) else None
    matrix = a.row_join(-b).col_join(sp.ones(1, n+1))
    rhs = sp.zeros(m, 1).col_join(sp.ones(1, 1))
    rank = len(pivots)+1
    budget.charge(comb(n+1, rank)*(n+2)**2)
    sums = sp.zeros(n+1, 1)
    for subset in combinations(range(n+1), rank):
        rows, cols = matrix[:, list(subset)].row_join(rhs).rref()
        if len(cols) != rank or rank in cols:
            continue
        v = rows[:rank, rank]
        if any(exact_sign(x) < 0 for x in v):
            continue
        for j, k in enumerate(subset):
            sums[k] += v[j]
        if all(exact_sign(u) > 0 for u in sums):
            point = sums[:n,0]/sums[n]
            if any(exact_sign(v) for v in a*point-b):
                raise ArithmeticError("The positive linear solution failed its residual check.")
            return point, n-len(pivots)
    return None


def _embed(vector, subset, n):
    full = sp.zeros(n, 1)
    for i,j in enumerate(subset):
        full[j] = vector[i]
    return full


def orthant_quadratic(hessian, linear, *, max_operations=200000, max_variables=8):
    """Exact q(t) = t^T H t / 2 + b^T t for t >= 0, H symmetric.

    Enumerate stationary supports, including one interior point on each
    singular affine family. Return exact raw matrices and scalars.
    """
    # Accept exact numerical matrices, never interpret strings as symbolic code.
    def as_exact(matrix):
        raw = matrix.tolist() if isinstance(matrix, sp.MatrixBase) else matrix
        rows = [[sp.sympify(v, strict=True) for v in row] if isinstance(row, (list,tuple))
                else sp.sympify(row, strict=True) for row in raw]
        return sp.Matrix(rows)
    h, b = as_exact(hessian), as_exact(linear)
    n = h.rows
    if not n or h.shape != (n,n) or b.shape != (n,1) or h != h.T:
        raise ValueError("Supply a symmetric matrix and one real linear coefficient per coordinate.")
    if n > min(_positive(max_variables), 12):
        raise ResourceLimit("Orthant enumeration exceeds max_variables or the 12-variable hard limit.")
    if any(v.has(sp.Float) or v.is_real is not True or v.is_algebraic is not True for v in (*h,*b)):
        raise ValueError("Quadratic data must be exact real algebraic numbers.")
    budget = _Budget(32, 5000, max_operations)

    # On the simplex, a minimum is stationary on its support. Singular
    # families have the same value at their boundary; each vertex is
    # covered by a nonsingular support. Test the linear term there as well.
    witness, least, slope = None, None, None
    stationary = [{"support": [], "point": sp.zeros(n, 1), "value": sp.S.Zero, "dimension": 0}]
    for subset in _supports(n):
        k = len(subset)
        a = h.extract(subset, subset)
        v = b.extract(subset, [0])
        budget.charge((k+2)**2)
        aug = a.row_join(-sp.ones(k,1)).col_join(sp.ones(1,k).row_join(sp.zeros(1,1)))
        ref, pivots = aug.row_join(sp.zeros(k,1).col_join(sp.ones(1,1))).rref()
        if len(pivots) == k+1 and k+1 not in pivots:
            t = ref[:k,k+1]
            if exact_sign(sum(t)-1) or any(exact_sign(v-ref[k,k+1]) for v in a*t):
                raise ArithmeticError("Simplex support has a nonzero residual.")
            if all(exact_sign(z) > 0 for z in t):
                value = sp.expand(t.dot(a*t)/2)
                linear_value = sp.expand(v.dot(t))
                cmp = -1 if least is None else exact_sign(value-least)
                if cmp < 0 or (not cmp and exact_sign(linear_value-slope) < 0):
                    least, slope, witness = value, linear_value, _embed(t, subset, n)
        critical = _strict_linear(a, -v, budget)
        if critical is not None:
            x, dimension = critical
            val = sp.expand(x.dot(a*x)/2 + v.dot(x))
            stationary.append(dict(point=_embed(x, subset, n), value=val,
                                   support=list(subset), dimension=dimension))
    if least is None:
        raise ArithmeticError("No vertex in the unit simplex.")
    # With nonnegative q2, every nonnegative null direction z obeys
    # H z >= 0. Removing it to the first boundary cannot raise q when
    # b.z >= 0. Induction over faces reduces to a coercive problem.
    bounded = exact_sign(least) > 0 or (not exact_sign(least) and exact_sign(slope) >= 0)
    best = None
    if bounded:
        best = sp.S.Zero
        for row in stationary:
            if exact_sign(row["value"]-best) < 0:
                best = row["value"]
    return dict(quadratic_minimum=least, linear_on_minimizers=slope, direction=witness,
                bounded=bounded, minimum=best, stationary=stationary, operations=budget.used)
