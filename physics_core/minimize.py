# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Numerical box searches and rational certificates for box quadratics."""
from fractions import Fraction
from math import isfinite

from .orthant2 import finite_float, point_number
from .schema import check_keys


def _array(np, data, name):
    if isinstance(data, (list, tuple)) and any(
            isinstance(entry, (bool, np.bool_)) for row in data
            for entry in (row if isinstance(row, (list, tuple)) else [row])):
        raise ValueError(f"{name} must contain finite real numbers.")
    values = np.asarray(data)
    if values.dtype.kind not in "iuf" or not np.all(np.isfinite(values)):
        raise ValueError(f"{name} must contain finite real numbers.")
    return values.astype(float, copy=False)


def _difference(np, evaluate, x, f, lo, hi):
    """Centered differences or a second-order stencil at a box boundary."""
    result = np.zeros_like(x)
    for j in range(len(x)):
        if hi[j] == lo[j]:
            continue
        dist = (x[j]-lo[j], hi[j]-x[j])
        h = min(6e-6 * max(1., abs(x[j]), 0.01*(hi[j]-lo[j])), max(dist)/2)
        if x[j]+h == x[j] or x[j]-h == x[j]:
            return None

        def probe(dx):
            y = x.copy()
            y[j] = np.clip(x[j]+dx, lo[j], hi[j])
            return evaluate(y)

        if min(dist) >= h:
            result[j] = (probe(h)-probe(-h))/(2*h)
        else:
            h = h if dist[1] > dist[0] else -h
            result[j] = (4*(probe(h)-f) - (probe(2*h)-f))/(2*h)
    return result if np.all(np.isfinite(result)) else None


def minimize_box(fun, starts, bounds, *, gradient=None, max_iter=400, tol=1e-7):
    """Projected multistart inverse BFGS. The tolerance is absolute.

    A stationary candidate may be a saddle. A failed search does not
    invalidate independent converged starts.
    """
    import numpy as np
    box = _array(np, bounds, "bounds")
    seeds = _array(np, starts, "starts")
    if box.ndim != 2 or box.shape[1] != 2 or not 1 <= len(box) <= 512:
        raise ValueError("Expected 1 to 512 [lower, upper] pairs.")
    lo, hi = box.T
    if (seeds.ndim != 2 or seeds.shape[1] != len(lo) or not 1 <= len(seeds) <= 4096
            or np.any(hi < lo) or np.any(seeds < lo) or np.any(seeds > hi)):
        raise ValueError("Expected 1 to 4096 starts inside the box.")
    if (type(max_iter) is not int or not 1 <= max_iter <= 10000
            or type(tol) not in (float, int) or not isfinite(tol) or tol <= 0):
        raise ValueError("Expected positive tol and integer max_iter from 1 to 10000.")
    if not callable(fun) or (gradient is not None and not callable(gradient)):
        raise ValueError("Expected an objective and optional gradient callable.")
    calls = 0
    notes, rows = [], []
    identity = np.eye(len(lo))

    def evaluate(x):
        nonlocal calls
        calls += 1
        try:
            return float(fun(x))
        except (FloatingPointError, OverflowError):
            return float("nan")

    def derivative(x, f):
        try:
            if gradient is None:
                return _difference(np, evaluate, x, f, lo, hi)
            g = np.asarray(gradient(x))
            if g.shape != lo.shape or g.dtype.kind not in "iuf":
                raise ValueError("Gradient must be a real vector matching the box.")
            return g.astype(float, copy=False) if np.all(np.isfinite(g)) else None
        except (FloatingPointError, OverflowError):
            return None

    def search(index, seed):
        x, initial = seed.copy(), calls
        value = evaluate(x)
        if not isfinite(value):
            notes.append(f"Start {index} has a nonfinite objective.")
            return
        g = derivative(x, value)
        inverse = identity
        norm, reason = None, "iteration_limit"
        for step in range(max_iter + 1):
            if g is None:
                norm, reason = None, "invalid_gradient"
                break
            frozen = ((x == lo) & (g >= 0)) | ((x == hi) & (g <= 0))
            projected = np.where(frozen, 0., g)
            norm = float(np.max(np.abs(projected)))
            if norm <= tol:
                reason = "stationary"
                break
            if step == max_iter:
                break
            accepted = False
            for attempt in range(2):
                if attempt:
                    if inverse is identity:
                        break
                    inverse = identity
                d = -(inverse @ projected)
                d[frozen] = 0.
                if not np.all(np.isfinite(d)):
                    continue
                alpha = 1.
                for _ in range(55):
                    y = np.clip(x + alpha*d, lo, hi)
                    s = y - x
                    slope = float(g @ s)
                    if slope < 0 and isfinite(slope):
                        trial = evaluate(y)
                        if isfinite(trial) and trial <= value + 1e-4*slope:
                            accepted = True
                            break
                    if not np.any(s):
                        break
                    alpha *= .5
                if accepted:
                    break
            if not accepted:
                reason = "line_search_failed"
                break
            old = g
            x, value = y, trial
            g = derivative(x, value)
            if g is None:
                continue
            z = g - old
            curvature = float(s @ z)
            if curvature > 1e-12*np.linalg.norm(s)*np.linalg.norm(z):
                hz = inverse @ z
                r = s / curvature
                inverse = (inverse + (curvature + z @ hz)*np.outer(r, r)
                           - np.outer(hz, r) - np.outer(r, hz))
        rows.append(dict(start_index=index, x=x.tolist(), value=value,
                         converged=reason == "stationary", reason=reason,
                         projected_gradient=norm, iterations=step, evaluations=calls-initial))
        if reason != "stationary":
            notes.append(f"Start {index} stopped with {reason}.")

    for i, seed in enumerate(seeds):
        search(i, seed)
    rows.sort(key=lambda r: (r["value"], not r["converged"]))
    return dict(status="partial" if notes else "complete", diagnostics=notes,
                best=rows[0] if rows else None, solutions=rows, evaluations=calls,
                global_search=False)


def _dot(a, b):
    return sum((x*y for x, y in zip(a, b)), Fraction(0))


def _psd_rank(A):
    """Rank by exact Schur complements, or None for an indefinite/negative form."""
    A = [r[:] for r in A]
    rank = 0
    for i, row in enumerate(A):
        p = row[i]
        if p < 0 or (not p and any(row[i+1:])):
            return None
        if p:
            rank += 1
            for j in range(i+1, len(A)):
                if row[j]:
                    m = row[j]/p
                    for k in range(j, len(A)):
                        A[j][k] -= m*row[k]
    return rank


def _refine(A, b, box, x, *, directions=False):
    """Solve stationarity equations on a proposed active face by exact RREF."""
    free = [j for j, (l, u) in enumerate(box) if l < x[j] < u]
    rows = [[A[i][j] for j in free] + [-b[i]-_dot(A[i], x)] for i in free]
    pivots = []
    for col in range(len(free)):
        r = len(pivots)
        pivot = next((k for k in range(r, len(rows)) if rows[k][col]), None)
        if pivot is None:
            continue
        rows[pivot], rows[r] = rows[r], rows[pivot]
        rows[r] = [v/rows[r][col] for v in rows[r]]
        for j, row in enumerate(rows):
            if j != r and row[col]:
                rows[j] = [a-row[col]*b for a, b in zip(row, rows[r])]
        pivots.append(free[col])
    if directions:
        basis = []
        for col, i in enumerate(free):
            if i in pivots:
                continue
            d = [Fraction(0)]*len(x)
            d[i] = Fraction(1)
            for j, row in zip(pivots, rows):
                d[j] = -row[col]
            intervals = [sorted(((l-t)/v, (u-t)/v)) for v,t,(l,u) in zip(d,x,box) if v]
            lower = max(a for a,b in intervals)
            upper = min(b for a,b in intervals)
            basis.append(dict(direction=list(map(str,d)), interval=[str(lower),str(upper)]))
        return basis
    if any(row[-1] for row in rows[len(pivots):]):
        return x
    y = x[:]
    for i, row in zip(pivots, rows):
        y[i] += row[-1]
    return y if all(l <= z <= u for z, (l,u) in zip(y, box)) else x


def quadratic_box(config):
    """Minimize 1/2 x^T A x + b^T x + c and check an exact box lower bound."""
    import numpy as np
    from . import __version__
    check_keys(config, {"matrix", "linear", "constant", "bounds", "starts",
                        "max_iter", "tol"}, "Box quadratic")
    linear = config.get("linear")
    if not isinstance(linear, list) or not 1 <= len(linear) <= 32:
        raise ValueError("Expected a linear term of dimension 1 to 32.")
    n = len(linear)

    def rows(name, width, count):
        values = config.get(name)
        if (not isinstance(values, list) or not 1 <= len(values) <= 256
                or (count and len(values) != count)
                or any(not isinstance(row, list) or len(row) != width for row in values)):
            raise ValueError(f"Invalid {name} dimensions.")
        return [list(map(point_number, row)) for row in values]

    A = rows("matrix", n, n)
    if A != [list(r) for r in zip(*A)]:
        raise ValueError("Expected a symmetric matrix.")
    b = list(map(point_number, linear))
    c = point_number(config.get("constant", 0))
    box = rows("bounds", 2, n)
    starts = rows("starts", n, None) if "starts" in config else [
        [(l+u)/2 for l,u in box], [l for l,u in box], [u for l,u in box]]
    if any(not l <= t <= u for x in starts for t, (l,u) in zip(x, box)):
        raise ValueError("Each start must lie inside ordered bounds.")

    def numeric(values):
        return np.array([list(map(finite_float, row)) for row in values])

    M, v = numeric(A), numeric([b])[0]
    constant = finite_float(c)
    report = minimize_box(lambda x: x @ (0.5*(M @ x) + v) + constant,
                          numeric(starts), numeric(box), gradient=lambda x: M @ x + v,
                          max_iter=config.get("max_iter", 400), tol=config.get("tol", 1e-7))
    report.update(task="quadratic-box", version=__version__, certificate=None, flat_dimension=None)
    if not report["best"]:
        return report

    def energy(x):
        return c + _dot(b, x) + _dot(x, [_dot(row,x) for row in A])/2

    # Reconstruct and, when possible, polish the candidate on its active face.
    # Include input seeds exactly, even when rounding changed an endpoint.
    def restore(t, l, u):
        return l if t == float(l) else u if t == float(u) else min(u, max(l, point_number(t)))

    candidates = starts + [[restore(t,l,u) for t,(l,u) in zip(row["x"],box)]
                           for row in report["solutions"]]
    candidates.sort(key=energy)
    candidates += [_refine(A,b,box,p) for p in candidates[:6]]
    x = min(candidates, key=lambda y: (energy(y), sum(t in pair for t,pair in zip(y,box))))
    f = energy(x)
    g = [_dot(row, x)+d for row,d in zip(A,b)]
    rank = _psd_rank(A)
    # If PSD fails, A+D is symmetric diagonally dominant with nonnegative diagonal.
    # The concave separable minorant has a minimum at a corner of the box.
    shift = [max(Fraction(0), sum(map(abs,row))-abs(row[i])-row[i]) if rank is None
             else Fraction(0) for i,row in enumerate(A)]
    lower = f + sum(min(s*(e-t)-d*(e-t)**2/2 for e in pair)
                    for t,s,d,pair in zip(x,g,shift,box))
    proven = lower == f
    cert = dict(psd=rank is not None, rank=rank, x=list(map(str,x)), value=str(f),
                lower_bound=str(lower), gap=str(f-lower), gradient=list(map(str,g)),
                diagonal_shift=list(map(str,shift)), domain="supplied_box")
    cert["global"] = proven
    report.update(certificate=cert, status="complete" if proven else "partial")
    if proven:
        cert["flat_directions"] = _refine(A,b,box,x,directions=True)
        report["flat_dimension"] = len(cert["flat_directions"])
        report["best_numeric"] = report["best"]
        report["best"] = dict(x=list(map(finite_float,x)), value=finite_float(f), converged=True,
                              projected_gradient=0., reason="exact_box_certificate")
    else:
        report["diagnostics"].append("A nonzero exact bound gap leaves global optimality unresolved.")
    return report
