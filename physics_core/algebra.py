# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact, budgeted polynomial equations and rank loci for real parameters."""
from __future__ import annotations

import ast
from collections import deque
from itertools import chain, combinations, islice, product
from math import comb

try:
    import sympy as sp
except ImportError as exc:
    raise ImportError("Polynomial tools require physics-core[symbolic] (SymPy 1.13 or 1.14).") from exc

from .intertwiner import basis_invariants, unitary_intertwiner
from .lie import ResourceLimit
from .schema import check_keys
from .symbolic import flavour_symbols


def _positive(n):
    if type(n) is not int or n <= 0:
        raise ValueError("Budgets must be positive integers.")
    return n


class _Budget:
    def __init__(self, max_degree, max_terms, max_operations):
        self.degree = _positive(max_degree)
        self.terms = _positive(max_terms)
        self.limit = _positive(max_operations)
        self.used = 0

    def charge(self, cost=1):
        self.used += cost
        if self.used > self.limit:
            raise ResourceLimit("Polynomial work exceeds max_operations.")

    def size(self, degree, count):
        if degree > self.degree:
            raise ResourceLimit("Polynomial degree exceeds max_degree.")
        if count > self.terms:
            raise ResourceLimit("Polynomial support exceeds max_terms.")

    def check(self, poly):
        self.size(max((sum(m) for m in poly), default=0), len(poly))
        self.charge(1+len(poly))
        return poly


def _symbols(raw):
    if isinstance(raw, dict):
        if any(not isinstance(s, sp.Symbol) or k != str(s) for k, s in raw.items()):
            raise ValueError("Invalid real-symbol mapping.")
        raw = list(raw.values())
    if not isinstance(raw, (list, tuple)) or not raw:
        raise ValueError("Supply at least one real variable.")
    if all(isinstance(v, str) for v in raw):
        return tuple(flavour_symbols(list(raw)).values())
    if any(not isinstance(v, sp.Symbol) or v.is_real is not True for v in raw):
        raise ValueError("Use names or real SymPy symbols.")
    flavour_symbols([str(v) for v in raw])
    return tuple(raw)


def _parse(value, symbols, budget, *, expanded=False):
    """Build a polynomial from a short AST without passing user strings to SymPy."""
    budget.charge()
    names = {str(v): v for v in symbols}

    def validate(poly):
        budget.size(poly.total_degree(), len(poly.terms()))
        for c in poly.coeffs():
            if c.is_real is not True or c.is_algebraic is not True or c.is_finite is not True:
                raise ValueError("Coefficients must be real algebraic numbers.")
            if c.is_Rational and max(abs(int(c.p)).bit_length(), int(c.q).bit_length()) > 8192:
                raise ResourceLimit("Polynomial coefficient exceeds the integer bit budget.")
        return poly

    def to_poly(expr):
        if expr.has(sp.Float) or expr.free_symbols-set(symbols):
            raise ValueError("No floats or unlisted symbols are allowed.")
        try:
            return validate(sp.Poly(expr, *symbols, domain="EX"))
        except sp.PolynomialError as exc:
            raise ValueError("Expected a polynomial in the listed variables.") from exc

    def mul(a, b):
        budget.charge(len(a.terms()) * len(b.terms()))
        budget.size(a.total_degree()+b.total_degree(), 1)
        return validate(a*b)

    def visit(node):
        budget.charge()
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return to_poly(sp.Integer(node.value))
        if isinstance(node, ast.Name) and node.id in names:
            return to_poly(names[node.id])
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            a = visit(node.operand)
            return -a if isinstance(node.op, ast.USub) else a
        if isinstance(node, ast.Call) and isinstance(node.func, ast.Name) and node.func.id == "sqrt" and (
                len(node.args) == 1 and not node.keywords):
            a = visit(node.args[0]).as_expr()
            if a.is_Rational and a >= 0:
                if max(int(a.p).bit_length(), int(a.q).bit_length()) > 256:
                    raise ResourceLimit("A radical exceeds the coefficient bit budget.")
                return to_poly(sp.sqrt(a))
            raise ValueError("Only square roots of nonnegative rational constants are accepted.")
        if isinstance(node, ast.BinOp):
            left = visit(node.left)
            if isinstance(node.op, ast.Pow):
                if not isinstance(node.right, ast.Constant) or type(node.right.value) is not int or node.right.value < 0:
                    raise ValueError("Use nonnegative integer powers.")
                k = node.right.value
                budget.size(k, 1)
                val = to_poly(sp.S.One)
                while k:
                    if k % 2:
                        val = mul(val, left)
                    k //= 2
                    if k:
                        left = mul(left, left)
                return val
            right = visit(node.right)
            if isinstance(node.op, ast.Add):
                return validate(left+right)
            if isinstance(node.op, ast.Sub):
                return validate(left-right)
            if isinstance(node.op, ast.Mult):
                return mul(left, right)
            if isinstance(node.op, ast.Div):
                q = right.as_expr()
                if not right.is_ground or q.is_zero is not False:
                    raise ValueError("Only a nonzero constant denominator is allowed.")
                return mul(left, to_poly(1/q))
        raise ValueError("Use exact numbers, declared variables, +, -, *, /, ** and sqrt.")

    if type(value) is int:
        value = sp.Integer(value)
    if isinstance(value, sp.Expr):
        return to_poly(value).as_expr()
    if not isinstance(value, str) or len(value) > (16384 if expanded else 4096):
        raise ValueError("Expected an exact polynomial expression.")
    try:
        tree = ast.parse(value.strip(), mode="eval")
    except (SyntaxError, RecursionError) as exc:
        raise ValueError("Invalid polynomial expression.") from exc
    nodes = sum(1 for _ in ast.walk(tree))
    extended = expanded and (nodes > 2048 or len(value)>4096)
    if nodes <= 256 and not extended:
        return visit(tree.body).as_expr()
    # A generated beta function can be a long, flat sum of small monomials.
    # Only split its left additive spine. Keep the original limit for each
    # operand and charge each addition to the same shared polynomial budget.
    if nodes > (8192 if expanded else 2048):
        raise ResourceLimit("Polynomial sum exceeds the syntax budget.")
    pending = []
    node = tree.body
    while isinstance(node, ast.BinOp) and isinstance(node.op, (ast.Add, ast.Sub)):
        budget.charge()
        pending.append((isinstance(node.op, ast.Sub), node.right))
        node = node.left
    if any(sum(1 for _ in ast.walk(term)) >= 256 for _,term in [(False,node),*pending]):
        raise ResourceLimit("Individual polynomial operand exceeds the syntax budget.")
    if extended:
        # Only flat, already expanded sums qualify for the wider transport
        # limit. Short operands keep exactly the usual checked AST grammar.
        if not pending or len(pending)>=512:
            raise ResourceLimit("Use a sum of 2 to 512 small monomials.")
        terms = []
        for subtract, operand in [(False,node), *reversed(pending)]:
            if (sum(1 for _ in ast.walk(operand))>64
                    or operand.end_lineno != operand.lineno
                    or operand.end_col_offset-operand.col_offset > 512):
                raise ResourceLimit("Long polynomial requires short monomial operands.")
            poly = visit(operand)
            if len(poly.terms()) != 1:
                raise ResourceLimit("Long polynomial must be expanded.")
            terms.append((-poly if subtract else poly).as_expr())
        budget.charge(len(terms))
        return to_poly(sp.Add(*terms)).as_expr()
    total = visit(node)
    for subtract, term in reversed(pending):
        part = visit(term)
        total = validate(total-part if subtract else total+part)
    return total.as_expr()


def polynomial_expression(value, symbols, *, max_degree=32, max_terms=5000, max_operations=200000, expanded=False):
    return _parse(value, _symbols(symbols), _Budget(max_degree, max_terms, max_operations), expanded=expanded)


def _ring(symbols, expressions, budget):
    extensions = set()
    for expr in set(expressions):
        coefficients = sp.Poly(expr, *symbols, domain="EX").coeffs()
        extensions.update(x for x in coefficients if not x.is_Rational)
    if len(extensions) > 32:
        raise ResourceLimit("Too many distinct algebraic coefficients.")
    return real_coefficient_field(extensions, budget.degree).poly_ring(*symbols).ring


def real_coefficient_field(numbers, max_degree):
    """Common real ground field. Reject expensive composite radicals early."""
    _positive(max_degree)
    # Retain the first sorted primitive element to keep existing generator signs.
    extensions = {v for v in numbers if not v.is_Rational}
    if not extensions:
        return sp.QQ
    if any(x.is_real is not True or x.is_algebraic is not True for x in extensions):
        raise ResourceLimit("The constraint coefficients must be certified real algebraic numbers.")
    field = sp.QQ
    seen = set()
    for c in sorted(extensions, key=sp.default_sort_key):
        if -c in seen:
            continue
        seen.add(c)
        if len(c.atoms(sp.Pow)) > 1 and sp.minpoly(c, polys=True).degree() > max_degree:
            raise ResourceLimit("Algebraic coefficient field exceeds max_degree.")
        try:
            field.from_sympy(c)
        except sp.polys.polyerrors.CoercionFailed:
            field = (sp.QQ.algebraic_field(c) if field.is_QQ else
                     sp.QQ.algebraic_field(field.ext.as_expr(), c))
            if field.ext.minpoly.degree() > max_degree:
                raise ResourceLimit("Algebraic coefficient field exceeds max_degree.")
    return field


def _divides(a, b):
    return all(x <= y for x, y in zip(a, b))


def _diff(a, b):
    return tuple(x-y for x, y in zip(a, b))


def _reduce(poly, basis, budget):
    remainder = poly.ring.zero
    while poly:
        leading, factor = poly.LM, poly.LC
        for g in basis:
            budget.charge()
            if _divides(g.LM, leading):
                # Every divisor is monic.
                poly = budget.check(poly-g.mul_monom(_diff(leading, g.LM)).mul_ground(factor))
                break
        else:
            term = poly.ring.from_dict({leading: factor})
            remainder += term
            poly = poly-term
            budget.charge()
    return budget.check(remainder)


def _groebner(ring, polys, budget):
    """Buchberger over a number field, monic lex order and explicit reduction limits."""
    basis, pending = [], deque()
    def add(poly):
        reduced = _reduce(poly, basis, budget)
        if not reduced:
            return False
        if reduced.is_ground:
            return True
        poly = reduced.monic()
        for i, g in enumerate(basis):
            budget.charge()
            if any(x*y for x, y in zip(g.LM, poly.LM)):
                pending.append((i, len(basis)))
        basis.append(poly)
        if len(basis) > budget.terms:
            raise ResourceLimit("Ideal basis exceeds max_terms.")
        return False
    for f in polys:
        if f and add(f):
            return [ring.one]
    while pending:
        i, j = pending.popleft()
        a, b = basis[i], basis[j]
        lcm = tuple(map(max, a.LM, b.LM))
        s = budget.check(a.mul_monom(_diff(lcm, a.LM))-b.mul_monom(_diff(lcm, b.LM)))
        if add(s):
            return [ring.one]
    small = [p for i, p in enumerate(basis)
             if not any(j != i and _divides(g.LM, p.LM) for j, g in enumerate(basis))]
    result = [_reduce(p, small[:i]+small[i+1:], budget).monic() for i, p in enumerate(small)]
    return sorted(result, key=lambda p: p.LM, reverse=True)

def _as_text(values):
    return [str(g.as_expr()) for g in values]


def _positive_definite(poly):
    """A small real emptiness certificate, distinct from complex unit ideal."""
    if not poly or not poly.get((0,)*poly.ring.ngens):
        return False
    for m, c in poly.items():
        if any(k % 2 for k in m) or poly.ring.domain.to_sympy(c).is_positive is not True:
            return False
    return True


def _samples(basis, symbols):
    # This finite list can establish existence only, never non-existence.
    n = len(symbols)
    grid = (0, 1, -1, 2, -2, 3, -3)
    yield from islice(product(grid, repeat=n), 60)
    # The reduced lex basis of a consistent linear system has one pivot
    # per nonzero row. Free coordinates are absent from the pivot set.
    if basis and all(max(sum(m) for m in f) <= 1 for f in basis):
        pivots = {symbols[g.LM.index(1)]: g.as_expr() for g in basis}
        free = [s for s in symbols if s not in pivots]
        for trial in islice(product(grid, repeat=len(free)), 20):
            point = dict(zip(free, trial))
            for var, eq in pivots.items():
                point[var] = sp.expand((var-eq).xreplace(point))
            yield tuple(point[s] for s in symbols)
    if n > 2:
        for k in range(n):
            yield tuple(int(i == k) for i in range(n))
        yield tuple(range(1, n+1))
    # Supplement with exact real roots for univariate linear / quadratic eliminants.
    if n <= 4:
        choices = []
        for symbol in symbols:
            roots = None
            for g in basis:
                expr = g.as_expr()
                if expr.free_symbols == {symbol}:
                    p = sp.Poly(expr, symbol, extension=True)
                    if p.degree() <= 2:
                        roots = [r for r in sp.roots(p) if r.is_real is True]
                        break
            choices.append(roots if roots is not None else grid[:3])
        yield from islice(product(*choices), 60)


def _facts(ring, basis, symbols, budget, previous=None):
    unit = basis == [ring.one]
    empty = unit or any(_positive_definite(p) for p in basis)
    out = dict(groebner_basis=_as_text(basis), unit_ideal=unit,
               real_status="empty" if empty else "unknown", witness=None)
    if previous is not None:
        out.update(rank_status="empty" if empty or previous == basis else "unknown", rank_witness=None)
    if empty:
        return out
    for point in _samples(basis, symbols):
        subs = dict(zip(symbols, point))
        budget.charge(1 + sum(map(len, basis)))
        if any(sp.simplify(f.as_expr().xreplace(subs)).is_zero is not True for f in basis):
            continue
        witness = {str(k): str(v) for k, v in subs.items()}
        if out["witness"] is None:
            out.update(witness=witness, real_status="witnessed")
        if previous is None or out.get("rank_status") == "empty":
            break
        if any(sp.simplify(f.as_expr().xreplace(subs)).is_zero is False for f in previous):
            out.update(rank_witness=witness, rank_status="witnessed")
            break
    if out.get("rank_status") == "unknown":
        # Rank exactly r excludes rank <= r-1. On real points an OR of
        # polynomial disequalities is equivalent to a nonzero sum of squares.
        rem = [_reduce(f, basis, budget) for f in previous]
        squares = ring.zero
        for f in rem:
            budget.charge(len(f)**2)
            squares = budget.check(squares+f**2)
        if not squares:
            out["rank_status"] = "empty"
        elif not squares.is_ground:
            var = sp.Dummy("inverse", real=True)
            ext = ring.domain.poly_ring(*symbols, var).ring
            lifted = [ext.from_expr(p.as_expr()) for p in basis]
            lifted.append(ext.from_expr(1-var*squares.as_expr()))
            if _groebner(ext, lifted, budget) == [ext.one]:
                out["rank_status"] = "empty"
    return out


class PolynomialIdeal:
    """An exact lexicographic ideal over Q or a finite real algebraic extension."""
    def __init__(self, symbols, relations=(), *, max_operations=200000,
                 max_degree=32, max_terms=5000):
        self.symbols = _symbols(symbols)
        self._budget = _Budget(max_degree, max_terms, max_operations)
        if not isinstance(relations, (list, tuple)):
            raise ValueError("relations must be a list of polynomials set to zero.")
        equations = [_parse(f, self.symbols, self._budget) for f in relations]
        self._ring = _ring(self.symbols, equations, self._budget)
        self._basis = _groebner(self._ring, map(self._ring.from_expr, equations), self._budget)

    @property
    def operations(self):
        return self._budget.used

    @property
    def groebner_basis(self):
        return tuple(f.as_expr() for f in self._basis)

    @property
    def unit_ideal(self):
        return self._basis == [self._ring.one]

    def reduce(self, polynomial):
        expr = _parse(polynomial, self.symbols, self._budget)
        ring, basis = self._ring, self._basis
        try:
            poly = ring.from_expr(expr)
        except (ValueError, sp.polys.polyerrors.BasePolynomialError):
            ring = _ring(self.symbols, [*self.groebner_basis, expr], self._budget)
            basis = [ring.from_expr(f.as_expr()) for f in basis]
            poly = ring.from_expr(expr)
        return _reduce(poly, basis, self._budget).as_expr()

    def contains(self, polynomial):
        return self.reduce(polynomial) == 0

    def describe(self):
        return _facts(self._ring, self._basis, self.symbols, self._budget)


def analyze_relations(configuration, *, max_operations=200000, max_degree=32, max_terms=5000):
    """Public JSON report. Membership is ordinary ideal membership, not a real radical test."""
    from . import __version__
    check_keys(configuration, {"real_symbols", "relations", "queries"}, "Polynomial configuration")
    names = configuration.get("real_symbols")
    if not isinstance(names, list) or any(not isinstance(x, str) for x in names):
        raise ValueError("Provide a list of real symbol names.")
    equations, queries = configuration.get("relations", []), configuration.get("queries", [])
    if not isinstance(equations, list) or not isinstance(queries, list):
        raise ValueError("relations and queries must be lists.")
    result = dict(task="relations", version=__version__, status="partial", real_symbols=names,
                  relations=equations, queries=[], diagnostics=[], operations=0, order="lex",
                  limits=dict(max_operations=max_operations, max_degree=max_degree, max_terms=max_terms),
                  scope="Ordinary polynomial ideal membership. No general real radical decision.")
    try:
        ideal = PolynomialIdeal(names, equations, max_operations=max_operations,
                                max_degree=max_degree, max_terms=max_terms)
        result.update(ideal.describe())
        for query in queries:
            remainder = ideal.reduce(query)
            result["queries"].append(dict(polynomial=query, remainder=str(remainder),
                                          member=remainder == 0))
        result.update(status="complete", operations=ideal.operations)
        if result["unit_ideal"]:
            result["diagnostics"].append("Inconsistent equations. Ideal membership is vacuous.")
    except ResourceLimit as error:
        result["diagnostics"].append(str(error))
        if "ideal" in locals():
            result["operations"] = ideal.operations
    return result


def _compress(data, budget):
    """Eliminate constant pivots using polynomial row operations with constant inverse."""
    pivots = []
    while True:
        pivot = next((key for key in sorted(data) if data[key].is_ground), None)
        if pivot is None:
            break
        i, j = pivot
        p = data[pivot].LC
        row = [(c, v.quo_ground(p)) for (r, c), v in data.items() if r == i and c != j]
        col = [(r, v) for (r, c), v in data.items() if c == j and r != i]
        budget.charge(len(data))
        data = {(r, c):v for (r, c), v in data.items() if r != i and c != j}
        for r, a in col:
            for c, b in row:
                budget.charge(len(a)*len(b))
                diff = budget.check(data.get((r, c), a.ring.zero)-a*b)
                if diff:
                    data[r,c] = diff
                else:
                    data.pop((r,c), None)
        pivots.append([i, j])
    # Clean zero and proportional rows / columns. Only constant rescalings.
    for axis in (0, 1):
        retained, seen = set(), set()
        for key in sorted({idx[axis] for idx in data}):
            items = sorted((idx[1-axis], p) for idx, p in data.items() if idx[axis] == key)
            scalar = items[0][1].LC
            profile = tuple((col, v.quo_ground(scalar)) for col, v in items)
            if profile not in seen:
                retained.add(key)
                seen.add(profile)
        data = {idx:v for idx,v in data.items() if idx[axis] in retained}
    return data, pivots


def rank_strata(matrix, symbols, relations=(), *, max_minors=4096, max_degree=32,
                max_terms=5000, max_operations=200000):
    """All nested ideals for rank(A) <= r, never inferred solely from sampled ranks."""
    _positive(max_minors)
    budget = _Budget(max_degree, max_terms, max_operations)
    syms = _symbols(symbols)
    if not isinstance(relations, (list,tuple)):
        raise ValueError("relations must be polynomials set to zero.")
    if isinstance(matrix, sp.MatrixBase):
        n, m = matrix.shape
        raw = matrix.todok()
    elif isinstance(matrix, (list,tuple)) and all(isinstance(row, (list,tuple)) for row in matrix):
        n, m = len(matrix), len(matrix[0]) if matrix else 0
        if any(len(row) != m for row in matrix):
            raise ValueError("Ragged matrix.")
        raw = {(i,j): value for i,row in enumerate(matrix) for j,value in enumerate(row)}
    else:
        raise ValueError("Expected a polynomial matrix.")
    budget.charge(len(raw)+min(n,m))
    equations = [_parse(f, syms, budget) for f in relations]
    if any(type(v) not in (int, str) and not isinstance(v, sp.Expr) for v in raw.values()):
        raise ValueError("Expected exact polynomial matrix entries.")
    values = {v:_parse(v, syms, budget) for v in set(raw.values())}
    ring = _ring(syms, equations+list(values.values()), budget)
    base = _groebner(ring, map(ring.from_expr, equations), budget)
    converted = {k:_reduce(ring.from_expr(v), base, budget) for k,v in values.items()}
    data, pivots = _compress({idx:converted[v] for idx,v in raw.items() if converted[v]}, budget)
    rows = sorted({i for i,j in data})
    cols = sorted({j for i,j in data})
    offset = len(pivots)
    loci, previous, minors = [], [ring.one], 0
    cache = {}

    def determinant(rs, cs):
        key = rs, cs
        if key in cache:
            return cache[key]
        if not rs:
            return ring.one
        budget.charge(len(cs))
        total = ring.zero
        for i, c in enumerate(cs):
            v = data.get((rs[0], c))
            if v is not None:
                sub = determinant(rs[1:], cs[:i]+cs[i+1:])
                budget.charge(len(v)*len(sub))
                total = budget.check(total+(-1 if i%2 else 1)*v*sub)
        cache[key] = total
        return total

    for rank in range(min(n,m)+1):
        k = rank+1-offset
        count = 0
        if k <= 0 or base == [ring.one]:
            basis = [ring.one]
        elif k > min(len(rows),len(cols)):
            basis = base
        else:
            count = comb(len(rows), k)*comb(len(cols), k)
            minors += count
            if minors > max_minors:
                raise ResourceLimit("Determinantal loci exceed max_minors after constant-pivot elimination.")
            generators = (determinant(rs,cs) for rs in combinations(rows,k) for cs in combinations(cols,k))
            basis = _groebner(ring, chain(base, generators), budget)
        locus = _facts(ring, basis, syms, budget, previous)
        loci.append(dict(rank=rank, minor_count=count, **locus))
        previous = basis
    return {"rank_offset": offset, "reduced_shape": [len(rows), len(cols)], "rank_at_most": loci,
            "operations": budget.used, "minors": minors, "constant_pivots": pivots,
            "reduced_entries": [[i, j, str(v.as_expr())] for (i, j), v in sorted(data.items())],
            "reduced_rows": rows, "reduced_columns": cols}
