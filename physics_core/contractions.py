# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Sparse Einstein contractions with explicit output and exact commutative coefficients."""
from __future__ import annotations

from collections import Counter, defaultdict
from collections.abc import Mapping
from fractions import Fraction
from itertools import combinations
import re
from string import ascii_letters

from .lie import ResourceLimit
from .schema import check_keys

_DEFAULTS = dict(max_operations=2_000_000, max_entries=500_000, max_degree=32, max_terms=5000)


def _parse_labels(expression, strict):
    if not isinstance(expression, str) or len(expression) > 1024 or type(strict) is not bool:
        raise ValueError("Use an expression of at most 1024 characters and Boolean strict.")
    compact = "".join(expression.split())
    if not re.fullmatch(r"[A-Za-z,]*->[A-Za-z]*", compact):
        raise ValueError("Use single-letter indices and an explicit output, e.g. ij,jk->ik.")
    left, output = compact.split("->")
    inputs = left.split(",")
    if len(inputs) > 64:
        raise ValueError("At most 64 operands are supported.")
    counts = Counter("".join(inputs))
    if len(output) != len(set(output)) or not set(output) <= counts.keys():
        raise ValueError("Output indices must be distinct and occur in the input.")
    if strict and any(n != (1 if i in output else 2) for i, n in counts.items()):
        raise ValueError("Free indices must occur once, summed indices twice. Use strict=false for einsum.")
    # Fix the external labels and tensor order. Rename dummy variables by first use.
    unused = (i for i in ascii_letters if i not in output)
    rename = {i: next(unused) for i in counts if i not in output}
    return inputs, output, rename, compact.translate(str.maketrans(rename))


def canonicalize_indices(expression, *, strict=True):
    """Rename summed labels without moving tensor slots, operands or free indices."""
    return _parse_labels(expression, strict)[3]


def _validate_dimensions(inputs, dimensions):
    if not isinstance(dimensions, Mapping) or set(dimensions) != set("".join(inputs)):
        raise ValueError("Give a dimension for every input label and no other labels.")
    if any(type(n) is not int or n < 1 for n in dimensions.values()):
        raise ValueError("All dimensions must be positive integers.")


def _positive_limits(values):
    if any(type(x) is not int or x < 1 for x in values.values()):
        raise ValueError("Contraction budgets must be positive integers.")


class _Work:
    def __init__(self, limits, *, symbolic=False):
        _positive_limits(limits)
        self.max_entries = limits["max_entries"]
        self.max_operations = limits["max_operations"]
        self.peak_entries = self.products = self.used = 0
        self.poly = None
        if symbolic:
            from .algebra import _Budget
            self.poly = _Budget(limits["max_degree"], limits["max_terms"], self.max_operations)

    def charge(self, count):
        if self.poly:
            self.poly.charge(count)
        else:
            self.used += count
            if self.used > self.max_operations:
                raise ResourceLimit("Contraction exceeds max_operations.")

    def observe(self, entries):
        if entries > self.max_entries:
            raise ResourceLimit("A sparse input or intermediate exceeds max_entries.")
        self.peak_entries = max(self.peak_entries, entries)

    def accumulate(self, data, key, value):
        if key in data:
            self.charge(1)
            value = data[key] + value
        if self.poly:
            self.poly.check(value)
        elif isinstance(value, (int, Fraction)) and max(
                value.numerator.bit_length(), value.denominator.bit_length()) > 8192:
            raise ResourceLimit("Contraction exceeds the rational coefficient bit budget.")
        if value:
            data[key] = value
            self.observe(len(data))
        else:
            data.pop(key, None)


def _exact(value):
    if type(value) is int or isinstance(value, Fraction):
        return value
    if not type(value).__module__.startswith("sympy."):
        raise ValueError("Use integer, Fraction or exact SymPy scalar entries.")
    import sympy as sp
    if (not isinstance(value, sp.Expr) or value.is_commutative is not True
            or value.has(sp.Float, sp.nan, sp.oo, -sp.oo, sp.zoo)):
        raise ValueError("SymPy entries must be exact finite commutative scalar expressions.")
    return value


def _rational(value):
    if type(value) is int:
        return value
    if (not isinstance(value, str) or len(value) > 1024
            or not re.fullmatch(r"[+-]?[0-9]+(?:/[0-9]+)?", value)):
        raise ValueError("Use exact integers or rational strings, or declare real_symbols.")
    try:
        return Fraction(value)
    except ZeroDivisionError as exc:
        raise ValueError("Zero denominator in contraction input.") from exc


def _prepare(inputs, operands, dimensions, work, convert, *, json_mode):
    if not isinstance(operands, (list, tuple)) or len(operands) != len(inputs):
        raise ValueError("Supply one operand per input label sequence.")
    tables = []
    for labels, operand in zip(inputs, operands):
        if not isinstance(operand, list if json_mode else Mapping):
            raise ValueError("Supply a sparse list of [indices, value] pairs." if json_mode else
                             "Supply a mapping from index tuples to exact coefficients.")
        work.observe(len(operand))
        work.charge((1 + len(labels)) * len(operand))
        data = {}
        for pair in (operand if json_mode else operand.items()):
            if not isinstance(pair, (tuple, list)) or len(pair) != 2:
                raise ValueError("An entry must contain exactly indices and value.")
            key, value = pair
            if (not isinstance(key, (list, tuple)) or len(key) != len(labels)
                    or any(type(i) is not int or not 0 <= i < dimensions[s]
                           for i, s in zip(key, labels))):
                raise ValueError(f"Invalid coordinate for '{labels}'. Use zero-based indices in range.")
            key = tuple(key)
            if key in data:
                raise ValueError("A sparse operand must not repeat a coordinate.")
            data[key] = convert(value)
        tables.append(data)
    return tables


def _project(labels, data, keep, work):
    # Repetition within one operand selects a diagonal. Off-diagonal values
    # have already been validated, exactly like contributions to the sum.
    first, equal = {}, []
    for position, label in enumerate(labels):
        if label in first:
            equal.append((first[label], position))
        else:
            first[label] = position
    selected = [first[s] for s in keep]
    result = {}
    work.charge((1 + len(equal) + len(selected)) * len(data))
    for key, value in data.items():
        if any(key[i] != key[j] for i, j in equal):
            continue
        work.accumulate(result, tuple(key[j] for j in selected), value)
    return keep, result


def _join(left, right, keep, work):
    # Index the smaller support, then multiply only tuples whose shared slots agree.
    if len(left[1]) > len(right[1]):
        left, right = right, left
    a, x = left
    b, y = right
    shared = [s for s in a if s in b]
    indices_a, indices_b = [a.index(s) for s in shared], [b.index(s) for s in shared]
    out_slots = [(0, a.index(s)) if s in a else (1, b.index(s)) for s in keep]
    work.charge((len(x) + len(y)) * (1 + len(shared)))
    buckets = defaultdict(list)
    for key, value in x.items():
        buckets[tuple(key[j] for j in indices_a)].append((key, value))
    result = {}
    for ky, vy in y.items():
        matches = buckets.get(tuple(ky[j] for j in indices_b), ())
        work.charge(len(matches) * (1 + len(keep)))
        for kx, vx in matches:
            if work.poly:
                work.charge(len(vx) * len(vy))
            work.products += 1
            keys = kx, ky
            key = tuple(keys[o][i] for o, i in out_slots)
            work.accumulate(result, key, vx * vy)
    return keep, result


def _compute(inputs, output, tables, work):
    occurrences = Counter(s for group in inputs for s in set(group))
    parts = []
    for group, data in zip(inputs, tables):
        unique = dict.fromkeys(group)
        keep = "".join(k for k in unique if k in output or occurrences[k] > 1)
        parts.append(_project(group, data, keep, work))
    if any(not data for _, data in parts):
        return {}
    while len(parts) > 1:
        # Avoid Cartesian products while there are connected pairs left.
        def score(pair):
            i, j = pair
            a, x = parts[i]
            b, y = parts[j]
            common = len(set(a).intersection(b))
            return (not common, len(x) * len(y), -common)

        work.charge(len(parts) * (len(parts)-1) // 2)
        i, j = min(combinations(range(len(parts)), 2), key=score)
        right, left = parts.pop(j), parts.pop(i)
        needed = set(output).union(*(labels for labels, _ in parts))
        keep = "".join(s for s in dict.fromkeys(left[0] + right[0]) if s in needed)
        merged = _join(left, right, keep, work)
        if not merged[1]:
            return {}
        parts.append(merged)
    labels, data = parts[0]
    return data if labels == output else _project(labels, data, output, work)[1]


def contract(expression, operands, *, dimensions, strict=True,
             max_operations=2_000_000, max_entries=500_000):
    """Contract sparse tuple-keyed arrays. Missing components, including (), mean zero.

    Coefficients are integers, Fraction objects or trusted exact commutative
    SymPy expressions. No conjugation, slot symmetry or metric is implicit.
    """
    inputs, output, _, _ = _parse_labels(expression, strict)
    _validate_dimensions(inputs, dimensions)
    work = _Work(dict(max_operations=max_operations, max_entries=max_entries))
    tables = _prepare(inputs, operands, dimensions, work, _exact, json_mode=False)
    return _compute(inputs, output, tables, work)


def _resolve_operands(inputs, dimensions, config):
    raw = config.get("operands")
    tensors = config.get("tensors", {})
    if (not isinstance(raw, list) or len(raw) != len(inputs)
            or not isinstance(tensors, dict)
            or any(not isinstance(k, str) or not k for k in tensors)):
        raise ValueError("Supply operands in order, with optional named tensors.")
    values, shapes = [], {}
    for labels, item in zip(inputs, raw):
        if isinstance(item, str):
            if item not in tensors:
                raise ValueError(f"Undefined tensor '{item}'.")
            shape = tuple(dimensions[k] for k in labels)
            if shapes.setdefault(item, shape) != shape:
                raise ValueError("A named tensor cannot have different shapes in different slots.")
            item = tensors[item]
        values.append(item)
    if shapes.keys() != tensors.keys():
        raise ValueError("Unused named tensor.")
    return values


def analyze_contraction(config):
    """JSON entry point. Optional symbolic input uses the Core polynomial parser."""
    from . import __version__
    check_keys(config, {"expression", "dimensions", "operands", "tensors", "strict",
                        "real_symbols", *_DEFAULTS}, "Sparse contraction")
    expression = config.get("expression")
    strict = config.get("strict", True)
    inputs, output, rename, canonical = _parse_labels(expression, strict)
    dims = config.get("dimensions")
    _validate_dimensions(inputs, dims)
    operands = _resolve_operands(inputs, dims, config)
    names = config.get("real_symbols", [])
    if not isinstance(names, list) or any(not isinstance(s, str) for s in names):
        raise ValueError("real_symbols must be a list of names.")
    limits = {k: config.get(k, default) for k, default in _DEFAULTS.items()}
    work = _Work(limits, symbolic=bool(names))
    result = dict(version=__version__, task="contract", expression=expression, strict=strict,
                  canonical_expression=canonical, index_map=rename,
                  canonical_dimensions={rename.get(k, k): n for k, n in dims.items()},
                  output=output, shape=[dims[i] for i in output], real_symbols=names,
                  status="partial", diagnostics=[], result=None, limits=limits)
    try:
        if names:
            from .algebra import _parse, _ring, _symbols
            work.charge(len(names))
            symbols = _symbols(names)
            if len(symbols) > limits["max_terms"]:
                raise ResourceLimit("Too many real symbols.")
            tables = _prepare(inputs, operands, dims, work,
                              lambda v: _parse(v, symbols, work.poly), json_mode=True)
            ring = _ring(symbols, (v for table in tables for v in table.values()), work.poly)
            for table in tables:
                for key, expr in table.items():
                    table[key] = work.poly.check(ring.from_expr(expr))
        else:
            tables = _prepare(inputs, operands, dims, work, _rational, json_mode=True)
        data = _compute(inputs, output, tables, work)
        result.update(status="complete", result=[
            [list(key), str(value.as_expr() if names else value)] for key, value in sorted(data.items())])
    except ResourceLimit as exc:
        result["diagnostics"].append(str(exc))
    result.update(operations=work.poly.used if work.poly else work.used,
                  products=work.products, peak_entries=work.peak_entries)
    return result
