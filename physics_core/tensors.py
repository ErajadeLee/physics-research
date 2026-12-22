# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact invariant tensors from explicit continuous or finite generator actions."""

from __future__ import annotations

from fractions import Fraction
from itertools import product
from math import prod
from collections.abc import Mapping

from .finite import Cyclotomic


class TensorResourceLimit(ValueError):
    """The requested exact tensor space exceeds an explicit construction limit."""


def decode_exact(value):
    """Decode portable exact coefficients, rejecting machine floating point."""
    if isinstance(value, (Fraction, Cyclotomic)):
        return value
    if type(value) is int:
        return Fraction(value)
    if isinstance(value, str):
        try:
            return Fraction(value)
        except (ValueError, ZeroDivisionError) as error:
            raise ValueError("Use a rational string for an exact matrix coefficient.") from error
    if isinstance(value, Mapping):
        if set(value) == {"cyclotomic_order", "coefficients"}:
            order = value["cyclotomic_order"]
            coefficients = value["coefficients"]
            if not isinstance(coefficients, (list, tuple)):
                raise ValueError("Cyclotomic coefficients must be a list of exact rationals.")
            return Cyclotomic(order, [decode_rational(item) for item in coefficients])
        if set(value) == {"root_of_unity"}:
            pair = value["root_of_unity"]
            if not isinstance(pair, (list, tuple)) or len(pair) != 2 or any(type(x) is not int for x in pair):
                raise ValueError("root_of_unity needs [order, integer_exponent].")
            return Cyclotomic.root(*pair)
    raise ValueError("Matrix entries must be exact integers, rationals, or cyclotomic values.")


def decode_rational(value):
    result = decode_exact(value)
    if isinstance(result, Cyclotomic):
        return result.as_rational()
    return result


def encode_exact(value):
    """Convert exact coefficients or nested result data into JSON-safe values."""
    if isinstance(value, Cyclotomic):
        return value.to_json()
    if isinstance(value, Fraction):
        return value.numerator if value.denominator == 1 else str(value)
    if isinstance(value, Mapping):
        return {str(key): encode_exact(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [encode_exact(item) for item in value]
    return value


json_encode = encode_exact


def _matrix(value, dimension, max_entries):
    if dimension * dimension > max_entries:
        raise TensorResourceLimit(f"A dense slot matrix exceeds max_entries={max_entries}.")
    if not isinstance(value, (list, tuple)) or len(value) != dimension:
        raise ValueError(f"A slot action must be a {dimension} by {dimension} matrix.")
    rows = []
    for row in value:
        if not isinstance(row, (list, tuple)) or len(row) != dimension:
            raise ValueError(f"A slot action must be a {dimension} by {dimension} matrix.")
        rows.append(tuple(decode_exact(entry) for entry in row))
    return tuple(rows)


def _nonzero_entries(matrix):
    return [(row, column, value) for row, values in enumerate(matrix)
            for column, value in enumerate(values) if value]


def _accumulate(row, column, value):
    value = row.get(column, 0) + value
    if value:
        row[column] = value
    else:
        row.pop(column, None)


def _strides(dimensions):
    return tuple(prod(dimensions[index+1:]) for index in range(len(dimensions)))


def _indices(flat_index, dimensions, strides):
    return tuple((flat_index // stride) % dimension
                 for dimension, stride in zip(dimensions, strides))


def _generator_rows(generator, dimensions, strides, max_entries):
    matrices = generator["matrices"]
    entries = [_nonzero_entries(matrix) for matrix in matrices]
    rows = {}
    if generator["kind"] == "finite":
        estimate = prod(len(item) for item in entries)
        if estimate > max_entries:
            raise TensorResourceLimit(
                f"Finite tensor action has {estimate} nonzero product terms; "
                f"increase max_entries above {max_entries} to construct it."
            )
        for combination in product(*entries):
            row = sum(entry[0]*stride for entry, stride in zip(combination, strides))
            column = sum(entry[1]*stride for entry, stride in zip(combination, strides))
            coefficient = prod(entry[2] for entry in combination)
            _accumulate(rows.setdefault(row, {}), column, coefficient)
        for index in range(prod(dimensions)):
            _accumulate(rows.setdefault(index, {}), index, Fraction(-1))
    else:
        estimate = sum(len(nonzero)*prod(dimensions[:slot]+dimensions[slot+1:])
                       for slot, nonzero in enumerate(entries))
        if estimate > max_entries:
            raise TensorResourceLimit(
                f"Lie tensor action has {estimate} nonzero summands; "
                f"increase max_entries above {max_entries} to construct it."
            )
        for slot, nonzero in enumerate(entries):
            other_slots = [index for index in range(len(dimensions)) if index != slot]
            for other_indices in product(*(range(dimensions[index]) for index in other_slots)):
                common = sum(index*strides[position]
                             for index, position in zip(other_indices, other_slots))
                for row_index, column_index, coefficient in nonzero:
                    row = common + row_index*strides[slot]
                    column = common + column_index*strides[slot]
                    _accumulate(rows.setdefault(row, {}), column, coefficient)
    return [row for _, row in sorted(rows.items()) if row]


def _exchange_rows(exchange, dimensions, strides):
    slots = exchange.get("slots")
    sign = exchange.get("sign", 1)
    if (not isinstance(slots, (list, tuple)) or len(slots) != 2
            or any(type(slot) is not int or not 0 <= slot < len(dimensions) for slot in slots)
            or slots[0] == slots[1]):
        raise ValueError("An exchange requires two distinct zero-based slot indices.")
    if type(sign) is not int or sign not in (-1, 1):
        raise ValueError("An exchange sign must be +1 or -1.")
    first, second = slots
    if dimensions[first] != dimensions[second]:
        raise ValueError("Exchanged tensor slots must have the same dimension.")
    rows = []
    for flat_index in range(prod(dimensions)):
        indices = list(_indices(flat_index, dimensions, strides))
        indices[first], indices[second] = indices[second], indices[first]
        swapped = sum(index*stride for index, stride in zip(indices, strides))
        row = {flat_index: Fraction(1)}
        _accumulate(row, swapped, Fraction(-sign))
        if row:
            rows.append(row)
    return rows


def _eliminate(row, pivot, factor):
    for index, coefficient in pivot.items():
        value = row.get(index, 0) - factor*coefficient
        if value:
            row[index] = value
        else:
            row.pop(index, None)


def _rref(rows, max_entries):
    pivots = {}
    stored_entries = 0
    for source in rows:
        row = dict(source)
        for column in sorted(row.keys() & pivots.keys()):
            if column in row:
                _eliminate(row, pivots[column], row[column])
        if not row:
            continue
        leading = min(row)
        factor = row[leading]
        row = {index: coefficient/factor for index, coefficient in row.items()}
        for old in pivots.values():
            if leading in old:
                stored_entries -= len(old)
                _eliminate(old, row, old[leading])
                stored_entries += len(old)
        pivots[leading] = row
        stored_entries += len(row)
        if stored_entries > max_entries:
            raise TensorResourceLimit(
                f"Exact elimination needs more than {max_entries} stored entries."
            )
    return pivots


def invariant_tensors(generators, dimensions, *, exchanges=(), max_components=4096,
                      max_entries=2_000_000):
    """Find fixed tensors under supplied matrices and full-slot exchanges.

    A finite generator acts by a tensor product. A Lie generator acts by the
    tensor sum of its supplied slot matrices. Indices and slot numbers are
    zero based. Matrices must act on the tensor spaces desired by the caller,
    including any dual representations used to describe contraction tensors.
    """
    if not isinstance(dimensions, (list, tuple)) or any(type(n) is not int or n < 1 for n in dimensions):
        raise ValueError("Tensor slot dimensions must be positive integers.")
    dimensions = tuple(dimensions)
    components = prod(dimensions)
    if type(max_components) is not int or max_components < 1:
        raise ValueError("max_components must be a positive integer.")
    if type(max_entries) is not int or max_entries < 1:
        raise ValueError("max_entries must be a positive integer.")
    if components > max_components:
        raise TensorResourceLimit(
            f"The tensor has {components} components, exceeding max_components={max_components}."
        )
    if not isinstance(generators, (list, tuple)):
        raise ValueError("Generators must be a list of finite or Lie action records.")
    strides = _strides(dimensions)
    constraints = []
    constraint_groups = []
    entry_count = 0
    for number, generator in enumerate(generators):
        if not isinstance(generator, Mapping) or generator.get("kind") not in {"finite", "lie"}:
            raise ValueError("Each generator needs kind finite or lie.")
        raw_matrices = generator.get("matrices")
        if not isinstance(raw_matrices, (list, tuple)) or len(raw_matrices) != len(dimensions):
            raise ValueError("A generator needs one action matrix for every tensor slot.")
        normalized = {
            "kind": generator["kind"],
            "matrices": [_matrix(matrix, size, max_entries) for matrix, size in zip(raw_matrices, dimensions)],
        }
        rows = _generator_rows(normalized, dimensions, strides, max_entries)
        constraints.extend(rows)
        constraint_groups.append({"type": "generator", "index": number, "rows": len(rows)})
        entry_count += sum(len(row) for row in rows)
        if entry_count > max_entries:
            raise TensorResourceLimit(f"Generator constraints exceed max_entries={max_entries}.")
    for number, exchange in enumerate(exchanges):
        if not isinstance(exchange, Mapping):
            raise ValueError("Exchange constraints must be objects.")
        rows = _exchange_rows(exchange, dimensions, strides)
        constraints.extend(rows)
        constraint_groups.append({"type": "exchange", "index": number, "rows": len(rows)})
        entry_count += sum(len(row) for row in rows)
        if entry_count > max_entries:
            raise TensorResourceLimit(f"Exchange constraints exceed max_entries={max_entries}.")
    pivots = _rref(constraints, max_entries)
    free_columns = [index for index in range(components) if index not in pivots]
    vectors = []
    for free in free_columns:
        vector = {free: Fraction(1)}
        for leading, row in pivots.items():
            coefficient = -row.get(free, Fraction(0))
            if coefficient:
                vector[leading] = coefficient
        vectors.append(vector)
    checked_residuals = 0
    for vector in vectors:
        for row in constraints:
            value = sum(coefficient*vector.get(index, 0) for index, coefficient in row.items())
            if value:
                raise ArithmeticError("Exact tensor reconstruction failed a constraint.")
            checked_residuals += 1
    basis = [
        {"id": number+1, "entries": [
            {"flat_index": index, "indices": list(_indices(index, dimensions, strides)),
             "coefficient": encode_exact(value)}
            for index, value in sorted(vector.items())
        ]}
        for number, vector in enumerate(vectors)
    ]
    return {
        "status": "complete",
        "dimensions": list(dimensions),
        "component_count": components,
        "index_origin": 0,
        "flattening": "row-major",
        "constraint_rank": len(pivots),
        "invariant_count": len(vectors),
        "basis": basis,
        "certificate": {
            "arithmetic": "exact rational and cyclotomic",
            "all_residuals_zero": True,
            "independent_free_coordinates": free_columns,
            "constraint_rows": len(constraints),
            "nonzero_constraint_entries": entry_count,
            "checked_residuals": checked_residuals,
            "constraint_groups": constraint_groups,
        },
    }
