# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact symbolic interchange for the optional tree-level spectrum workflow."""

from __future__ import annotations

from math import prod

try:
    import sympy as sp
except ImportError as error:
    raise ImportError('The spectrum command needs SymPy and NumPy; install model_analysis/requirements-spectrum.txt.') from error

from physics_core.symbolic import exact, parse_expression, zero


def parameter_symbols(report):
    return {row['id']: sp.Symbol(row['id'], real=True) if row.get('type') == 'real'
            else sp.Symbol(row['id'])
            for row in report.get('parameters', []) + report.get('vev_parameters', [])}


def matrix_strings(matrix):
    return [[str(value) for value in row] for row in matrix.tolist()]


def vev_factor(row, symbols):
    return prod(symbols[name] ** power for name, power in row.get('vev_powers', {}).items())


def tensor_matrix(factors, key='metric'):
    matrix = sp.ones(1, 1)
    for factor in factors:
        entries = factor[key] if isinstance(factor, dict) else factor
        matrix = sp.kronecker_product(matrix, sp.Matrix([[exact(x) for x in row] for row in entries]))
    return sp.Matrix(matrix)
