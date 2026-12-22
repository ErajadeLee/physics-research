# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact flavour substitutions in the compiler's graded component basis."""

from itertools import product
from math import prod

import sympy as sp

from physics_core.lie import ResourceLimit
from .mass_common import exact, zero
from physics_core.operator_basis import OperatorBasis


def _clean(poly):
    """Expand once after terms have been collected, dropping exact zeros."""
    return {key: value for key, expr in poly.items() if (value := sp.expand(expr)) != 0}


def _add_scaled(result, terms, coefficient):
    for key, value in terms.items():
        result[key] = result.get(key, 0) + coefficient * value


class PolynomialSpace:
    """Real coefficient columns of a compiled Hermitian local action.

    Component tuples are exactly those of OperatorBasis. The caller supplies
    a compatible matrix in the stated order, with old fields = U new fields.
    The sparse work budget is cumulative over the lifetime of the instance.
    """

    def __init__(self, lagrangian, order, max_operations=2_000_000):
        if type(max_operations) is not int or max_operations < 1:
            raise ValueError("max_operations must be a positive integer.")
        if lagrangian.get("status") != "complete" or lagrangian.get("task") != "lagrangian":
            raise ValueError("Flavour substitutions require a complete classical Lagrangian.")
        model = lagrangian["structured_input"]
        self.order = tuple(map(tuple, order))
        total = sum(f["flavours"] for f in model["fields"])
        if len(self.order) != total or set(self.order) != {
                (f["id"], i) for f in model["fields"] for i in range(f["flavours"])}:
            raise ValueError("Flavour order must contain each field copy exactly once.")
        self._canonical = OperatorBasis(model)._canonical
        self.max_operations = max_operations
        self.operations = 0
        self.basis = {}
        self._pivots = None
        for term in lagrangian["local_terms"]:
            name = term["coefficient"]
            sign = term["lagrangian_sign"]
            direct = self._read(term["polynomial"], sign)
            if term["add_hermitian_conjugate"]:
                opposite = self._read(term["conjugate_polynomial"], sign)
                for suffix, factor in ((".re", sp.S.One), (".im", sp.I)):
                    poly = {}
                    _add_scaled(poly, direct, factor)
                    _add_scaled(poly, opposite, factor.conjugate())
                    self.basis[name + suffix] = _clean(poly)
            else:
                self.basis[name] = direct

    def _charge(self, count):
        self.operations += count
        if self.operations > self.max_operations:
            raise ResourceLimit(f"Flavour polynomial work exceeded {self.max_operations} operations.")

    def _read(self, entries, sign):
        self._charge(len(entries))
        return {tuple(map(tuple, row["components"])): sign * exact(row["coefficient"])
                for row in entries}

    def combine(self, values):
        """Expand real column coordinates, with absent coordinates set to zero."""
        result = {}
        for name, value in values.items():
            if name not in self.basis:
                raise ValueError(f"Unknown real coefficient column {name!r}.")
            if value != 0:
                self._charge(len(self.basis[name]))
                _add_scaled(result, self.basis[name], value)
        return _clean(result)

    def _substitute(self, poly, matrix, *, infinitesimal):
        n = len(self.order)
        if matrix.shape != (n, n):
            raise ValueError("Flavour matrix dimensions do not match the field order.")
        rows = {slot: [] for slot in self.order}
        for (i, j), value in matrix.todok().items():
            rows[self.order[i]].append((self.order[j], value))
        cache = {}

        def choices(component):
            if component not in cache:
                name, index, *rest = component
                conjugate = name.startswith("~")
                cache[component] = tuple(
                    ((("~" if conjugate else "") + dest, j, *rest),
                     value.conjugate() if conjugate else value)
                    for (dest, j), value in rows[(name.removeprefix("~"), index)])
            return cache[component]

        result = {}

        def emit(components, value):
            # The same canonicalization as the compiler accounts for all
            # fermionic signs, including a vanishing repeated component.
            key, sign = self._canonical(components)
            if sign:
                result[key] = result.get(key, 0) + sign * value

        for term, coefficient in poly.items():
            options = tuple(map(choices, term))
            if infinitesimal:
                self._charge(sum(map(len, options)))
                for slot, alternatives in enumerate(options):
                    for target, value in alternatives:
                        emit(term[:slot] + (target,) + term[slot+1:], coefficient * value)
            else:
                self._charge(prod(map(len, options)))
                for selected in product(*options):
                    emit(tuple(item[0] for item in selected),
                         coefficient * prod(item[1] for item in selected))
        return _clean(result)

    def variation(self, poly, X):
        """Coefficient of t in old = (1 + t X) new for real t."""
        return self._substitute(poly, X, infinitesimal=True)

    def rotate(self, poly, U):
        """Apply a finite change of basis, conjugating U on conjugated slots."""
        return self._substitute(poly, U, infinitesimal=False)

    def _factor(self):
        # Hermitian columns independent over R are also independent over C:
        # take the adjoint of any putative complex relation to split it.
        # A pivot stores the normalized polynomial tail and its full column
        # coordinates. Most independent contractions have disjoint supports.
        pivots = {}
        for label, column in self.basis.items():
            remainder, coordinates = column.copy(), {label: sp.S.One}
            while remainder:
                key = min(remainder)
                scale = sp.expand(remainder.pop(key))
                if zero(scale):
                    continue
                if key not in pivots:
                    self._charge(len(remainder) + len(coordinates))
                    pivots[key] = (_clean({k: v / scale for k, v in remainder.items()}),
                                   _clean({k: v / scale for k, v in coordinates.items()}))
                    break
                tail, weights = pivots[key]
                self._charge(len(tail) + len(weights))
                _add_scaled(remainder, tail, -scale)
                _add_scaled(coordinates, weights, -scale)
            else:
                raise ArithmeticError(f"Dependent flavour coefficient column {label}.")
        self._pivots = sorted(pivots.items())

    def project(self, poly):
        """Recover real coefficients and verify equality on all components."""
        if self._pivots is None:
            self._factor()
        coordinates = dict.fromkeys(self.basis, sp.S.Zero)
        remainder = poly.copy()
        self._charge(len(poly) + len(self._pivots))
        for key, (tail, weights) in self._pivots:
            scale = remainder.pop(key, 0)
            if scale != 0:
                self._charge(len(tail) + len(weights))
                _add_scaled(remainder, tail, -scale)
                _add_scaled(coordinates, weights, scale)
        if any(not zero(value) for value in remainder.values()):
            raise ValueError("Polynomial lies outside the compiled local operator span.")
        for label, value in coordinates.items():
            real, imaginary = sp.expand(value).as_real_imag()
            if not zero(imaginary):
                raise ValueError("Non-Hermitian polynomial has no real coefficient coordinates.")
            coordinates[label] = sp.expand(real)
        check = self.combine(coordinates)
        self._charge(len(poly) + len(check))
        _add_scaled(check, poly, -1)
        if any(not zero(value) for value in check.values()):
            raise ArithmeticError("Reconstructed flavour polynomial has a nonzero residual.")
        return coordinates
