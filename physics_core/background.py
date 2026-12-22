# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Evaluate exported canonical component tensors at real scalar backgrounds."""
from functools import lru_cache
from math import isfinite
import re

import numpy as np
import sympy as sp

from . import __version__
from .algebra import polynomial_expression
from .component_action import read_component_action
from .lie import LieGroup
from .model import source_digest
from .schema import check_keys
from .symbolic import flavour_symbols


def _keys(values, names, label):
    check_keys(values, set(names), label)
    missing = set(names) - values.keys()
    if missing:
        raise ValueError(f"{label} is missing values for {sorted(missing)}.")


def _number(x):
    if type(x) not in (float, int) or (type(x) is int and x.bit_length() > 1023) or not isfinite(x):
        raise ValueError("Supply finite real numerical inputs.")
    return float(x)


def _rows(raw, width, limit):
    if not isinstance(raw, list) or len(raw) > limit or any(
            not isinstance(row, list) or len(row) != width for row in raw):
        raise ValueError(f"Expected at most {limit} component rows of width {width}.")
    return raw


def _compiled_parser(q, p, values):
    """Keep only variables present in each short polynomial during exact parsing."""
    symbols = {**q, **p}
    params = {p[k]: sp.Rational(str(_number(x))) for k, x in values.items()}
    dummy = sp.Symbol("placeholder", real=True)

    @lru_cache(maxsize=4096, typed=True)
    def parse(raw, sector):
        if type(raw) not in (int, str) or (isinstance(raw, str) and len(raw) > 4096):
            raise ValueError("Expected a short, exact polynomial coefficient.")
        names = set(re.findall(r"[A-Za-z][A-Za-z0-9_]*", str(raw)))
        variables = [s for k, s in symbols.items() if k in names]
        expr = polynomial_expression(raw, variables or [dummy], max_degree=6)
        allowed = {"generator": set(), "potential": set(p.values()), "weyl": set(symbols.values())}
        if expr.free_symbols - allowed[sector]:
            raise ValueError(f"Unexpected variables in the {sector} sector.")
        if sector == "weyl":
            # Test the degree before point substitution, even for vanishing Yukawas.
            poly = sp.Poly(expr, *q.values(), domain="EX")
            if poly.total_degree() > 1:
                raise ValueError("Weyl matrix entries must be affine in the scalar coordinates.")
            result = np.zeros(len(q)+1)
            for powers, coeff in poly.terms():
                result[1+powers.index(1) if any(powers) else 0] = _number(float(coeff.xreplace(params)))
            return result
        return _number(float(expr.xreplace(params)))

    def checked(raw, sector):
        if type(raw) not in (int, str):
            raise ValueError("Use exact polynomial coefficients.")
        return parse(raw, sector)
    return checked


def _tensor_terms(terms, n):
    # Append a 1 to the background. Short monomials can then share a uniform
    # gather and product, including derivatives evaluated at zero coordinates.
    rows = []
    for powers, coefficient in terms:
        slots = [i for i, k in enumerate(powers) for _ in range(k)]
        rows.append((slots, 0, coefficient))
    tensors = []
    for order in range(3):
        gather = np.array([indices + [n]*(4-order-len(indices)) for indices, _, _ in rows],
                          dtype=np.intp).reshape(-1, 4-order)
        targets = np.array([out for _, out, _ in rows], dtype=np.intp)
        weights = np.array([v for _, _, v in rows], dtype=float)
        tensors.append((gather, targets, weights))
        if order < 2:
            rows = [(s[:j]+s[j+1:], n*out+i, v)
                    for s, out, v in rows for j, i in enumerate(s)]
    return tensors


def _finite(x):
    if not np.isfinite(x).all():
        raise ValueError("Nonfinite result in the background calculation. Rescale the inputs.")
    return x


def _squared_singular_values(matrix, count):
    if not matrix.size:
        return [0.0]*count
    s = np.linalg.svd(_finite(matrix), compute_uv=False)
    return [0.0]*(count-len(s)) + _finite(s[::-1]**2).tolist()


class BackgroundAction:
    """Numerical component action at one fixed point in parameter space."""

    def __init__(self, action, parameters, gauge):
        model, c = read_component_action(action)
        _keys(c, {"fields", "real_symbols", "scalar_terms", "weyl_fields", "weyl_entries",
                  "scalar_generators"}, "Component action")
        q = flavour_symbols(c["fields"])
        p = flavour_symbols(c["real_symbols"])
        n = len(q)
        if not 1 <= n <= 24 or len(p) > 256 or q.keys() & p.keys():
            raise ValueError("Use 1–24 real scalar coordinates and up to 256 distinct parameters.")
        self.fields = list(q)
        self.model_id, self.action_id = model.model_id, action["action_id"]
        _keys(parameters, p, "Parameters")
        parse = _compiled_parser(q, p, parameters)
        self.scalar_terms = []
        seen = set()
        for powers, value in _rows(c["scalar_terms"], 2, 20474):
            if (not isinstance(powers, list) or len(powers) != n
                    or any(type(k) is not int or k < 0 for k in powers)
                    or not 1 <= sum(powers) <= 4 or tuple(powers) in seen):
                raise ValueError("Expected unique monomials of field degree 1 to 4.")
            seen.add(tuple(powers))
            coefficient = parse(value, "potential")
            if coefficient:
                self.scalar_terms.append((tuple(powers), coefficient))
        self._tensors = _tensor_terms(self.scalar_terms, n)

        names = c["weyl_fields"]
        if not isinstance(names, list) or len(names) > 128 or any(
                not isinstance(name, str) or not name for name in names):
            raise ValueError("Use at most 128 named left Weyl components.")
        self.weyl_count = len(names)
        entries, active = {}, set()
        for i, j, real, imag in _rows(c["weyl_entries"], 4, len(names)*(len(names)+1)//2):
            if (type(i) is not int or type(j) is not int or not 0 <= i <= j < len(names)
                    or (i, j) in entries):
                raise ValueError("Invalid or repeated upper triangular Weyl matrix index.")
            row = parse(real, "weyl") + 1j*parse(imag, "weyl")
            entries[i, j] = row
            if row.any():
                active.update((i, j))
        position = {a: b for b, a in enumerate(sorted(active))}
        self._mass = np.zeros((n+1, len(active), len(active)), dtype=complex)
        for (i, j), row in entries.items():
            if row.any():
                a, b = position[i], position[j]
                self._mass[:, a, b] = self._mass[:, b, a] = row

        dimensions = {}
        for group in model.to_document()["groups"]:
            if group["role"] == "gauge" and group["kind"] in {"u1", "lie"}:
                d = 1
                if group["kind"] == "lie":
                    algebra = LieGroup(group["family"], group["rank"])
                    d = algebra.rank + 2*algebra.positive_root_count
                dimensions[group["id"]] = d
        raw = c["scalar_generators"]
        _keys(raw, dimensions, "Generator factors")
        _keys(gauge, dimensions, "Gauge couplings")
        if sum(dimensions.values()) > 256:
            raise ValueError("Use at most 256 continuous gauge generators.")
        matrices, couplings = [], []
        for factor, d in dimensions.items():
            if not isinstance(raw[factor], list) or len(raw[factor]) != d:
                raise ValueError(f"Expected {d} generators for {factor}.")
            for sparse in raw[factor]:
                matrix = np.zeros((n, n))
                seen = set()
                for i, j, element in _rows(sparse, 3, n*n):
                    if (type(i) is not int or type(j) is not int or not 0 <= i < n
                            or not 0 <= j < n or (i, j) in seen):
                        raise ValueError("Invalid or repeated generator matrix index.")
                    seen.add((i, j))
                    matrix[i, j] = parse(element, "generator")
                if not np.allclose(matrix, -matrix.T, rtol=1e-13, atol=0):
                    raise ValueError("Real scalar generators must be antisymmetric.")
                matrices.append(matrix)
                couplings.append(_number(gauge[factor]))
        self.generators = np.array(matrices, dtype=float).reshape(-1, n, n)
        self._couplings = np.array(couplings)

    def _vector(self, x):
        if isinstance(x, (list, tuple)) and any(isinstance(v, bool) for v in x):
            raise ValueError("Use real background values.")
        x = np.asarray(x)
        if x.shape != (len(self.fields),) or x.dtype.kind not in "iuf":
            raise ValueError("Supply one real background value per scalar coordinate.")
        return _finite(x.astype(float, copy=False))

    def _derivative(self, x, order):
        x = self._vector(x)
        gather, targets, weights = self._tensors[order]
        values = np.append(x, 1.)[gather].prod(axis=1) * weights
        out = np.bincount(targets, weights=values, minlength=x.size**order).astype(float, copy=False)
        return _finite(out).reshape((x.size,)*order)

    def potential(self, x):
        return float(self._derivative(x, 0))

    def gradient(self, x):
        return self._derivative(x, 1)

    def hessian(self, x):
        return self._derivative(x, 2)

    def tangents(self, x):
        """Columns are T_a x, independent of the gauge coupling values."""
        return _finite((self.generators @ self._vector(x)).T)

    def spectrum(self, x):
        x = self._vector(x)
        z = self.tangents(x) * self._couplings
        mass = np.einsum("k,kij->ij", np.insert(x, 0, 1.), self._mass)
        return {"scalar_m2": _finite(np.linalg.eigvalsh(self.hessian(x))).tolist(),
                "weyl_m2": _squared_singular_values(mass, self.weyl_count),
                "vector_m2": _squared_singular_values(z, self.generators.shape[0])}


def background_spectrum(action, config):
    """Return a serializable fixed-background report including tree derivatives."""
    _keys(config, {"parameters", "gauge", "background"}, "Background configuration")
    evaluator = BackgroundAction(action, config["parameters"], config["gauge"])
    x = evaluator._vector(config["background"])
    point = dict(parameters=dict(config["parameters"]), gauge=dict(config["gauge"]),
                 background=list(config["background"]) if type(config["background"]) is list else x.tolist())
    return dict(task="background-spectrum", version=__version__, status="complete", diagnostics=[],
                model_id=evaluator.model_id, action_id=evaluator.action_id, family_id=action["family_id"],
                configuration=point, configuration_sha256=source_digest(point),
                fields=evaluator.fields, background=x.tolist(), potential=evaluator.potential(x),
                gradient=evaluator.gradient(x).tolist(), hessian=evaluator.hessian(x).tolist(),
                **evaluator.spectrum(x))
