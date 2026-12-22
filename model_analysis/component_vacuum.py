# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Classical local candidates in a canonical real scalar basis."""
from copy import deepcopy
import math

import numpy as np

from physics_core import source_digest
from physics_core.background import BackgroundAction
from physics_core.minimize import minimize_box
from physics_core.schema import check_keys
from . import __version__


def _odd_invariants(generators, odd, even):
    """Solve T_odd W = W (T_even + trivial) for linear/bilinear invariants."""
    m, n = len(odd), len(even) + 1
    equations = []
    for generator in generators:
        a = generator[np.ix_(odd, odd)]
        b = np.zeros((n, n))
        b[:-1, :-1] = generator[np.ix_(even, even)]
        block = np.kron(a, np.eye(n)) - np.kron(np.eye(m), b.T)
        norm = np.max(np.abs(block))
        if norm:
            equations.append(block / norm)
    if not equations:
        return np.eye(m*n).reshape(-1, m, n)
    matrix = np.vstack(equations)
    _, singular, vh = np.linalg.svd(matrix, full_matrices=False)
    return vh[singular < 1e-12].reshape(-1, m, n)


def _parity_test(bg, signs, groups, tol):
    if signs is None:
        return lambda x: ("not_requested", None)
    if (not isinstance(signs, list) or len(signs) != len(bg.fields)
            or any(type(p) not in (int, float) or p not in (-1, 1) for p in signs)):
        raise ValueError("parity requires one sign (+1 or -1) per canonical real scalar.")
    signs = np.asarray(signs)
    odd = np.flatnonzero(signs == -1)
    even = np.flatnonzero(signs == 1)
    for powers, coefficient in bg.scalar_terms:
        if coefficient and sum(powers[i] for i in odd) % 2:
            raise ValueError("The requested parity is explicitly violated by the scalar potential.")
    if np.any(bg.generators * (signs[:, None] - signs[None, :])):
        raise ValueError("The requested parity must commute with the scalar gauge generators.")
    if not len(odd):
        return lambda x: ("preserved", {"kind": "identity", "residual": 0.0})

    # Test explicit group elements exp(angle T), including SU(2)'s center
    # in the standard normalization. Products also cover some charged orbits.
    elements = []
    for i, generator in enumerate(bg.generators):
        if np.any(generator):
            w, u = np.linalg.eigh(1j*generator)
            for k in (2, 1, -1):
                g = ((u * np.exp(-1j*k*np.pi*w)) @ u.conj().T).real
                elements.append((dict(generator=i, angle_over_pi=k), g))
    connected = all(f["kind"] in ("lie", "u1") for f in groups if f["role"] == "gauge")
    invariants = _odd_invariants(bg.generators, odd, even) if connected else []

    def test(x):
        target = x*signs
        threshold = tol * max(1., float(np.linalg.norm(x)))
        residual = float(np.linalg.norm(x-target))
        if residual <= threshold:
            return "preserved", dict(kind="identity", residual=residual)
        for step, g in elements:
            residual = float(np.linalg.norm(g@x-target))
            if residual <= threshold:
                return "preserved", dict(kind="gauge_compensation", steps=[step], residual=residual)
        if len(invariants):
            even_scale = max(1., float(np.linalg.norm(x[even])))
            pair = np.outer(x[odd], np.r_[x[even]/even_scale, 1.])
            values = np.einsum("ijk,jk->i", invariants, pair)
            index = np.argmax(abs(values))
            if abs(values[index]) > threshold:
                matrix = invariants[index].copy()
                matrix[:, :-1] /= even_scale
                return "broken", dict(kind="odd_gauge_invariant", value=float(values[index]),
                                      odd=odd.tolist(), even=even.tolist(),
                                      matrix=matrix.tolist())
        if len(elements) <= 60:
            for first, g in elements:
                gx = g@x
                for second, h in elements:
                    residual = float(np.linalg.norm(h@gx-target))
                    if residual <= threshold:
                        return "preserved", dict(kind="gauge_compensation",
                                                 steps=[first, second], residual=residual)
        return "undetermined", None
    return test


def _inspect(bg, row, scale, tol, parity_test):
    x = np.asarray(row["x"])*scale
    gradient = bg.gradient(x)
    hessian = bg.hessian(x)
    masses, modes = np.linalg.eigh(hessian)
    # Use each mode's own curvature scale. An unrelated heavy spectator
    # cannot erase a light tachyon. Separate the degree 0, 1, 2 Hessians
    # to retain a meaningful scale for Goldstone cancellations.
    constant = bg.hessian(np.zeros_like(x))
    linear = (hessian - bg.hessian(-x)) / 2.
    envelope = abs(constant) + abs(linear) + abs(hessian-constant-linear)
    mass_tol = tol * np.maximum(1., (abs(modes) * (envelope @ abs(modes))).sum(axis=0))
    zero = int(np.count_nonzero(abs(masses) <= mass_tol))
    # Test all equations, including those frozen by coinciding bounds.
    grad_scale = np.maximum(1., abs(hessian) @ np.maximum(1., abs(x)))
    relative = float(np.max(abs(gradient) / grad_scale))
    stationary = relative <= tol
    tangents = bg.tangents(x)
    singular = np.linalg.svd(tangents, compute_uv=False)
    gauge_tol = tol * max(1., float(singular.max(initial=0.)))
    rank = int(np.count_nonzero(singular > gauge_tol))
    parity, witness = parity_test(x)
    return dict(background=x.tolist(), potential=bg.potential(x),
                gradient=gradient.tolist(), relative_gradient=relative,
                stationary=stationary, stable=stationary and bool(np.all(masses >= -mass_tol)),
                scalar_m2=masses.tolist(), mass_squared_tolerances=mass_tol.tolist(), zero_modes=zero,
                gauge_orbit_dimension=rank, unbroken_gauge_dimension=tangents.shape[1]-rank,
                non_gauge_zero_modes=zero-rank if stationary and zero >= rank else None,
                parity=parity, parity_witness=witness,
                start_index=row["start_index"], converged=row["converged"],
                iterations=row["iterations"])


def _numbers(rows, width, label):
    if (not isinstance(rows, list) or not rows or
            any(not isinstance(row, list) or len(row) != width
                or any(type(v) not in (int, float) or (type(v) is int and v.bit_length() > 1023)
                       or not math.isfinite(v) for v in row)
                for row in rows)):
        raise ValueError(f"{label} must have rows of {width} finite numbers.")
    return np.asarray(rows, dtype=float)


def component_vacuum(action, config):
    """Minimize on the requested box and diagnose every endpoint in the full space."""
    required = {"parameters", "gauge", "starts", "bounds"}
    check_keys(config, required | {"tol", "max_iter", "parity"}, "Component vacuum")
    if required - config.keys():
        raise ValueError("Missing inputs: " + ", ".join(sorted(required - config.keys())))
    tol = config.get("tol", 1e-7)
    if type(tol) not in (float, int) or not 0 < tol < 1e-2:
        raise ValueError("tol must be a positive number below 0.01.")
    bg = BackgroundAction(action, config["parameters"], config["gauge"])
    if not len(bg.fields):
        raise ValueError("A classical scalar vacuum needs at least one scalar.")
    starts = _numbers(config["starts"], len(bg.fields), "starts")
    bounds = _numbers(config["bounds"], 2, "bounds")
    if len(bounds) != len(bg.fields):
        raise ValueError("bounds must cover every canonical real scalar.")
    test = _parity_test(bg, config.get("parity"), action["structured_input"]["groups"], tol)
    scale = max(1., float(np.max(abs(starts))))
    if scale > 1e77:
        raise ValueError("Field scale too large for a quartic potential. Rescale the inputs.")
    result = minimize_box(lambda x: bg.potential(x*scale)/scale**4,
                          (starts/scale).tolist(), (bounds/scale).tolist(),
                          gradient=lambda x: bg.gradient(x*scale)/scale**3,
                          max_iter=config.get("max_iter", 400), tol=max(1e-14, tol*0.001))
    rows = [_inspect(bg, row, scale, tol, test) for row in result["solutions"]]
    best = min((r for r in rows if r["stable"]), key=lambda r: r["potential"], default=None)
    notes = list(result["diagnostics"])
    if best is None:
        notes.append("No endpoint passed the full gradient and Hessian tests.")
    if any(r["parity"] == "undetermined" for r in rows if r["stable"]):
        notes.append("No gauge compensation or separating parity-odd invariant was found for some candidates.")
    return dict(task="component-vacuum", version=__version__, model_id=action["model_id"],
                action_id=action["action_id"], status="partial" if notes else "complete",
                configuration=deepcopy(config), configuration_sha256=source_digest(config),
                fields=list(bg.fields), diagnostics=notes, candidates=rows, best=best,
                global_certified=False, tolerance=tol, field_scale=scale,
                scope="Multistart tree-level candidates. Stable means stationary with numerically "
                      "positive semidefinite Hessian. Zero modes require higher-order checks. "
                      "Parity refers only to the scalar sector modulo continuous gauge transformations.")
