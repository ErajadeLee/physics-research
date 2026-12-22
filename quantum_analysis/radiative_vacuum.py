# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Numerical local searches for V_tree + Re V_CW on canonical backgrounds."""
from __future__ import annotations

from copy import deepcopy
from functools import lru_cache
import math

from physics_core import source_digest
from physics_core.schema import check_keys
from . import __version__
from .effective_potential import _evaluate, _number


def _modes(spectrum):
    for key, kind, count in (("scalar_m2", "scalar", 1),
                             ("weyl_m2", "fermion", 2),
                             ("vector_m2", "vector", 3)):
        for i, value in enumerate(spectrum[key]):
            yield dict(name=f"{kind}_{i}", kind=kind, m2=float(value), multiplicity=count)


def _difference(a, b):
    # Cancel common large contributions before they contaminate small shifts.
    return math.fsum([a["tree"], -b["tree"]] +
                     [x["loop_real"]-y["loop_real"]
                      for x, y in zip(a["spectrum"], b["spectrum"], strict=True)])


def _coordinates(config, n):
    def vector(raw, length):
        if not isinstance(raw, list) or len(raw) != length:
            raise ValueError(f"Expected a JSON array of length {length}.")
        return [_number(x, "coordinate") for x in raw]

    starts, bounds = config["starts"], config["bounds"]
    if not isinstance(starts, list) or not 1 <= len(starts) <= 128:
        raise ValueError("Supply one to 128 starting backgrounds.")
    if not isinstance(bounds, list) or len(bounds) != n:
        raise ValueError("Supply one [lower, upper] pair per real field.")
    starts = [vector(row, n) for row in starts]
    bounds = [vector(row, 2) for row in bounds]
    if any(not lo <= x <= hi for row in starts for x, (lo, hi) in zip(row, bounds)):
        raise ValueError("All starts must lie inside the search box.")
    free = [i for i, (lo, hi) in enumerate(bounds) if lo < hi]
    if not free:
        raise ValueError("Vary at least one real coordinate in the radiative search.")
    natural = max([abs(row[i]) for row in starts for i in free] +
                  [(bounds[i][1]-bounds[i][0])/10 for i in free])
    s = _number(config.get("field_scale", natural), "field_scale")
    if not 1e-70 < s < 1e70:
        raise ValueError("Use units with 1e-70 < field_scale < 1e70.")
    return starts, bounds, free, s


def _curvatures(fun, q, free, factor):
    """Central differences in varied dimensionless coordinates at an interior point."""
    import numpy as np
    n = len(free)
    H = np.empty((n, n))
    steps = factor*np.maximum(1., np.abs(q[free]))
    vectors = np.eye(len(q))[free] * steps[:, None]
    for i, u in enumerate(vectors):
        # fun is already centered at q.
        H[i, i] = (fun(q+u) + fun(q-u))/steps[i]**2
        for j in range(i):
            v = vectors[j]
            H[i, j] = H[j, i] = math.fsum(
                (fun(q+u+v), fun(q-u-v), -fun(q+u-v), -fun(q-u+v))
            )/(4*steps[i]*steps[j])
    return H


def radiative_vacuum(action, config):
    """Find trial extrema at fixed mu, distinguishing restricted and full searches.

    Each starting background and each pair of bounds follows components.fields.
    Coincident limits freeze a field while retaining all fluctuation modes.
    """
    import numpy as np
    from physics_core.background import BackgroundAction
    from physics_core.minimize import minimize_box

    required = {"parameters", "gauge", "starts", "bounds", "scale"}
    check_keys(config, required | {"tol", "max_iter", "field_scale"}, "Radiative vacuum")
    missing = sorted(required - config.keys())
    if missing:
        raise ValueError("Missing radiative vacuum input fields: " + ", ".join(missing))
    scale = _number(config["scale"], "scale")
    tol = _number(config.get("tol", 1e-7), "tol")
    if scale <= 0 or tol <= 0:
        raise ValueError("scale and tol must be positive.")
    model = BackgroundAction(action, config["parameters"], config["gauge"])
    starts, bounds, free, s = _coordinates(config, len(model.fields))
    s4 = s**4
    box = [[lo/s, hi/s] for lo, hi in bounds]
    seeds = [[x/s for x in row] for row in starts]
    probes = {"evaluations": 0, "tachyonic_evaluations": 0}

    @lru_cache(maxsize=128)
    def point(key):
        bg = list(key)
        row = _evaluate(scale, bg, float(model.potential(bg)), _modes(model.spectrum(bg)))
        row["potential"] = row["total_real"]
        probes["evaluations"] += 1
        probes["tachyonic_evaluations"] += int(bool(row["tachyonic"]))
        return row

    def evaluate(q):
        # Keep frozen coordinates bitwise identical to the input.
        return point(tuple(lo if lo == hi else float(x*s) for x, (lo, hi) in zip(q, bounds)))

    initial = [point(tuple(v)) for v in starts]

    def objective(q):
        return _difference(evaluate(q), initial[0])/s4

    result = minimize_box(objective, seeds, box, max_iter=config.get("max_iter", 400), tol=tol)
    candidates = []
    for opt in result["solutions"]:
        q = np.array(opt["x"])
        p = evaluate(q)
        edge = [i for i in free if min(q[i]-box[i][0], box[i][1]-q[i])
                <= 1e-10*max(1., abs(q[i]))]
        stationary = bool(opt["converged"] and opt["projected_gradient"] <= tol and not edge)
        curvatures, error = None, None
        real_minimum = False
        if stationary:
            # Two meshes expose infrared-sensitive curvatures and loss of precision.
            def relative(y):
                return _difference(evaluate(y), p)/s4
            h1 = _curvatures(relative, q, free, 4e-4)
            h2 = _curvatures(relative, q, free, 2e-4)
            eig = np.linalg.eigvalsh(h2)
            err = float(np.linalg.norm(h1-h2, ord=2))
            error = err*s*s
            curvatures = (eig*s*s).tolist()
            # Strict positive curvature on this slice only. Withhold ambiguous
            # cases, including unquotiented gauge flat directions.
            real_minimum = bool(eig[0] > max(err, 1e-8))
        origin = initial[opt["start_index"]]
        shift = [x-y for x, y in zip(p["background"], origin["background"])]
        row = dict(p, converged=opt["converged"], iterations=opt["iterations"],
                   start_index=opt["start_index"], reason=opt["reason"],
                   shift_from_start=shift, delta_real_from_start=_difference(p, origin),
                   projected_gradient=opt["projected_gradient"], boundary=edge,
                   stationary=stationary, real_part_minimum=real_minimum,
                   stable=real_minimum and not p["tachyonic"], curvature_eigenvalues=curvatures,
                   curvature_mesh_difference=error, delta_real_from_first=_difference(p, initial[0]))
        candidates.append(row)

    eligible = [p for p in candidates if p["stable"]]
    best = min(eligible, key=lambda p: p["delta_real_from_first"], default=None)
    best_real = min((p for p in candidates if p["real_part_minimum"]),
                    key=lambda p: p["delta_real_from_first"], default=None)
    diagnostics = list(result["diagnostics"])
    if any(p["tachyonic"] for p in initial+candidates):
        diagnostics.append("Negative tree scalar curvature at a start or endpoint. "
                           "The real-part search is diagnostic. Such endpoints are excluded.")
    if any(p["boundary"] for p in candidates):
        diagnostics.append("A varied coordinate reached a bound. Widen the box and repeat.")
    if any(p["stationary"] and not p["stable"] and not p["tachyonic"] for p in candidates):
        diagnostics.append("A varied Hessian was indefinite, flat or unresolved on two meshes.")
    if best is None:
        diagnostics.append("No eligible local candidate in the varied coordinates.")
    complete = not diagnostics
    if probes["tachyonic_evaluations"]:
        diagnostics.append("Negative scalar modes were encountered. The search uses "
                           "Re V only. See loop_imag and the signed mass spectrum at each report point.")
    if len(free) != len(model.fields):
        diagnostics.append("Stationarity and curvature were tested only in the varied subspace.")
    return dict(task="radiative-vacuum", version=__version__, model_id=action["model_id"],
                action_id=action["action_id"], family_id=action["family_id"],
                configuration=deepcopy(config), configuration_sha256=source_digest(config),
                fields=list(model.fields), varied_indices=free, field_scale=s, scale=scale,
                tol=tol, scheme="MS-bar", gauge="Landau", temperature=0, loop_order=1,
                status="complete" if complete else "partial", complete=complete,
                starts=initial, candidates=candidates, best=best, best_real=best_real, probes=probes,
                diagnostics=diagnostics,
                scope=dict(objective="tree_plus_real_CW", fixed_scale=True, local_search=True,
                           restricted=len(free) != len(model.fields), global_minimum="not_established",
                           parity="not_established", threshold_matching=False,
                           rg_improvement=False, thermal_history="not_evaluated",
                           goldstone_resummation=False))
