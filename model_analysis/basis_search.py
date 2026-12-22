# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Shared witness search for continuous flavour equivalence and generalized CP.

Model Analysis constructs covariants and checks the entire action. Exact
matrix intertwiners and inhomogeneous torus equations belong to Physics Core.
"""
from collections import Counter, defaultdict
from copy import deepcopy
from fractions import Fraction
from functools import lru_cache
from math import factorial, prod

try:
    import sympy as sp
except ImportError as exc:
    raise ImportError("Basis search needs SymPy. Install model-analysis[flavour].") from exc

from physics_core import Basis, ParameterPoint, ResourceLimit, source_digest
from physics_core.algebra import unitary_intertwiner
from physics_core.phase_equations import solve_phase_equations
from physics_core.schema import check_keys
from physics_core.symbolic import exact_scalar, zero
from . import __version__
from .equivalence import (_Budget, _permutation_product, _relabel, _structural_maps,
                          compare_models)
from .flavour_input import real_coordinates
from .flavour_polynomial import PolynomialSpace
from .flavour_vacuum import _read_background
from .generalized_cp import _CP, analyze_cp
from .mass_common import matrix_strings
from .session import AnalysisSession, _COMPILE_LIMITS, _limits


_DEFAULTS = dict(_COMPILE_LIMITS, max_operations=2_000_000, max_flavour_generators=64)


def _session(model):
    return model if isinstance(model, AnalysisSession) else AnalysisSession(model)


def _config(model, config):
    if isinstance(config, ParameterPoint):
        if model.model_id != config.model_id:
            raise ValueError("The parameter point belongs to a different model.")
        return config.to_document()
    return deepcopy(config)


def _prepare(session, config, limits):
    basis = Basis(session.model, max_generators=limits["max_flavour_generators"])
    lag = session.lagrangian(**{k: limits[k] for k in _COMPILE_LIMITS})
    if lag["status"] != "complete":
        raise ResourceLimit("A complete compiled action is needed for basis search.")
    values, _ = real_coordinates(lag, config, limits["max_entries"])
    space = PolynomialSpace(lag, basis.order, max_operations=limits["max_operations"])
    return basis, lag, space, space.combine(values)


def _pieces(value):
    """Separate independent real symbols rather than sampling couplings."""
    if value.free_symbols:
        value = sp.expand(value)
        for symbol in sorted(value.free_symbols, key=str):
            part = value.coeff(symbol)
            if part != 0:
                yield str(symbol), part
                value -= part*symbol
    if value != 0:
        yield "", value


def _positions(basis):
    return {slot: i for i, slot in enumerate(basis.order)}


def _slot(component):
    return component[0].removeprefix("~"), component[1]


def _covariants(poly, basis, budget):
    """Hermitian matrices in each kinetic flavour block.

    The first family contracts the internal axes of conjugate bilinears.
    For every degree a second family takes the Gram matrix of derivatives
    w.r.t. unbarred components in the graded symmetric/exterior norm.
    """
    blocks = basis.blocks
    pos = {tuple(slot): (b["id"], i) for b in blocks for i, slot in enumerate(b["members"])}
    real = {b["id"] for b in blocks if b["reality"] == "real"}
    fermion = {f["id"] for f in basis.model.to_document()["fields"] if f["statistics"] == "fermion"}
    sizes = {b["id"]: b["size"] for b in blocks}
    result, gradients = {}, defaultdict(lambda: defaultdict(lambda: sp.S.Zero))

    def matrix(block, key):
        ident = (block, key)
        if ident not in result:
            budget.charge(sizes[block]**2)
            result[ident] = sp.zeros(sizes[block])
        return result[ident]

    for monomial, value in poly.items():
        degree = len(monomial)
        pieces = list(_pieces(value))
        budget.charge(degree*len(pieces))
        if degree == 2:
            a, b = monomial
            if b[0].startswith("~"):
                a, b = b, a
            block, i = pos[_slot(a)]
            other, j = pos[_slot(b)]
            if block == other and a[2:] == b[2:] and _slot(a)[0] not in fermion:
                for label, c in pieces:
                    if block in real:
                        m = matrix(block, (0, label))
                        m[i, j] += c/2
                        m[j, i] += c/2
                    elif a[0].startswith("~") and not b[0].startswith("~"):
                        matrix(block, (0, label))[i, j] += c
        sign = 1
        for k, c in enumerate(monomial):
            is_fermion = _slot(c)[0] in fermion
            if not c[0].startswith("~"):
                block, i = pos[_slot(c)]
                rest = monomial[:k]+monomial[k+1:]
                for label, v in pieces:
                    gradients[block, degree, label, c[2:], rest][i] += v*(sign if is_fermion else 1)
            if is_fermion:
                sign = -sign

    for (block, degree, label, _, rest), vector in gradients.items():
        budget.charge(len(vector)**2)
        m = matrix(block, (degree, label))
        weight = prod(factorial(n) for n in Counter(rest).values())
        for i, vi in vector.items():
            for j, vj in vector.items():
                m[i, j] += weight*vi.conjugate()*vj
    for (block, key), m in result.items():
        if block in real:
            m = m.applyfunc(sp.re)
        result[block, key] = m.applyfunc(sp.simplify)
    return result


def _intertwiner(left, right, basis, backgrounds, budget):
    limits, record = budget.limits, budget.search
    a, b = (_covariants(p, basis, budget) for p in (left, right))
    matrices, n = [], len(basis.order)
    for block in basis.blocks:
        start, size, name = block["offset"], block["size"], block["id"]
        real = block["reality"] == "real"
        if size == 1:
            matrices.append(sp.eye(1))
            continue
        pairs = []
        for k in sorted(k for k in a.keys() | b.keys() if k[0] == name):
            p, q = a.get(k, sp.zeros(size)), b.get(k, sp.zeros(size))
            if p.is_zero_matrix and q.is_zero_matrix:
                continue
            if any(not zero(v) for v in p.H-p) or any(not zero(v) for v in q.H-q):
                continue
            pairs.append((p, q))
        for v in backgrounds:
            col = v[start:start+size, :]
            outer = col*col.H
            if real:
                outer = outer.applyfunc(sp.re)
            if not outer.is_zero_matrix:
                pairs.append((outer, outer.conjugate()))
        if not pairs:
            matrices.append(sp.eye(size))
            continue
        status = unitary_intertwiner([p for p, _ in pairs], [q for _, q in pairs],
                                     real=real, max_trials=limits["max_trials"],
                                     max_operations=limits["max_operations"])
        record["intertwiners"].append({"block": name, "covariants": len(pairs),
                                        **{k: v for k, v in status.items() if k != "matrix"}})
        budget.charge(status["operations"])
        if status["status"] != "found":
            return None
        matrices.append(status["matrix"])
    budget.charge(n*n)
    return sp.diag(*matrices)


@lru_cache(maxsize=512)
def _turn(value):
    """Recognize a small exact root of unity without taking numeric arguments."""
    for d in (1, 2, 4, 8, 3, 6, 12):
        for i in range(d):
            if Fraction(i, d).denominator != d:
                continue
            a = 2*sp.pi*i/d
            if sp.expand(value-sp.cos(a)-sp.I*sp.sin(a)) == 0:
                return Fraction(i, d)
    return None


def _rephase(left, right, basis, matrix, backgrounds, budget):
    """Recover residual diagonal phases from monomials and fixed VEVs."""
    position = _positions(basis)
    n = len(position)
    constraints = {}
    for block in basis.blocks:
        if block["reality"] == "real":
            for slot in block["members"]:
                i = position[tuple(slot)]
                constraints[tuple(2*int(i == j) for j in range(n))] = Fraction(0)

    def constrain(row, v, w):
        if not v:
            return zero(w)
        turn = _turn(sp.expand(sp.simplify(w/v)))
        key = tuple(row)
        if turn is None or key in constraints and constraints[key] != turn:
            return False
        constraints[key] = turn
        return True

    budget.charge(n*(len(left)+len(right)+n*len(backgrounds)))
    for term in left.keys() | right.keys():
        row = [0]*n
        for c in term:
            row[position[_slot(c)]] += -1 if c[0].startswith("~") else 1
        p = dict(_pieces(left.get(term, sp.S.Zero)))
        q = dict(_pieces(right.get(term, sp.S.Zero)))
        for key in p.keys() | q.keys():
            if not constrain(row, p.get(key, 0), q.get(key, 0)):
                return None
    # X = U D and X v* = v imply D v* = U^H v.
    for v in backgrounds:
        target = matrix.H*v
        for i in range(n):
            if not constrain([int(i == j) for j in range(n)], v[i].conjugate(), target[i]):
                return None
    solution = solve_phase_equations(list(constraints), list(constraints.values()), n,
                                     max_operations=budget.limits["max_operations"])
    if solution is None:
        return None
    # Only submit phases exactly representable by the public input grammar.
    entries = []
    for q in solution:
        a = 2*sp.pi*q
        value = sp.expand(sp.cos(a)+sp.I*sp.sin(a))
        if value.has(sp.cos, sp.sin):
            return None
        entries.append(value)
    return (matrix*sp.diag(*entries)).applyfunc(sp.simplify)


def _candidates(left, right, basis, space, backgrounds, budget):
    n = len(basis.order)
    if n*n > budget.limits["max_entries"]:
        raise ResourceLimit("Basis search matrix exceeds max_entries.")
    identity = sp.eye(n)
    phase = _rephase(left, right, basis, identity, backgrounds, budget)
    if phase is not None:
        yield "phases", phase
    u = _intertwiner(left, right, basis, backgrounds, budget)
    if u is not None and u != identity:
        yield "intertwiner", u
        phase = _rephase(space.rotate(left, u), right, basis, u, backgrounds, budget)
        if phase is not None:
            yield "intertwiner_phases", phase
    # The intertwiners may be degenerate. Try component permutations with
    # a phase correction, lazily and within the same candidate budget.
    blocks = [(b["id"], range(b["size"])) for b in basis.blocks if b["size"] > 1]
    permutations = _permutation_product(blocks)
    next(permutations, None)  # identity
    for perm in permutations:
        pieces = []
        for b in basis.blocks:
            name, size = b["id"], b["size"]
            pieces.append(sp.eye(size)[list(perm[name]), :] if name in perm else sp.eye(size))
        u = sp.diag(*pieces)
        yield "permutation", u
        phase = _rephase(space.rotate(left, u), right, basis, u, backgrounds, budget)
        if phase is not None:
            yield "permutation_phases", phase


def _serialize(basis, matrix):
    result = {}
    for block in basis.blocks:
        i = block["offset"]
        j = i+block["size"]
        part = matrix[i:j, i:j]
        if part != sp.eye(j-i):
            data = matrix_strings(part)
            try:
                if any(not zero(exact_scalar(v) - original) for row, orig in zip(data, part.tolist())
                       for v, original in zip(row, orig)):
                    return None
            except ValueError:
                return None
            result[block["id"]] = data
    return result


def _backgrounds(lag, cfg, basis, space):
    if "vevs" not in cfg:
        return []
    directions, _ = _read_background(lag, cfg["vevs"], space._charge)
    columns = {}
    pos = _positions(basis)
    for slot, entries in directions.items():
        for indices, value in entries.items():
            vec = columns.setdefault(indices, sp.zeros(len(pos), 1))
            vec[pos[slot]] = value
    return list(columns.values())

def _search(session, target, config, limits):
    is_cp = target is None
    model = session.model
    a = model.to_document()
    report = dict(version=__version__, task="search_cp" if is_cp else "search_equivalence",
                  status="partial", verdict="undetermined", witness=None, verification=None,
                  model_id=model.model_id, source_model_sha256=model.source_model_sha256,
                  structured_input=a, configuration=config, configuration_sha256=source_digest(config),
                  diagnostics=[], limits=limits, search={"tested": 0, "operations": 0, "candidates": 0,
                                                        "intertwiners": [], "attempts": []},
                  scope={
                      "action": "Exact local classical action. Every accepted candidate passes the original "
                                "component-level verifier. No inference from spectra alone.",
                      "search": "Diagonal phases, kinetic-block unitary/orthogonal intertwiners and permutations. "
                                "No exhaustive continuous search. Phase ratios use exact roots of unity of "
                                "orders dividing 8 or 12; output matrices must pass the exact input grammar.",
                      "conclusion": "Undetermined never excludes a solution. A resource limit returns partial.",
                      "budgets": "max_trials per block; max_candidates globally; max_operations for the "
                                 "candidate generator and separately for each exact verification."})
    options = {k: limits[k] for k in _DEFAULTS}
    stats = report["search"]
    budget = _Budget(report)
    if is_cp:
        report["scope"]["cp"] = ("Fixed kinetic blocks, topological couplings zero. Supplied VEVs must be "
                                 "fixed without gauge compensation. Independent symbols require common CP.")
    else:
        other = target.model
        b = other.to_document()
        report.update(right_model_id=other.model_id, right_source_model_sha256=other.source_model_sha256,
                      right_structured_input=b)
        report["scope"]["equivalence"] = ("Preserve each field's multiplicity and the declared representation "
                                            "conventions. Assume matching gauge couplings and vacuum energy.")
    seen = set()

    def verify(method, rotations, maps=None):
        key = source_digest([rotations, maps])
        if key in seen:
            return False
        seen.add(key)
        if stats["candidates"] >= limits["max_candidates"]:
            raise ResourceLimit("Basis search exceeded max_candidates.")
        stats["candidates"] += 1
        if is_cp:
            sub = analyze_cp(session, config, X=rotations, **options)
            found = sub["cp_invariant"] is True and (
                "vevs" not in config or sub["vacuum_invariant"] is True)
            if method == "identity":
                report.update(canonical_cp_invariant=sub["canonical_cp_invariant"],
                              canonical_vacuum_invariant=sub["vacuum_invariant"])
        else:
            test = dict(config, rotations=rotations, **(maps or {}))
            sub = compare_models(session, target, test, max_mappings=limits["max_mappings"], **options)
            found = sub["verdict"] == "equivalent"
        stats["attempts"].append({"method": method, "verified": found})
        if report["verification"] is None or found or sub["status"] != "complete":
            report["verification"] = sub
        for name in ("basis_id", "point_id", "background_id", "right_basis_id", "right_point_id"):
            if name in sub:
                report[name] = sub[name]
        if sub["status"] != "complete":
            raise ResourceLimit(" ".join(sub["diagnostics"]) or "Incomplete candidate verification.")
        if found:
            witness = {"X": rotations} if is_cp else sub["witness"]
            report.update(status="complete", verdict="found", witness=witness, method=method)
            return True
        if not is_cp and sub["verdict"] == "inequivalent" and method == "identity":
            # Only the unrestricted structure or degree-norm test can reject the full comparison.
            report.update(status="complete", verdict="inequivalent", reason=sub["reason"])
            return True
        return False

    try:
        if verify("identity", {}):
            return report
        if not is_cp and report["verification"]["reason"] == "specified_map_incompatible":
            report["diagnostics"].append("Specified map incompatible. Other field maps may exist.")
            report["status"] = "complete"
            return report
        basis, lag, space, left = _prepare(session, config if is_cp else config["left"], limits)
        if is_cp:
            backgrounds = _backgrounds(lag, config, basis, space)
            cp_target = _CP(space, lag).apply(left)
            attempts = [(None, None)]
        else:
            backgrounds = []
            _, _, _, q = _prepare(target, config["right"], limits)
            attempts = _structural_maps(a, b, config, budget)

        for groups, fields in attempts:
            if is_cp:
                right, maps = cp_target, None
            else:
                budget.candidate()
                maps = {"group_map": groups, "field_map": fields}
                right = _relabel(q, b, a, {v: k for k, v in groups.items()}, {v: k for k, v in fields.items()},
                                 {}, space._canonical, budget)
            for method, matrix in _candidates(left, right, basis, space, backgrounds, budget):
                rotations = _serialize(basis, matrix)
                if rotations is None:
                    report["diagnostics"].append("A candidate exceeded the supported exact scalar grammar.")
                    continue
                # Identity was already checked for every structural map.
                if rotations and verify(method, rotations, maps):
                    return report
        if any(entry["reason"] == "trial_limit" for entry in stats["intertwiners"]):
            raise ResourceLimit("An intertwiner search reached max_trials.")
        report["diagnostics"].append("No full witness in the tested families. Other transformations may exist.")
        report["status"] = "complete"
    except (ResourceLimit, NotImplementedError, sp.polys.polyerrors.BasePolynomialError) as exc:
        report["diagnostics"].append(str(exc) or "The exact search could not be completed.")
    return report


def search_cp(document, configuration=None, *, max_trials=64, max_candidates=64, **options):
    """Seek a generalized CP preserving the full action and any specified VEV."""
    limits = _limits(dict(_DEFAULTS, max_trials=64, max_candidates=64),
                     dict(options, max_trials=max_trials, max_candidates=max_candidates))
    session = _session(document)
    config = _config(session.model, configuration) if configuration is not None else {}
    check_keys(config, {"parameters", "real_symbols", "unspecified", "matrices", "vevs"}, "CP search")
    return _search(session, None, config, limits)


def search_equivalence(left, right, configuration=None, *, max_mappings=256, max_trials=64,
                       max_candidates=64, **options):
    """Seek an exact continuous basis change relating two fixed local actions."""
    limits = _limits(dict(_DEFAULTS, max_mappings=256, max_trials=64, max_candidates=64),
                     dict(options, max_mappings=max_mappings, max_trials=max_trials, max_candidates=max_candidates))
    source, target = _session(left), _session(right)
    config = {} if configuration is None else deepcopy(configuration)
    check_keys(config, {"left", "right", "group_map", "field_map"}, "Continuous equivalence search")
    for key, session in (("left", source), ("right", target)):
        if key not in config:
            raise ValueError("Supply both left and right fixed parameter points.")
        point = config[key]
        config[key] = _config(session.model, point)
        if isinstance(point, ParameterPoint):
            config[key].setdefault("unspecified", "independent")
    return _search(source, target, config, limits)
