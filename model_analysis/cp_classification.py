# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Classical CP classification with exact proofs in two supported complete families."""
from __future__ import annotations

from collections import defaultdict
from itertools import combinations

try:
    import sympy as sp
except ImportError as exc:
    raise ImportError("CP classification needs SymPy. Install model-analysis[flavour].") from exc

from physics_core import ResourceLimit, smith_kernel, source_digest
from physics_core.schema import check_keys

from . import __version__
from .basis_search import _DEFAULTS, _config, _prepare, _session, search_cp
from .flavour_vacuum import _read_background
from .generalized_cp import _CP, _is_zero, analyze_cp
from .mass_common import matrix_strings
from .session import _limits


def _pair_dimension(basis, table):
    """Two identical scalar multiplets with the full U(1) or U(2) acting on internal indices."""
    if len(basis.blocks) != 1:
        return None
    block, = basis.blocks
    if block["group"] != "U(2)" or block["lorentz"] != ["0", "0"]:
        return None
    charged = False
    dimension = 1
    for factor in table["groups"]:
        rep = block["representations"][factor["id"]]
        if factor["kind"] == "u1":
            if factor["role"] == "gauge" and rep != "0":
                charged = True
        elif factor["kind"] == "lie" and any(rep):
            if (dimension != 1 or factor["role"] != "gauge" or factor["family"] != "A"
                    or factor["rank"] != 1 or rep != [1]):
                return None
            dimension = 2
        elif factor["kind"] not in ("lie", "cyclic"):
            return None
    return dimension if charged else None


def _key(slot):
    return slot[0].removeprefix("~"), slot[1]


def _bilinears(u, v, p, q):
    # u = H1^dag H1, v = H2^dag H2, p = H1^dag H2, q = H2^dag H1.
    return [u+v, p+q, sp.I*(q-p), u-v]


def _pair_potential(d, order, polynomial, charge):
    """Match component monomials to V=L.K+K^T Q K, with K_i=H^dag sigma_i H."""
    indices = {tuple(k): j for j, k in enumerate(order)}
    z = sp.symbols(f"z0:{4*d}", cls=sp.Dummy)
    def component(slot):
        name, *rest = slot
        internal = sum(slot[4:])
        return z[(int(name.startswith("~"))*2+indices[_key(slot)])*d+internal]

    def gram(i, j):
        return sum(z[(i+2)*d+k]*z[j*d+k] for k in range(d))

    k = _bilinears(gram(0, 0), gram(1, 1), gram(0, 1), gram(1, 0))
    # For two charged singlets K0²=|K|². Fix one coefficient to remove this redundancy.
    terms = [(a, b) for a in range(4) for b in range(a, 4) if d == 2 or (a, b) != (2, 2)]
    templates = k + [k[a]*k[b] for a, b in terms]
    charge((1+len(polynomial))*len(templates)**2)
    potential = -sum((c*sp.prod(component(slot) for slot in monomial)
                      for monomial, c in polynomial.items()), sp.S.Zero)
    target = sp.Poly(potential, *z).as_dict()
    columns = [sp.Poly(h, *z).as_dict() for h in templates]
    keys = sorted(set(target).union(*columns))
    A = sp.Matrix([[c.get(m, 0) for c in columns] for m in keys])
    b = sp.Matrix([target.get(m, 0) for m in keys])
    pivot = A.T.rref()[1]
    if len(pivot) != len(templates):
        raise ArithmeticError("Unexpected bilinear identity.")
    fit = (A[list(pivot), :].inv()*b[list(pivot), :]).applyfunc(sp.simplify)
    if not all(_is_zero(c) for c in A*fit-b) or not all(_is_zero(sp.im(c)) for c in fit):
        raise ArithmeticError("Could not reproduce the Hermitian potential from the bilinears.")
    q = sp.zeros(4)
    for (i, j), value in zip(terms, fit[4:]):
        q[i, j] = q[j, i] = value if i == j else value/2
    return fit[:4, :], q


def _gram_point(order, directions):
    a, b = (directions.get(tuple(slot), {}) for slot in order)
    def dot(v, w):
        return sum((value.conjugate()*w.get(key, 0) for key, value in v.items()), sp.S.Zero)
    return sp.Matrix(_bilinears(dot(a, a), dot(b, b), dot(a, b), dot(b, a))).applyfunc(sp.simplify)


def _reflection(E, seeds):
    """Improper stabilizer iff the E-cyclic hull of the required fixed vectors is proper."""
    columns = []
    names = []
    for label, seed in seeds:
        col = seed
        for exponent in range(3):
            columns.append(col)
            names.append(label if not exponent else f"E^{exponent} {label}")
            col = E*col
    span = sp.Matrix.hstack(*columns)
    pivot = span.rref(iszerofunc=_is_zero, simplify=sp.simplify)[1]
    generators = span[:, list(pivot)]
    evidence = dict(span_rank=len(pivot), independent=[names[i] for i in pivot],
                    vectors=matrix_strings(generators), improper_symmetry=len(pivot) < 3)
    if len(pivot) == 3:
        determinant = sp.simplify(generators.det())
        if _is_zero(determinant):
            raise ArithmeticError("Rank witness is singular.")
        evidence["oriented_volume"] = str(determinant)
    elif len(pivot) == 2:
        normal = generators[:, 0].cross(generators[:, 1])
        reflection = (sp.eye(3)-2*normal*normal.T/normal.dot(normal)).applyfunc(sp.simplify)
        if not all(_is_zero(x) for x in [*(E*reflection-reflection*E),
                                         *(reflection*generators-generators),
                                         *(reflection.T*reflection-sp.eye(3)), reflection.det()+1]):
            raise ArithmeticError("Invalid reflection certificate.")
        evidence["reflection"] = matrix_strings(reflection)
    return evidence


def _minimum(d, L, Q, K):
    """A sufficient global certificate on the forward cone (singlets: its boundary)."""
    H = sp.diag(1, -1, -1, -1)
    grad = L+2*Q*K
    norm = sp.simplify(K.dot(H*K))
    if _is_zero(K[0]):
        return {"status": "unverified"}
    multiplier = (sp.simplify(grad[0]/(2*K[0])) if _is_zero(norm) else sp.S.Zero)
    residual = grad - 2*multiplier*H*K
    if not all(_is_zero(x) for x in residual):
        return {"status": "nonstationary", "residual": list(map(str, residual))}
    shifted = Q - multiplier*H
    minors = [sp.simplify(shifted.extract(rows, rows).det())
              for size in range(1, 5) for rows in combinations(range(4), size)]
    # V(K')-V(K) = (K'-K)^T shifted (K'-K) + multiplier K'^T H K'.
    certified = (d == 1 or multiplier.is_nonnegative is True) and all(
        m.is_nonnegative is True for m in minors)
    return dict(status="global_minimum" if certified else "unverified",
                multiplier=str(multiplier), shifted_principal_minors=list(map(str, minors)),
                value=str(sp.simplify(L.dot(K)+K.dot(Q*K))))


def _pair(d, basis, space, poly, directions):
    L, Q = _pair_potential(d, basis.order, poly, space._charge)
    seeds = [("xi", L[1:, :]), ("eta", Q[1:, 0])]
    E = Q[1:, 1:]
    proof = dict(method="bilinear_reflection", internal_dimension=d, L=list(map(str, L)),
                 Q=matrix_strings(Q), action=_reflection(E, seeds))
    if directions is not None and proof["action"]["improper_symmetry"]:
        K = _gram_point(basis.order, directions)
        proof.update(K=list(map(str, K)), background=_reflection(E, seeds + [("K", K[1:, :])]),
                     minimum=_minimum(d, L, Q, K))
    return proof


def _phase_proof(equations, n, space):
    """A torus equation is solvable iff every integer character of its cokernel vanishes."""
    rows = {}
    for row, rhs in equations:
        if not _is_zero(rhs*rhs.conjugate()-1):
            return dict(compatible=False, obstruction="non_unit_modulus", rhs=str(rhs))
        if row in rows and not _is_zero(rhs - rows[row]):
            return dict(compatible=False, obstruction="conflicting_phases", row=list(row),
                        rhs=[str(rows[row]), str(rhs)])
        rows[row] = rhs
    m = len(rows)
    space._charge(m*(m+n))
    # Columns after the Smith rank span the integral kernel of D^T.
    system = [list(col) for col in zip(*rows)] if rows else [[] for _ in range(n)]
    diagonal, kernel = smith_kernel(system, m, space.max_operations)
    proof = dict(compatible=True, smith_diagonal=list(diagonal),
                 equations=[{"exponents":list(row), "phase":str(v)} for row,v in rows.items()])
    for column in kernel[len(diagonal):]:
        if sum(map(abs, column)) > 1024:
            raise ResourceLimit("Phase compatibility product exceeds the exact exponent budget.")
        space._charge(sum(map(abs, column)))
        value = sp.simplify(sp.prod(z**e for z,e in zip(rows.values(), column) if e))
        if not _is_zero(value-1):
            proof.update(compatible=False, obstruction="nontrivial_character",
                         character=list(column), residual_phase=str(value))
            break
    return proof


def _singleton(basis, lag, space, poly, directions):
    """Cover all X for 1 by 1 kinetic blocks, even for non-root-of-unity phases."""
    slots = {tuple(k): i for i, k in enumerate(basis.order)}
    n = len(slots)
    constraints = []
    for block in basis.blocks:
        if block["reality"] == "real":
            constraints.append((tuple(2*int(block["offset"] == j) for j in range(n)), sp.S.One))
    conjugated = _CP(space, lag).apply(poly)
    space._charge(n*(len(poly)+len(conjugated)))
    for term in sorted(poly.keys() | conjugated.keys()):
        a = poly.get(term, sp.S.Zero)
        b = conjugated.get(term, sp.S.Zero)
        if _is_zero(a):
            if not _is_zero(b):
                return {"method":"diagonal_phases", "action":dict(compatible=False, obstruction="support")}
            continue
        row = [0]*n
        for slot in term:
            row[slots[_key(slot)]] += -1 if slot[0].startswith("~") else 1
        constraints.append((tuple(row), sp.simplify(b/a)))
    proof = dict(method="diagonal_phases", action=_phase_proof(constraints, n, space))
    if directions is not None and proof["action"]["compatible"]:
        for key, vector in directions.items():
            for value in vector.values():
                if not _is_zero(value):
                    constraints.append((tuple(int(j == slots[key]) for j in range(n)),
                                        sp.simplify(value/value.conjugate())))
        solution = _phase_proof(constraints, n, space)
        table = lag["structured_input"]
        active = {name for (name,_), vector in directions.items()
                  if any(not _is_zero(v) for v in vector.values())}
        # A gauge phase can be absorbed into a diagonal X. A non-Abelian motion
        # of the background that mixes components need not be a phase.
        nonabelian = any(any(f["representations"][g["id"]]) for g in table["groups"]
                         if g["kind"] == "lie" and g["role"] == "gauge"
                         for f in table["fields"] if f["id"] in active)
        proof["background"] = dict(solution, nonabelian_compensation_unknown=nonabelian)
    return proof


def _singlet_minimum(session, basis, point, poly, directions, options):
    """Use the shared vacuum solver for one complex singlet, checking V(v) independently."""
    if len(basis.blocks) != 1 or basis.blocks[0]["lorentz"] != ["0", "0"]:
        return None
    reps = basis.blocks[0]["representations"]
    if any(g["kind"] == "lie" and any(reps[g["id"]]) for g in session.model.to_document()["groups"]):
        return None
    from physics_core.symbolic import exact_scalar
    from .vacuum_stability import analyze_vacuum_stability
    options = {k:v for k,v in options.items() if k != "max_flavour_generators"}
    config = {k:v for k,v in point.items() if k in ("parameters", "matrices", "unspecified")}
    if config.get("unspecified") == "independent" or point.get("real_symbols"):
        return None
    report = analyze_vacuum_stability(session, config, **options)
    minimum = report["global_minimum"]
    if not minimum:
        return dict(status="unverified", method="vacuum_stability", diagnostics=report["diagnostics"])
    def field(slot):
        x = directions.get(_key(slot), {}).get(slot[4:], sp.S.Zero)
        return x.conjugate() if slot[0].startswith("~") else x

    value = sp.simplify(-sum(c*sp.prod(field(s) for s in t) for t,c in poly.items()))
    try:
        equal = _is_zero(value-exact_scalar(minimum["value"]))
    except ValueError:
        return dict(status="unverified", method="vacuum_stability")
    return dict(status="global_minimum" if equal else "above_global_minimum",
                method="vacuum_stability", value=str(value), global_minimum=minimum,
                potential=report["potential"], certificate=report["certificate"])


def _uniform_phase(basis, table, X, directions, charge):
    """Exhibit one shared gauge phase restoring every nonzero VEV in a given CP image."""
    order = list(map(tuple, basis.order))
    matrix = basis.transform(X).matrix
    original, image = {}, defaultdict(lambda: sp.S.Zero)
    for slot, vector in directions.items():
        for index, value in vector.items():
            original[slot, index] = value
            charge(len(order))
            for i, target in enumerate(order):
                image[target, index] += matrix[i, order.index(slot)]*value.conjugate()
    phases = {}
    for key in original.keys() | image.keys():
        u, v = original.get(key, 0), image.get(key, 0)
        if _is_zero(v):
            if not _is_zero(u):
                return None
        else:
            phase = sp.simplify(u/v)
            if not _is_zero(phase*phase.conjugate()-1):
                return None
            phases[key] = phase
    if not phases:
        return None
    factor = next(iter(phases.values()))
    if not all(_is_zero(x-factor) for x in phases.values()):
        return None
    reps = {f["id"]:f["representations"] for f in table["fields"]}
    for g in table["groups"]:
        if g["kind"] == "u1" and g["role"] == "gauge":
            values = {reps[slot[0]][g["id"]] for slot, _ in phases}
            if len(values) == 1 and "0" not in values:
                return dict(factor=g["id"], charge=next(iter(values)), phase_on_vevs=str(factor),
                            convention="D(g) X conjugate(v) = v", common_phase_verified=True)
    return None


def _classify(result, session, config, options, limits):
    point = {k:v for k,v in config.items() if k != "X"}
    has_v = "vevs" in point
    direct = analyze_cp(session, config, **options)
    result["candidate"] = {k:direct.get(k) for k in (
        "cp_invariant", "canonical_cp_invariant", "vacuum_invariant", "test", "X")}
    for k in ("point_id", "background_id", "basis_id", "order", "free_symbols", "coverage"):
        if k in direct:
            result[k] = direct[k]
    if direct["status"] != "complete":
        result["diagnostics"].extend(direct["diagnostics"])
        return
    action = True if direct["cp_invariant"] else None
    background = True if action and direct["vacuum_invariant"] else None
    if action:
        result["witness"] = {"X":config.get("X", {}), "method":"verified_candidate"}
    basis,lag,space,poly = _prepare(session, point, limits)
    directions = (_read_background(lag, point["vevs"], space._charge)[0] if has_v else None)
    if action and has_v and not background:
        phase = _uniform_phase(basis, result["structured_input"], config.get("X", {}), directions, space._charge)
        if phase is not None:
            result["gauge_compensation"] = phase
            background = True

    if action:
        result["witness_scope"] = "action_and_background" if background else "action"

    proof = None
    if not direct["free_symbols"]:
        d = _pair_dimension(basis, result["structured_input"])
        if d:
            proof = _pair(d, basis, space, poly, directions)
            a = proof["action"]["improper_symmetry"]
            v = proof.get("background", {}).get("improper_symmetry")
            if has_v and a:
                result["minimum"] = proof["minimum"]
        elif all(block["size"] == 1 for block in basis.blocks):
            proof = _singleton(basis, lag, space, poly, directions)
            a = proof["action"]["compatible"]
            v = proof.get("background", {}).get("compatible")
            if v is False and proof["background"]["nonabelian_compensation_unknown"]:
                v = None
            if has_v and a:
                minimum = _singlet_minimum(session, basis, point, poly, directions, options)
                if minimum is not None:
                    result["minimum"] = minimum
        if proof is not None:
            if (action and not a) or (background and v is False):
                raise ArithmeticError("A verified CP contradicts the exact obstruction.")
            action = a
            background = v if v is not None else background
            result["certificate"] = proof

    # Seek a direct field-space witness if one was not supplied or an orbit
    # certificate alone established existence. Never use a failed search as proof.
    if action is not False and background is not False and (
            action is None or not result["witness"] or (has_v and result["witness_scope"] != "action_and_background")):
        queries = [point]
        if has_v and action is None:
            queries.append({k:v for k,v in point.items() if k != "vevs"})
        for query in queries:
            found = search_cp(session, query, **limits)
            result["search"].append({k:found.get(k) for k in ("verdict", "status", "method", "diagnostics")})
            if found["verdict"] == "found":
                action = True
                result["witness"] = dict(found["witness"], method=found["method"])
                if "vevs" in query:
                    background = True
                elif has_v:
                    phase = _uniform_phase(basis, result["structured_input"], found["witness"]["X"],
                                           directions, space._charge)
                    if phase is not None:
                        result["gauge_compensation"] = phase
                        background = True
                covers_v = "vevs" in query or result["gauge_compensation"] is not None
                result["witness_scope"] = "action_and_background" if covers_v else "action"
                break
    result.update(action_cp_invariant=action, vacuum_cp_invariant=background)
    if action is False:
        result.update(verdict="explicit_cp_violation", status="complete")
    elif action and not has_v:
        result.update(verdict="action_cp_conserving", status="complete")
    elif action and background:
        result.update(verdict="cp_conserving", status="complete")
    elif action and background is False:
        if result["minimum"]["status"] == "global_minimum":
            result.update(verdict="spontaneous_cp_violation", status="complete")
        else:
            result.update(verdict="cp_breaking_background")
            result["diagnostics"].append(
                "All covered CP symmetries are broken at the given point. No global minimum certificate.")
    else:
        result["diagnostics"].append("No full classification. The witness search cannot exclude other CP maps.")


def classify_cp(model, config=None, *, max_trials=64, max_candidates=64, **options):
    """Classify a fixed classical action and optional VEV, modulo the covered gauge orbit.

    X is an optional initial witness. Negative conclusions require exact
    obstruction certificates within the stated kinetic blocks and automorphisms.
    """
    common = _limits(_DEFAULTS, options)
    limits = _limits(dict(common, max_trials=64, max_candidates=64),
                     dict(max_trials=max_trials, max_candidates=max_candidates))
    session = _session(model)
    source = session.model
    config = {} if config is None else _config(source, config)
    check_keys(config, {"parameters", "matrices", "real_symbols", "unspecified", "vevs", "X"},
               "CP classification")
    point = {k:v for k,v in config.items() if k != "X"}
    result = dict(task="classify_cp", version=__version__, model_id=source.model_id,
                  source_model_sha256=source.source_model_sha256, structured_input=source.to_document(),
                  configuration=point, configuration_sha256=source_digest(point), limits=limits,
                  cp_configuration=config, cp_configuration_sha256=source_digest(config),
                  status="partial", verdict="undetermined", action_cp_invariant=None, vacuum_cp_invariant=None,
                  candidate=None, certificate=None, witness=None, witness_scope=None, search=[], diagnostics=[],
                  gauge_compensation=None, minimum={"status":"unverified" if "vevs" in config else "not_supplied"},
                  scope={"action":"Classical canonical kinetic terms, zero topological terms. No quantum statement.",
                         "transformations":"Fixed kinetic blocks and internal conjugation as in analyze_cp. "
                                           "No factor exchange or general finite automorphisms.",
                         "negative_proof":"Fixed coefficients only. Singleton blocks or two identical charged complex "
                                          "scalars with U(1) or SU(2) x U(1) acting on their internal indices.",
                         "vacuum":"CP of the supplied background modulo gauge. Spontaneous violation requires "
                                  "a certified global minimum. No claim about other vacua.",
                         "symbolic":"Free parameters permit positive common identities only.",
                         "limits":"Budgets apply independently per search, proof and component verification."})
    try:
        _classify(result, session, config, common, limits)
    except (ResourceLimit, NotImplementedError, sp.polys.polyerrors.BasePolynomialError) as exc:
        result["diagnostics"].append(str(exc) or "Exact classification unavailable.")
    return result
