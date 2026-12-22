# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Canonical, unshifted classical component tensors for standalone consumers."""
from copy import deepcopy
from itertools import product
import sympy as sp
from physics_core import Basis, ParameterPoint, LieGroup, ResourceLimit, source_digest
from physics_core.component_action import component_action_id
from physics_core.indices import quadratic_index
from physics_core.schema import check_keys
from physics_core.symbolic import exact, flavour_symbols
from . import __version__
from .session import AnalysisSession, _resolve
from .flavour_input import real_coordinates, complex_coordinates
from .mass_fermion import build_fermion_sector
from .vacuum_stability import scalar_potential


def _canonical(metric):
    if not metric.rows or metric == sp.eye(metric.rows):
        return sp.eye(metric.rows)
    U = metric.cholesky().H.inv()
    if (U.H * metric * U - sp.eye(metric.rows)).applyfunc(sp.simplify) != sp.zeros(metric.rows):
        raise ArithmeticError("Kinetic normalization failed.")
    return U


def _matrix(rows):
    return sp.Matrix([[exact(x) for x in row] for row in rows])


def _gauge_actions(lag, cmap, q):
    """Return real antisymmetric scalar generators with long roots of length squared two."""
    if not q:
        return {}
    records = lag["gauge"]["gauge_fields"]
    groups = {g["id"]:g for g in lag["structured_input"]["groups"]}
    by_name = {x["field"]:x for x in lag["field_basis"]}
    out = {}
    for gauge in records:
        fid, labels = gauge["factor"], gauge["basis"]
        factor = groups[fid]
        norm = sp.S.One
        if factor["kind"] == "lie":
            ref = gauge["metric_normalization"]["trace_representation_dynkin_labels"]
            norm = sp.Rational(quadratic_index(LieGroup(factor["family"], factor["rank"]), ref))
        transform = _canonical(_matrix(gauge["kinetic_metric"])/norm)
        raw = [sp.zeros(len(q)) for _ in labels]
        for kinetic in lag["matter_kinetic"]:
            if kinetic["kind"] != "scalar":
                continue
            for action in kinetic["covariant_derivative"]:
                if action["factor"] != fid:
                    continue
                name = kinetic["field"]
                row = by_name[name]
                dims = [item["dimension"] for item in row["internal_factors"]]
                slots = [(name, f, 0, 0, *x) for f in range(row["flavours"])
                         for x in product(*(range(d) for d in dims))]
                emb = sp.Matrix([cmap[key] for key in slots]).jacobian(q)
                realify = lambda mat: mat.applyfunc(sp.re).col_join(mat.applyfunc(sp.im))
                E = realify(emb)
                # Each multiplet only occupies its own coordinate columns.
                active = [j for j in range(E.cols) if E[:,j] != sp.zeros(E.rows,1)]
                short = E[:,active]
                left = (short.T*short).inv()*short.T
                for index, tag in enumerate(labels):
                    mats = [sp.eye(row["flavours"]), *[sp.eye(d) for d in dims]]
                    mats[1+action["internal_slot"]] = _matrix(action["actions"][tag])
                    image = realify(sp.kronecker_product(*mats)*emb)
                    coeff = left*image
                    if (short*coeff-image).applyfunc(sp.simplify) != sp.zeros(*image.shape):
                        raise ArithmeticError("Scalar reality map does not intertwine gauge transformations.")
                    for i, j in enumerate(active):
                        raw[index][j,:] = coeff[i,:]
        matrices = []
        for j in range(transform.cols):
            gen = sum((raw[i]*transform[i,j] for i in range(len(raw))), sp.zeros(len(q))).applyfunc(sp.simplify)
            if gen + gen.T != sp.zeros(len(q)):
                raise ArithmeticError("A scalar generator is not real antisymmetric.")
            matrices.append([[i,k,str(x)] for (i,k),x in sorted(gen.todok().items())])
        out[fid] = matrices
    return out


def _weyl(lag, couplings, cmap):
    """Treat the scalar component in a Yukawa term as a commuting background."""
    terms, values = [], dict(couplings)
    for term in lag["local_terms"]:
        if term["kind"] not in ("yukawa","fermion_mass") or not values[term["coefficient"]]:
            continue
        t = dict(term)
        for kind in ("polynomial", "conjugate_polynomial"):
            reduced = []
            for row in term.get(kind, []):
                scalar = [tuple(c) for c in row["components"] if tuple(c) in cmap]
                others = [c for c in row["components"] if tuple(c) not in cmap]
                if len(others)!=2 or len(scalar)!=int(term["kind"]=="yukawa"):
                    raise ValueError("Expected a mass bilinear or a renormalizable Yukawa coupling.")
                powers = {}
                if scalar:
                    label = "_bg_"+str(len(values))
                    values[label] = cmap[scalar[0]]
                    powers[label] = 1
                reduced.append(dict(row, components=others, vev_powers=powers))
            t[kind] = reduced
        terms.append(t)
    sector = build_fermion_sector(dict(lag,local_terms=terms), symbols=values, max_coordinates=128)
    if sector["status"]!="complete":
        raise ResourceLimit(str(sector["diagnostics"]))
    norm = _canonical(sector["kinetic_matrix"])
    mass = (norm.T*sector["mass_matrix"]*norm).applyfunc(sp.expand)
    return mass, [row["field"] for row in sector["coordinates"]]


def _components(lag, binding):
    values, _ = real_coordinates(lag, binding, 2_000_000)
    # Internal compiler IDs are deliberately outside the public input language.
    reserved = set(binding.get("real_symbols", []))
    auto = sorted({v for a in values.values() for v in a.free_symbols if v.name.startswith("c_")}, key=str)
    renamed = {}
    for sym in auto:
        name = "p" + sym.name[1:]
        while name in reserved:
            name += "_"
        reserved.add(name)
        renamed[sym] = sp.Symbol(name, real=True)
    values = {k:v.xreplace(renamed) for k,v in values.items()}
    couplings = {}
    for term in lag["local_terms"]:
        k = term["coefficient"]
        couplings[k] = (values[k+".re"] + sp.I*values[k+".im"]
                        if term["add_hermitian_conjugate"] else values[k])
    data = scalar_potential(lag, max_coordinates=24)
    old = data["coordinate_symbols"]
    change = _canonical(data["kinetic_matrix"])
    prefix = "phi"
    while any(prefix+str(i) in reserved for i in range(len(old))):
        prefix += "_"
    q = [sp.Symbol(prefix+str(i),real=True) for i in range(len(old))]
    replace = dict(zip(old,change*sp.Matrix(q))) if old else {}
    cmap = {k:v.xreplace(replace) for k,v in data["component_map"].items()}
    replace.update({v:values[k] for k,v in data["parameter_values"].items()})
    V = sp.expand(data["potential"].xreplace(replace))
    mass, fermions = _weyl(lag, couplings, cmap)
    names = list(binding.get("real_symbols", [])) + [str(v) for v in renamed.values()]
    flavour_symbols(names)
    if len(names) > 256:
        raise ResourceLimit("More than 256 real material coefficients. Select an explicit parameter family.")
    terms = [[list(p),str(x)] for p,x in sp.Poly(V,*q).terms() if x] if q else []
    entries = [[i,j,str(sp.expand(sp.re(z))),str(sp.expand(sp.im(z)))]
               for (i,j),z in sorted(mass.todok().items()) if i<=j]
    return (dict(fields=[str(s) for s in q], real_symbols=names, scalar_terms=terms,
                 weyl_fields=fermions, weyl_entries=entries, scalar_generators=_gauge_actions(lag,cmap,q)),
            complex_coordinates(values), data["coordinates"])


def export_rge(model, config=None):
    model, compile_action = _resolve(model if isinstance(model, AnalysisSession) else AnalysisSession(model))
    binding = deepcopy(config) if config is not None else {}
    check_keys(binding, {"real_symbols","parameters","unspecified","matrices"}, "Action binding")
    report = dict(task="export-rge", status="partial", version=__version__, model_id=model.model_id,
                  structured_input=model.to_document(), configuration=binding,
                  configuration_sha256=source_digest(binding), diagnostics=[],
                  conventions={"kinetic":"canonical real scalars and left Weyl fermions",
                               "gauge":"standard quadratic indices, SU(N) fundamental T=1/2",
                               "vacuum_energy":"excluded", "basis":"unbroken"})
    try:
        point = ParameterPoint.from_document(Basis(model,max_generators=256),binding)
        lag = compile_action()
        if lag["status"]!="complete":
            raise ResourceLimit("The compiled local action is incomplete.")
        if lag["gauge"].get("abelian_mixing"):
            raise ResourceLimit("Use the standalone gauge task for multiple Abelian connections.")
        components, bindings, coordinates = _components(lag,binding)
        report.update(status="complete", family_id=point.point_id, components=components,
                      action_id=component_action_id(model.model_id,point.point_id,components),
                      bindings=bindings, coordinates=coordinates, scalar_count=len(components["fields"]),
                      weyl_count=len(components["weyl_fields"]))
    except (ResourceLimit, ArithmeticError, NotImplementedError) as exc:
        report["diagnostics"].append(str(exc))
    return report
