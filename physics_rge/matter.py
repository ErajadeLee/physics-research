# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""One-loop MS-bar running in a canonical, real-scalar / left-Weyl basis.

Use field polynomials instead of dense rank-four tensors. Matrix rows with no
mass or Yukawa entry need only be counted in the gauge equation.
"""
from fractions import Fraction

import sympy as sp
from physics_core import LieGroup, ResourceLimit
from physics_core.algebra import polynomial_expression
from physics_core.component_action import read_component_action
from physics_core.contractions import contract
from physics_core.indices import quadratic_casimir
from physics_core.schema import check_keys
from physics_core.symbolic import flavour_symbols

from . import __version__
from .gauge import generate_gauge
from .system import NORMALIZATION, system_id


def _parse(value, symbols):
    # Use only the bounded Core parser, including for transported components.
    dummy = sp.Symbol("auxiliary", real=True)
    out = polynomial_expression(value, symbols or [dummy], max_degree=6)
    if not symbols and out.free_symbols:
        raise ValueError("Expected a constant.")
    return out


def _poly(expr, q, degree):
    if not q:
        return {():expr} if expr else {}
    result = sp.Poly(sp.expand(expr), *q, domain="EX")
    if result.total_degree() > degree:
        raise ValueError("Expected a renormalizable polynomial of field degree <= "+str(degree))
    return result.as_dict()


def _trace2(matrix):
    if not matrix.rows:
        return sp.S.Zero
    entries = matrix.todok()
    if not entries:
        return sp.S.Zero
    return contract("ij,ji->", [entries,entries],
                    dimensions={"i":matrix.rows,"j":matrix.rows}).get((), sp.S.Zero)


def _complex(x, symbols):
    if isinstance(x, list):
        if len(x) != 2:
            raise ValueError("Complex entries require [real, imaginary].")
        return _parse(x[0],symbols) + sp.I*_parse(x[1],symbols)
    return _parse(x,symbols)


def _tree(c, q, p, exported):
    size = len(q)
    entries = {}
    if exported:
        V = sp.S.Zero
        for powers, coeff in c["scalar_terms"]:
            if (len(powers) != size or any(type(v) is not int or v<0 for v in powers)
                    or sum(powers)>4):
                raise ValueError("Invalid potential monomial.")
            V += _parse(coeff,p)*sp.prod(x**k for x,k in zip(q,powers))
        ids = c["weyl_fields"]
        for i,j,r,h in c["weyl_entries"]:
            if (type(i) is not int or type(j) is not int or
                    not 0<=i<=j<len(ids) or (i,j) in entries):
                raise ValueError("Bad or repeated upper triangular Weyl index.")
            entries[i,j] = entries[j,i] = _complex([r,h], q+p)
    else:
        V = _parse(c.get("potential",0),q+p)
        m = c.get("weyl_mass",[])
        if not isinstance(m,list) or any(not isinstance(row,list) or len(row)!=len(m) for row in m):
            raise ValueError("weyl_mass must be square.")
        if len(m)>64:
            raise ResourceLimit("Use at most 64 Weyl components in direct input.")
        ids = [None]*len(m)
        entries = {(i,j):_complex(x,q+p) for i,row in enumerate(m) for j,x in enumerate(row) if x!=0}
    entries = {ij:z for ij,z in entries.items() if z!=0}
    active = sorted({i for ij in entries for i in ij})
    if len(active)>48:
        raise ResourceLimit("At most 48 interacting Weyl components.")
    pos = {i:j for j,i in enumerate(active)}
    M = sp.SparseMatrix(len(pos),len(pos),{(pos[i],pos[j]):z for (i,j),z in entries.items()})
    if M.T != M:
        raise ValueError("The Weyl mass polynomial must be symmetric.")
    v = _poly(V,q,4)
    if (0,)*size in v:
        raise ValueError("Exclude the field-independent vacuum energy from the tree basis.")
    for z in entries.values():
        _poly(z,q,1)
    return V, M, [ids[i] for i in active]


def _gauge(model, config, c, q, fermions):
    ns, nf = len(q), len(fermions)
    Cs, Cf = sp.zeros(ns), sp.zeros(nf)
    columns = []
    doc = model.to_document() if model is not None else {}
    groups = {g["id"]:g for g in doc.get("groups",[]) if g["role"]=="gauge"
              and g["kind"] in ("lie","u1")}
    if not groups:
        if config.get("couplings"):
            raise ValueError("Gauge couplings require gauge factors.")
        return Cs,Cf,sp.S.Zero,{}
    if sum(g["kind"]=="u1" for g in groups.values())>1:
        raise ResourceLimit("Multiple U(1) factors are supported by gauge only.")
    result = generate_gauge(model, config)
    if result["status"] != "complete":
        raise ResourceLimit(str(result.get("diagnostics")))
    mapping = dict(result["simple_symbols"])
    abelian = result["abelian"]
    if abelian["order"]:
        mapping[abelian["order"][0]] = abelian["symbols"][0][0]
    flavour_symbols(c["fields"]+c["real_symbols"]+list(mapping.values()))
    reps = {f["id"]:f["representations"] for f in doc["fields"]}
    for k, group in groups.items():
        g = sp.Symbol(mapping[k],real=True)
        if ns:
            for triplets in c["scalar_generators"][k]:
                if not triplets:
                    continue
                T = sp.SparseMatrix(ns,ns,{(i,j):_parse(v,[]) for i,j,v in triplets})
                if T.T != -T:
                    raise ValueError("Expected antisymmetric real generators.")
                Cs += g**2*(T.T*T)
                columns.append(g*T*sp.Matrix(q))
        for i,f in enumerate(fermions):
            r = reps[f][k]
            if group["kind"]=="lie":
                C = quadratic_casimir(LieGroup(group["family"],group["rank"]),r)
            else:
                C = Fraction(r)**2
            Cf[i,i] += g**2*sp.Rational(C)
    vector = sp.S.Zero
    if columns:
        Z = sp.Matrix.hstack(*columns)
        vector = sp.Rational(3,2)*_trace2(Z*Z.T)
    return Cs,Cf,vector,result["beta"]


def _one_loop(V, M, q, Cs, Cf, vector):
    ns, nf = len(q), M.rows
    Y = [M.diff(x) for x in q]
    gamma = sp.zeros(ns)
    dM = -3*(Cf*M+M*Cf)
    dV = vector
    if nf:
        h = M.H*M
        dV -= _trace2(h)
        P = sp.zeros(nf)
        sparse = [a.todok() for a in Y]
        for i,a in enumerate(Y):
            if not sparse[i]:
                continue
            P += a.H*a
            dM += 2*a*M.H*a
            for j in range(i,ns):
                overlap = sum(sp.conjugate(x)*sparse[j].get(key,0) for key,x in sparse[i].items())
                gamma[i,j] = gamma[j,i] = sp.expand(sp.re(overlap))
        dM += (P.T*M+M*P)/2
    if ns:
        fields = sp.Matrix(q)
        dV += _trace2(sp.hessian(V,q))/2
        dV += sp.Matrix([V.diff(x) for x in q]).dot((gamma-3*Cs)*fields)
        if nf:
            for a,v in zip(Y,gamma*fields):
                dM += v*a
    return dV,dM


def _rows(V,M,q):
    rows = {("V",*powers):c for powers,c in _poly(V,q,4).items() if any(powers)}
    for (i,j),v in sorted(M.todok().items()):
        if i<=j:
            for e,x in _poly(v,q,1).items():
                for part,f in (("Re",sp.re),("Im",sp.im)):
                    value = sp.expand(f(x))
                    if value:
                        rows[("M."+part,i,j,*e)] = value
    return rows


def _project(tree, correction, p, report):
    keys = sorted(set(tree)|set(correction))
    if len(keys)>8000:
        raise ResourceLimit("Projection exceeds 8000 component equations.")
    A = sp.zeros(len(keys),len(p))
    b = sp.zeros(len(keys),1)
    for i,key in enumerate(keys):
        coeff = tree.get(key,sp.S.Zero)
        for j,t in enumerate(p):
            deriv = coeff.diff(t)
            if deriv.free_symbols:
                raise ValueError("Tree coefficients must be affine in the parameter coordinates.")
            A[i,j] = deriv
        b[i] = correction.get(key,sp.S.Zero)
    pivots = list(A.T.rref()[1])
    info = dict(equations=len(keys),parameters=len(p),rank=len(pivots),residuals=[])
    report["projection"] = info
    if len(pivots)!=len(p):
        report["diagnostics"].append("Rank-deficient parameter basis. Remove unused or redundant parameters.")
        return None
    x = (A.extract(pivots,range(len(p))).inv()*b.extract(pivots,[0])
         if p else sp.zeros(0,1))
    num = 0
    for key,res in zip(keys, b-A*x):
        value = sp.expand(res)
        if value != 0:
            num += 1
            if num<=32:
                info["residuals"].append({"component":list(key),"unmatched":str(value)})
    info["unmatched"] = num
    if num:
        report["diagnostics"].append("The tree basis is not closed at one loop. First 32 residuals shown.")
        return None
    return {str(t):str(sp.expand(v)) for t,v in zip(p,x)}


def generate_matter(config=None, *, action=None):
    """Generate a closed flow or a diagnostic with explicit missing directions."""
    config = {} if config is None else config
    identity = {}
    report = dict(task="matter",version=__version__,status="partial",complete=False,diagnostics=[],flow=None,
                  normalization=NORMALIZATION,loop_order=1,scheme="MS-bar, Landau scalar background")
    if action is not None:
        check_keys(config,{"couplings"},"Exported action options")
        model,c = read_component_action(action)
        identity.update(model_id=model.model_id,family_id=action["family_id"])
        report.update(**identity,action_id=action["action_id"],structured_input=model.to_document())
    else:
        model = None
        c = config
        check_keys(config,{"fields","real_symbols","potential","weyl_mass"},"Ungauged action")
    q = list(flavour_symbols(c["fields"]).values())
    p = list(flavour_symbols(c["real_symbols"]).values())
    flavour_symbols(c["fields"]+c["real_symbols"])
    report["fields"] = c["fields"]
    try:
        if len(q)>16 or len(p)>64:
            raise ResourceLimit("Use at most 16 real scalar coordinates and 64 matter parameters.")
        V,M,fermions = _tree(c,q,p,action is not None)
        report["active_weyl_indices"] = len(fermions)
        Cs,Cf,vector,beta = _gauge(model,config,c,q,fermions)
        dV,dM = _one_loop(V,M,q,Cs,Cf,vector)
        report["vacuum_energy_derivative"] = str(sp.expand(dV.subs({v:0 for v in q})))
        matter = _project(_rows(V,M,q),_rows(dV,dM,q),p,report)
        if matter is None:
            return report
        equations = {**matter, **beta}
        if not equations:
            raise ValueError("No running coordinates.")
        symbols = list(flavour_symbols(list(equations)).values())
        for expr in equations.values():
            try:
                polynomial_expression(expr, symbols, max_degree=6, expanded=True)
            except ValueError as exc:
                raise ResourceLimit("Generated expression exceeds the portable parser limits.") from exc
        flow = dict(real_symbols=list(equations),beta=equations,loop_order=1,
                    normalization=NORMALIZATION,**identity)
        report.update(**flow,flow=flow,system_id=system_id(flow),status="complete",complete=True)
    except ResourceLimit as exc:
        report["diagnostics"].append(str(exc))
    return report
