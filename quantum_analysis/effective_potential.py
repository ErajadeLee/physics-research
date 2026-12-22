# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""One-loop, fixed-background Coleman-Weinberg potential in MS-bar, Landau gauge."""
from __future__ import annotations

from copy import deepcopy
import math

from physics_core import source_digest
from physics_core.schema import check_keys
from . import __version__


_COEFFICIENTS = {"scalar": (1, 1.5), "vector": (1, 5/6), "fermion": (-1, 1.5)}
_MA = {"m1sq", "m2sq", "lambda1", "lambda2", "lambda3", "lambda4", "lambda5",
       "yt", "yN", "MN", "g_Y", "g_weak", "g_color"}


def _number(value, label):
    if type(value) not in (int, float):
        raise ValueError(f"{label} must be a real JSON number.")
    try:
        number = float(value)
    except OverflowError as exc:
        raise ValueError(f"{label} overflows double precision.") from exc
    if not math.isfinite(number):
        raise ValueError(f"{label} must be finite.")
    return number


def _pair(a, b, c):
    """Ascending eigenvalues of [[a,c],[c,b]] using a stable diagonal shift."""
    if not c:
        return min(a,b), max(a,b)
    d = abs(a/2-b/2)
    r = math.hypot(d,c)
    shift = abs(c)*((abs(c)/r)/(1+d/r))
    return min(a,b)-shift, max(a,b)+shift


def _ma_point(p, background):
    check_keys(background, {"h", "eta", "eta_im"}, "Neutral doublet background")
    h = _number(background.get("h"), "h")
    er = _number(background.get("eta"), "eta")
    ei = _number(background.get("eta_im", 0), "eta_im")
    if er and ei and p["lambda5"]:
        raise ValueError("Use one neutral eta axis at a time for nonzero lambda5.")
    # eta -> i*eta' rephases yN and flips lambda5. Fermion singular values
    # depend on |yN|. For lambda5=0 the phase is immaterial.
    e = math.hypot(er,ei)
    l1,l2,l3,l4,l5 = (p[f"lambda{i}"] for i in range(1,6))
    if ei:
        l5 = -l5
    a,b = p["m1sq"],p["m2sq"]
    h2,e2 = h**2,e**2
    L = math.fsum((l3,l4,l5))
    S = math.fsum((l3,l4,-l5))
    tree = math.fsum((a*h2/2,b*e2/2,l1*h2*h2/8,l2*e2*e2/8,L*h2*e2/4))
    rows = []

    def add(name, kind, m2, dof):
        rows.append({"name":name, "kind":kind, "m2":m2, "multiplicity":dof})

    # Fluctuations relative to the possibly rephased neutral background.
    # Each eigenvalue in the charged block represents two real modes.
    for label, factor, cross, off, dof in (
            ("radial",3,L,L,1), ("phase",1,S,l5,1), ("charged",1,l3,(l4+l5)/2,2)):
        aa = math.fsum((a, factor*l1*h2/2, cross*e2/2))
        bb = math.fsum((b, factor*l2*e2/2, cross*h2/2))
        for index, m2 in enumerate(_pair(aa,bb,off*h*e)):
            add(f"{label}_{index}", "scalar", m2, dof)
    radius = (h2+e2)/4
    add("W","vector",p["g_weak"]**2*radius,6)
    add("Z","vector",(p["g_Y"]**2+p["g_weak"]**2)*radius,3)
    add("top","fermion",p["yt"]**2*h2/2,12)
    masses = _pair(0.0,p["MN"],p["yN"]*e/math.sqrt(2))
    for index, m2 in enumerate(sorted(m*m for m in masses)):
        add(f"neutral_fermion_{index}", "fermion",m2,2)
    return {"h":h,"eta":er,"eta_im":ei}, tree, rows


def _evaluate(mu, background, tree, spectrum):
    rows = []
    seen = set()
    tachyonic = []
    for row in spectrum:
        check_keys(row, {"name","kind","m2","multiplicity"}, "Spectrum entry")
        name = row.get("name")
        if not isinstance(name,str) or not name.strip() or len(name)>128 or name in seen:
            raise ValueError("Spectrum names must be distinct nonempty strings up to 128 characters.")
        seen.add(name)
        kind = row.get("kind")
        if not isinstance(kind,str) or kind not in _COEFFICIENTS:
            raise ValueError("kind must be scalar, vector or fermion.")
        n = row.get("multiplicity")
        if type(n) is not int or not 1<=n<=10**9:
            raise ValueError("multiplicity counts 1 to 10^9 positive physical degrees of freedom.")
        sign, c = _COEFFICIENTS[kind]
        m2 = _number(row.get("m2"), "m2")
        if m2 < 0:
            if kind != "scalar":
                raise ValueError("Only scalar curvatures may be negative in this convention.")
            tachyonic.append(name)
        # Principal log(m²+i0) for a negative curvature. Do not erase the
        # instability by replacing m² by |m²| throughout the report.
        log_ratio = math.log(abs(m2))-2*math.log(mu) if m2 else None
        weight = (sign*n/(64*math.pi**2))*m2*m2
        real = weight*(log_ratio-c) if m2 else 0.0
        imag = math.pi*weight if m2<0 else 0.0
        rows.append(dict(name=name,kind=kind,m2=m2,multiplicity=n,signed_dof=n*sign,
                         constant=c,log_ratio=log_ratio,loop_real=_number(real,"loop term"),
                         loop_imag=_number(imag,"imaginary loop term")))
    tree = _number(tree, "tree")
    contributions = [r["loop_real"] for r in rows]
    return {"background":background, "tree":tree, "spectrum":rows,
            "loop_real":math.fsum(contributions), "loop_imag":math.fsum(r["loop_imag"] for r in rows),
            "total_real":math.fsum([tree,*contributions]), "tachyonic":tachyonic,
            "status":"partial" if tachyonic else "complete"}


def _compare(points):
    # Subtract the paired spectra before summation to cancel common terms.
    result = []
    reference = points[0]
    for i,point in enumerate(points[1:],1):
        delta = math.fsum((point["tree"],-reference["tree"]))
        row = {"reference":0,"point":i,"delta_tree":delta,"delta_loop_real":None,
               "delta_total_real":None,"status":"tachyonic"}
        if not (reference["tachyonic"] or point["tachyonic"]):
            terms = [_number(b["loop_real"]-a["loop_real"], "mode difference")
                     for a,b in zip(reference["spectrum"],point["spectrum"])]
            row.update(status="evaluated",delta_loop_real=math.fsum(terms),
                       delta_total_real=math.fsum([delta,*terms]))
        result.append(row)
    return result


def analyze_cw(config):
    """Evaluate supplied spectra or the real, single-active-Yukawa Ma family.

    Input parameters, field values and mu must use consistent mass units.
    Both modes evaluate trial backgrounds at one common scale only.
    """
    check_keys(config, {"mu","tree","spectrum","parameters","backgrounds"}, "CW configuration")
    mu = _number(config.get("mu"),"mu")
    if mu<=0:
        raise ValueError("mu must be positive.")
    try:
        if "spectrum" in config:
            check_keys(config, {"mu","tree","spectrum"}, "Explicit spectrum")
            rows = config["spectrum"]
            if not isinstance(rows,list) or not 1<=len(rows)<=4096:
                raise ValueError("Supply 1 to 4096 modes in spectrum.")
            source = "explicit_spectrum"
            points = [_evaluate(mu,None,config.get("tree",0),rows)]
        else:
            check_keys(config, {"mu","parameters","backgrounds"}, "Ma backgrounds")
            parameters = config.get("parameters")
            check_keys(parameters,_MA,"Ma parameters")
            p = {key:_number(parameters.get(key),key) for key in sorted(_MA)}
            backgrounds = config.get("backgrounds")
            if not isinstance(backgrounds,list) or not 1<=len(backgrounds)<=256:
                raise ValueError("Supply 1 to 256 neutral backgrounds.")
            source = "ma_one"
            points = [_evaluate(mu,*_ma_point(p,b)) for b in backgrounds]
        comparison = _compare(points)
    except OverflowError as exc:
        raise ValueError("CW arithmetic exceeds double precision. Use consistent rescaled mass units.") from exc
    complete = not any(point["tachyonic"] for point in points)
    return {"task":"coleman-weinberg","version":__version__,"source":source,
            "mu":mu,"scheme":"MS-bar","gauge":"Landau","temperature":0,"loop_order":1,
            "configuration":deepcopy(config),"configuration_sha256":source_digest(config),
            "status":"complete" if complete else "partial","complete":complete,
            "points":points,"comparison":comparison,
            "diagnostics":[] if complete else [
                "Negative scalar curvature. Check the signed masses, including possible "
                "roundoff of Goldstone modes. Affected loop energy comparisons are withheld."],
            "scope":{"fixed_backgrounds":True,"global_minimum":"not_established",
                     "parity":"not_established","threshold_matching":False,
                     "thermal_history":"not_evaluated","rg_improvement":False}}


def cw_markdown(report):
    lines = ["# Zero-temperature Coleman–Weinberg potential", "",
             f"The calculation uses a fixed scale μ = {report['mu']:.10g}, Landau gauge and the MS-bar scheme.", "",
             "| Point | h | Re η | Im η | Tree potential | Re one-loop correction | Re total potential | Negative modes |",
             "| --- | --- | --- | --- | --- | --- | --- | --- |"]
    for i,p in enumerate(report["points"]):
        bg = p["background"] or {}
        xyz = [f"{bg[k]:.10g}" if k in bg else "—" for k in ("h","eta","eta_im")]
        lines.append(f"| {i} | {' | '.join(xyz)} | {p['tree']:.10g} | {p['loop_real']:.10g} "
                     f"| {p['total_real']:.10g} | {len(p['tachyonic'])} |")
    for row in report["comparison"]:
        value = row["delta_total_real"]
        if value is None:
            lines.extend(["", f"Negative curvature prevents comparing point {row['point']} with point 0."])
        else:
            lines.extend(["", f"The real part of the total potential at point {row['point']} "
                          f"minus that at point 0 is {value:.10g}."])
    lines.extend(["", "Only the supplied backgrounds were evaluated. The global minimum, discrete symmetry "
                  "and thermal history remain undetermined."])
    if not report["complete"]:
        lines.extend(["", "Negative scalar mass squared gives the logarithm an imaginary part. "
                      "Check the signed squared masses in the JSON report and possible rounding errors in near-zero modes."])
    return "\n".join(lines)+"\n"
