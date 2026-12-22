# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Global tree-level orbits for two equal-hypercharge Z2 doublets."""
from copy import deepcopy
from fractions import Fraction

from physics_core import source_digest
from physics_core.orthant2 import finite_float, minimize_orthant2, point_number
from physics_core.schema import check_keys
from . import __version__


PARAMETERS = ("m1sq","m2sq","lambda1","lambda2","lambda3","lambda4","lambda5")


def _orbit(x, y, phase, orientation, compensation=None, parity="preserved"):
    aligned = orientation in ("real","imaginary","any_phase")
    return dict(x=x,y=y,phase=phase,orientation=orientation,parity=parity,
                charge_breaking=phase=="mixed_charged",
                abs_Hdag_eta_sq=finite_float(Fraction(str(x))*Fraction(str(y))) if aligned else 0.0,
                gauge_compensation=compensation)


def analyze_inert_vacuum(config):
    """Analyze one fixed classical parameter point in the Ma convention.

    x = H†H, y = eta†eta, z = H†eta. Minimizing over |z|² <= xy and arg z
    gives k = lambda3 + min(0, lambda4 - abs(lambda5)). A Z2 transformation
    preserves the gauge orbit exactly when z = 0.
    """
    check_keys(config, set(PARAMETERS)|{"tolerance"}, "Inert doublet potential")
    missing = sorted(set(PARAMETERS)-config.keys())
    if missing:
        raise ValueError("Missing inert-doublet parameters: "+", ".join(missing))
    a,b,u,v,l3,l4,l5 = (point_number(config[key]) for key in PARAMETERS)
    tol = point_number(config.get("tolerance",1e-10))
    d = l4-abs(l5)
    k = l3+min(0,d)
    solution = minimize_orthant2(a,b,u,v,k,tolerance=tol)
    minima = []
    notes = solution["diagnostics"]
    report = dict(solution,task="inert-vacuum",version=__version__,
                  configuration=deepcopy(config),configuration_sha256=source_digest(config),
                  tolerance=finite_float(tol), effective_mixed_quartic=finite_float(k),
                  orientation_coefficient=finite_float(d), phase="undetermined",
                  parity="undetermined",minima=minima,inert=None,
                  scope="Tree potential at one point. Z2 is tested modulo electroweak gauge transformations.")
    if u > 0 and a < 0:
        x = -a/u
        report["inert"] = dict(x=finite_float(x), energy=finite_float(a*x/2),
                              charged_m2=finite_float(b+l3*x),
                              neutral_real_m2=finite_float(b+(l3+l4+l5)*x),
                              neutral_imag_m2=finite_float(b+(l3+l4-l5)*x))
    if solution["bounded_from_below"] is False:
        report["phase"] = "unbounded" if solution["status"]=="complete" else "undetermined"
        return report
    if not solution["minima"]:
        return report
    for m in solution["minima"]:
        x,y = m["x"],m["y"]
        if y==0:
            minima.append(_orbit(x,y,"inert" if x else "origin","none"))
        elif x==0:
            minima.append(_orbit(x,y,"eta_only","none","SU(2) center"))
        else:
            if d and abs(d) <= tol*max(abs(l4),abs(l5)):
                notes.append("Charged and neutral orientations are too close to distinguish.")
            if d>=0:
                minima.append(_orbit(x,y,"mixed_charged","orthogonal",
                                     "Electroweak reflection along eta"))
            if d<=0:
                basis = "real" if l5<0 else ("imaginary" if l5>0 else "any_phase")
                minima.append(_orbit(x,y,"mixed",basis,parity="broken"))
                if not l5 or not d:
                    report["continuum"] = True
            if not d:
                notes.append("An orientation continuum contains both parity classes.")
    if notes:
        report["status"] = "partial"
        if any(not d and m["phase"]=="mixed" for m in minima):
            report["phase"] = "degenerate"
        return report
    phases = {m["phase"] for m in minima}
    report["phase"] = next(iter(phases)) if len(phases)==1 else "degenerate"
    parities = {m["parity"] for m in minima}
    if len(parities)==1:
        report["parity"] = next(iter(parities))
    else:
        notes.append("Global minima with different parities coexist.")
        report["status"] = "partial"
    return report
