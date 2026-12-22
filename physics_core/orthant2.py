# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Closed-form constrained minimization for two nonnegative coordinates.

Use exact rational arithmetic for all sign and ordering tests. Input floats
are read from their shortest round-trip decimal representation.
"""
from fractions import Fraction
from math import isfinite
import re


def point_number(value):
    """Parse a finite decimal or rational without evaluating expressions."""
    if isinstance(value, Fraction):
        result = value
    elif type(value) in (int, float, str):
        token = str(value).strip()
        if len(token) > 100 or not re.fullmatch(
                r"[+-]?(?:\d+/\d+|(?:\d+(?:\.\d*)?|\.\d+)(?:[Ee][+-]?\d{1,3})?)", token):
            raise ValueError("Expected a finite real number, decimal or fraction.")
        try:
            result = Fraction(token)
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError("Invalid numerical input.") from exc
    else:
        raise ValueError("Expected a finite number.")
    if max(abs(result.numerator).bit_length(), result.denominator.bit_length()) > 4096:
        raise ValueError("Number exceeds the rational arithmetic budget.")
    return result


def finite_float(q):
    """Avoid nonfinite or silently underflowing entries in a JSON result."""
    try:
        x = float(q)
    except OverflowError as exc:
        raise ValueError("Numerical report exceeds floating point range.") from exc
    if not isfinite(x) or (q and not x):
        raise ValueError("Numerical report exceeds floating point range.")
    return x


def minimize_orthant2(a, b, u, v, k, *, tolerance=1e-10):
    """Minimize a*x+b*y+(u*x*x+v*y*y)/2+k*x*y on x,y >= 0.

    Prove escape when possible on a flat ray. Otherwise restrict the finite
    minimization to strictly copositive quadratic forms. Minima describe
    representatives, including the midpoint if a whole segment is optimal.
    """
    a,b,u,v,k,t = map(point_number,(a,b,u,v,k,tolerance))
    if not 0 <= t < 1:
        raise ValueError("Use 0 <= tolerance < 1.")
    det = u*v-k*k
    strict = u > 0 and v > 0 and (k >= 0 or det > 0)
    out = dict(status="partial",strict_bfb=strict,bounded_from_below=None,
               minimum=None,minima=[],diagnostics=[],continuum=False,runaway=None)
    notes = out["diagnostics"]
    scale = max(abs(u),abs(v),abs(k))
    if scale and min(abs(u),abs(v)) <= t*scale and u*v:
        notes.append("A diagonal quadratic coefficient is near zero.")
    if k < 0 and u > 0 and v > 0 and det and abs(det) <= t*max(u*v,k*k):
        notes.append("Close to the copositivity boundary.")
    if not strict:
        # In addition to the axes check a mixed ray minimizing the angular form.
        rays = [(1,0),(0,1)]
        if k < 0 and u >= 0 and v >= 0:
            if u > 0:
                rays.append((-k,u))
            elif v > 0:
                rays.append((v,-k))
            else:
                rays.append((1,1))
        for x,y in rays:
            quad = u*x*x + v*y*y + 2*k*x*y
            linear = a*x+b*y
            if quad < 0 or (quad == 0 and linear < 0):
                out.update(status="partial" if notes else "complete",
                           bounded_from_below=False,
                           runaway=dict(x=finite_float(x), y=finite_float(y),
                                        cause="quadratic" if quad < 0 else "linear"))
                notes.append("An explicit escaping ray has been identified.")
                return out
        notes.append("A flat direction lies outside the strict copositivity solver.")
        return out

    z = Fraction(0)
    points = [(z,z)]
    if a < 0:
        points.append((-a/u,z))
    if b < 0:
        points.append((z,-b/v))
    if det > 0:
        x = (b*k-a*v)/det
        y = (a*k-b*u)/det
        if x > 0 and y > 0:
            points.append((x,y))
    elif not det and a < 0 and b < 0 and b*u == a*k:
        # Positive rank-one matrix with the linear term in its range.
        points.append((-a/(2*u),-b/(2*v)))
        out["continuum"] = True

    # At each face stationary point the energy equals half the linear term.
    energies = [(a*x+b*y)/2 for x,y in points]
    best = min(energies)
    winners = [p for p,e in zip(points,energies) if e==best]
    if any(e!=best and abs(e-best) <= t*max(abs(e),abs(best)) for e in energies):
        notes.append("Competing stationary energies are within tolerance.")
    if any(x and y for x,y in winners) and det and abs(det) <= t*max(u*v,k*k):
        notes.append("Ill-conditioned interior stationary equations.")
    for x,y in winners:
        if (not y and b+k*x and abs(b+k*x) <= t*max(abs(b),abs(k*x))) or (
                not x and a+k*y and abs(a+k*y) <= t*max(abs(a),abs(k*y))):
            notes.append("A transverse derivative is within tolerance of zero.")
            break
    out.update(status="partial" if notes else "complete",bounded_from_below=True,
               minimum=finite_float(best),
               minima=[dict(x=finite_float(x),y=finite_float(y)) for x,y in winners])
    return out
