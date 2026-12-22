# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Inhomogeneous rational phase equations on a compact torus, in turns."""
from fractions import Fraction
from math import gcd, lcm

from .lie import ResourceLimit
from .rephasing_lattice import solve_rephasings


def solve_phase_equations(rows, turns, dimension, *, max_operations=2_000_000):
    """Solve integer D theta = q modulo 1; return a tuple of Fractions or None.

    Inputs are plain integer rows and one exact rational per row (int,
    Fraction or fraction string). One turn means 2*pi. None is a certified
    inconsistency of these equations alone. The existing homogeneous
    rephasing engine supplies the Smith basis. Appending the column -d q,
    where d is the common denominator, homogenizes the system. We ask
    whether the last coordinate can equal 1/d in that torus kernel.
    """
    if type(dimension) is not int or dimension < 0:
        raise ValueError("dimension must be a nonnegative integer.")
    if type(max_operations) is not int or max_operations < 1:
        raise ValueError("max_operations must be positive.")
    if not isinstance(rows, (list, tuple)) or not isinstance(turns, (list, tuple)) or len(rows) != len(turns):
        raise ValueError("Provide equally many integer rows and rational turns.")
    size = dimension + 1
    if size * (size+len(rows)) > max_operations:
        raise ResourceLimit("Phase system exceeds max_operations.")
    rhs, d = [], 1
    for row, value in zip(rows, turns):
        if not isinstance(row, (list, tuple)) or len(row) != dimension or any(type(x) is not int for x in row):
            raise ValueError("Each phase row needs one integer per component.")
        if type(value) not in (int, str, Fraction):
            raise ValueError("The phase must be an exact rational number of turns.")
        try:
            q = Fraction(value) % 1
        except (ValueError, ZeroDivisionError) as exc:
            raise ValueError("Invalid number of turns.") from exc
        rhs.append(q)
        d = lcm(d, q.denominator)
        if d.bit_length() > max_operations:
            raise ResourceLimit("Phase denominator exceeds max_operations.")
    if d == 1:
        return (Fraction(0),)*dimension

    system = [[*row, -int(d*q)] for row, q in zip(rows, rhs)]
    kernel = solve_rephasings(system, size, max_operations=max_operations)
    for direction in kernel["continuous"]:
        if direction[-1]:
            candidate = tuple(Fraction(x, d*direction[-1]) % 1 for x in direction[:-1])
            break
    else:
        # The projection is now finite. In a common modulus M, maintain
        # a Bezout combination with last component gcd(M, a_1, ..., a_i).
        finite = kernel["finite"]
        modulus = lcm(d, *(item["denominator"] for item in finite))
        if modulus.bit_length() > max_operations:
            raise ResourceLimit("Projected phase denominator exceeds max_operations.")
        g, vector = modulus, [0]*dimension
        for item in finite:
            scale = modulus//item["denominator"]
            a = scale*item["charges"][-1]
            common = gcd(g, a)
            if common == g:
                continue
            y = pow(a//common, -1, g//common)
            x = (common-y*a)//g
            vector = [(x*v + y*scale*w) % modulus for v, w in zip(vector, item["charges"])]
            g = common
        if (modulus//d) % g:
            return None
        candidate = tuple(Fraction(v, d*g) % 1 for v in vector)
    if any((sum(a*x for a, x in zip(row, candidate))-q) % 1 for row, q in zip(rows, rhs)):
        raise ArithmeticError("Smith lift failed the original phase equations.")
    return candidate
