# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Nonnegative integer degree minimization with equality and cyclic rows."""

from collections import deque
from math import gcd

from .discrete_stabilizer import _smith_kernel
from .lie import ResourceLimit


# Hard memory guards are independent of the caller's operation budget.
_MAX_INPUT = 250_000
_MAX_CELLS = 1_000_000
_MAX_BITS = 512


def _shift(state, step, moduli, sign=1):
    return tuple((x + sign * y) % m if m else x + sign * y
                 for x, y, m in zip(state, step, moduli))


def _obstruction(target, steps, moduli, budget):
    """Any separating character kills every column, but not the target.

    The rows here generate the *column* lattice of the input, augmented with
    modulus directions. Smith right transformations give dual test vectors.
    Membership in that lattice alone never proves nonnegative feasibility.
    """
    for i, (t, m) in enumerate(zip(target, moduli)):
        divisor = m
        positive = negative = False
        for step in steps:
            divisor = gcd(divisor, step[i])
            positive |= step[i] > 0
            negative |= step[i] < 0
        if (t % divisor if divisor else t):
            return {"kind": "coordinate_gcd", "axis": i, "divisor": divisor}
        if not m and ((t > 0 and not negative) or (t < 0 and not positive)):
            return {"kind": "one_sided", "axis": i}

    if not budget:
        return None
    width = len(target)
    rows = list(steps)
    for i, m in enumerate(moduli):
        if m:
            row = [0] * width
            row[i] = m
            rows.append(row)
    try:
        diagonal, basis = _smith_kernel(rows, width, budget)
    except ResourceLimit:
        return None  # Optional pre-check. Bounded enumeration is independent.
    for i, direction in enumerate(basis):
        divisor = diagonal[i] if i < len(diagonal) else 0
        value = sum(x * y for x, y in zip(target, direction))
        if value % divisor if divisor else value:
            if max(divisor.bit_length(), *(x.bit_length() for x in direction)) > _MAX_BITS:
                continue
            return {"kind": "smith_character", "direction": list(direction),
                    "divisor": divisor}
    return None


def _all_minima(goal, table, columns, moduli, spend):
    """Walk backwards on shortest paths, choosing indices in sorted order."""
    counts = [0] * len(columns)
    # Frames are [residue, next column index]. No Python recursion limit.
    stack = [[goal, 0]]
    while stack:
        state, index = stack[-1]
        depth = table[state][0]
        if not depth:
            spend(len(columns) + 1)
            yield counts.copy()
        elif index < len(columns):
            stack[-1][1] += 1
            spend(len(moduli) + 1)
            previous = _shift(state, columns[index], moduli, -1)
            if previous in table and table[previous][0] == depth - 1:
                counts[index] += 1
                stack.append([previous, index])
            continue
        stack.pop()
        if stack:
            counts[stack[-1][1] - 1] -= 1


def minimum_degree(target, columns, moduli, *, max_degree=12, max_solutions=256,
                   max_operations=2_000_000):
    """Minimize sum(n) subject to target + sum(n_i columns[i]) = 0.

    A row with modulus zero is exact. A positive modulus imposes equality
    modulo that integer. Coordinates and exponents are integers, n_i >= 0.
    Repeated columns label distinct exponents. A search cutoff is never a
    proof of impossibility. Returned objects are JSON-compatible.
    """
    limits = {"max_degree": max_degree, "max_solutions": max_solutions,
              "max_operations": max_operations}
    for key, value in limits.items():
        minimum = 0 if key == "max_degree" else 1
        if type(value) is not int or value < minimum or value.bit_length() > _MAX_BITS:
            raise ValueError(f"{key} must be an integer >= {minimum} of at most {_MAX_BITS} bits.")
    if not all(isinstance(v, (list, tuple)) for v in (target, columns, moduli)):
        raise ValueError("Expected sequences of integer coordinates and a sequence of columns.")
    width, count = len(target), len(columns)
    if len(moduli) != width:
        raise ValueError("Provide exactly one modulus per target coordinate.")

    spent = smith_budget = 0
    table = {}
    degree = None
    solutions = []

    def report(status, kind, complete=False, **proof):
        return {"status": status, "minimum_degree": degree, "solutions": solutions,
                "solutions_complete": complete, "proof": {"kind": kind, **proof},
                "limits": limits, "operations_charged": spent,
                "smith_reserved": smith_budget, "states": len(table)}

    def spend(amount):
        nonlocal spent
        if spent + amount > max_operations:
            raise ResourceLimit("max_operations")
        spent += amount

    cells = width * (count + 2) + count
    if cells > _MAX_INPUT:
        return report("undetermined", "input_limit")
    for vector in (target, moduli, *columns):
        if (not isinstance(vector, (list, tuple)) or len(vector) != width
                or any(type(x) is not int for x in vector)):
            raise ValueError(f"Each vector must contain exactly {width} integer coordinates.")
        if any(x.bit_length() > _MAX_BITS for x in vector):
            return report("undetermined", "integer_limit")
    if any(m < 0 for m in moduli):
        raise ValueError("Moduli must be nonnegative.")

    try:
        spend(cells)
        zero = (0,) * width
        goal = _shift(zero, target, moduli, -1)
        if goal == zero:
            degree = 0
            solutions.append([0] * count)
            return report("found", "zero_target", True)
        columns = [_shift(zero, column, moduli) for column in columns]
        steps = {}
        for i, step in enumerate(columns):
            if step != zero:
                steps.setdefault(step, i)
        spend(width * len(steps))
        # The optional dense Smith reduction is restricted to small matrices.
        # Its existing API reports exhaustion but not an exact operation count,
        # so charge the entire reservation, including any unused part.
        if (2 <= width <= 8 and len(steps) <= 64
                and all(x.bit_length() <= 32 for v in (moduli, *steps) for x in v)):
            smith_budget = min((max_operations - spent) // 4,
                               32 * width * (width + len(steps)))
            spend(smith_budget)
        proof = _obstruction(target, steps, moduli, smith_budget)
        if proof:
            return report("impossible", complete=True, **proof)

        # One node per reachable residue suffices for distance. Retain a
        # predecessor so even a cutoff during output can return a witness.
        table[zero] = (0, None, None)
        pending = deque([zero])
        while pending and goal not in table:
            current = pending.popleft()
            depth = table[current][0] + 1
            if depth > max_degree:
                return report("undetermined", "max_degree", lower_bound=depth)
            for step, index in steps.items():
                spend(width + 1)
                following = _shift(current, step, moduli)
                if following in table:
                    continue
                if (len(table) + 1) * (width + 10) > _MAX_CELLS:
                    return report("undetermined", "state_limit", lower_bound=depth)
                table[following] = (depth, current, index)
                if following == goal:
                    break
                pending.append(following)
        if goal not in table:
            return report("impossible", "reachable_set_exhausted", True)
        degree = table[goal][0]
    except ResourceLimit:
        return report("undetermined", "max_operations")

    # Every prefix of a shortest solution is shortest for its own residue.
    # Recover all exponent vectors, now including duplicate column labels.
    cutoff = None
    try:
        for item in _all_minima(goal, table, columns, moduli, spend):
            if len(solutions) >= max_solutions:
                cutoff = "max_solutions"
                break
            if (len(solutions) + 1) * (count + 10) > _MAX_CELLS:
                cutoff = "output_limit"
                break
            solutions.append(item)
    except ResourceLimit:
        cutoff = "max_operations"
    if not solutions:
        witness = [0] * count
        state = goal
        while state != zero:
            _, state, index = table[state]
            witness[index] += 1
        solutions.append(witness)
    return report("found", "shortest_path", cutoff is None, cutoff=cutoff)
