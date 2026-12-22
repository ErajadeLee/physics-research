# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact simple-Lie-algebra representations in UVBuilder's Dynkin conventions.

The Cartan convention is C[i,j] = 2 (alpha_i, alpha_j)/(alpha_j, alpha_j).
Roots use simple-root coordinates and weights use Dynkin coordinates.
"""

from __future__ import annotations

from collections import defaultdict, deque
from dataclasses import dataclass
from fractions import Fraction
from functools import cached_property
from math import lcm
from typing import Iterable


class ResourceLimit(RuntimeError):
    """A requested exact computation exceeded an explicit, configurable budget."""


def _validate_algebra(family: str, rank: int) -> None:
    if not isinstance(family, str) or type(rank) is not int:
        raise ValueError("A simple algebra needs a family string and an integer rank.")
    family = family.upper()
    allowed = (
        (family == "A" and rank >= 1)
        or (family in ("B", "C") and rank >= 2)
        or (family == "D" and rank >= 4)
        or (family == "E" and rank in (6, 7, 8))
        or (family == "F" and rank == 4)
        or (family == "G" and rank == 2)
    )
    if not allowed:
        raise ValueError(f"Unsupported simple Lie algebra {family}{rank}.")


def cartan(family: str, rank: int) -> tuple[tuple[int, ...], ...]:
    """Construct a Cartan matrix with the node order used by local UVBuilder."""
    _validate_algebra(family, rank)
    family = family.upper()
    result = [[2 if i == j else 0 for j in range(rank)] for i in range(rank)]
    if family in ("A", "B", "C", "F"):
        for i in range(rank - 1):
            result[i][i + 1] = -1
            result[i + 1][i] = -1
        if family == "B":
            result[rank - 2][rank - 1] = -2
        elif family == "C":
            result[rank - 1][rank - 2] = -2
        elif family == "F":
            result[1][2] = -2
    elif family in ("D", "E"):
        edges = [(i, i + 1) for i in range(rank - 2)]
        edges.append((rank - 3 if family == "D" else 2, rank - 1))
        for i, j in edges:
            result[i][j] = result[j][i] = -1
    else:
        result = [[2, -3], [-1, 2]]
    return tuple(tuple(row) for row in result)


def _inverse(matrix: tuple[tuple[int, ...], ...]) -> tuple[tuple[Fraction, ...], ...]:
    size = len(matrix)
    augmented = [
        [Fraction(value) for value in row]
        + [Fraction(i == j) for j in range(size)]
        for i, row in enumerate(matrix)
    ]
    for column in range(size):
        pivot = next((i for i in range(column, size) if augmented[i][column]), None)
        if pivot is None:
            raise ArithmeticError("The Cartan matrix is singular.")
        augmented[column], augmented[pivot] = augmented[pivot], augmented[column]
        scale = augmented[column][column]
        augmented[column] = [value / scale for value in augmented[column]]
        for row in range(size):
            if row == column or not augmented[row][column]:
                continue
            scale = augmented[row][column]
            augmented[row] = [
                value - scale * other
                for value, other in zip(augmented[row], augmented[column])
            ]
    return tuple(tuple(row[size:]) for row in augmented)


def _native():
    """Load the optional native adapter only when a computation needs it."""
    try:
        from . import native
    except (ImportError, OSError):
        return None
    return native


@dataclass(frozen=True)
class LieGroup:
    """A supported simple algebra, exact arithmetic, and an optional C backend.

    max_roots limits the complete root system, including both signs.
    Weight and tensor-product methods return dictionaries keyed by Dynkin tuples.
    """

    family: str
    rank: int
    max_roots: int = 100000

    def __post_init__(self):
        if not isinstance(self.family, str):
            raise ValueError("The Lie family must be a string.")
        object.__setattr__(self, "family", self.family.upper())
        _validate_algebra(self.family, self.rank)
        if type(self.max_roots) is not int or self.max_roots < 1:
            raise ValueError("max_roots must be a positive integer.")
        if 2 * self.positive_root_count > self.max_roots:
            raise ResourceLimit(
                f"{self.family}{self.rank} has {2 * self.positive_root_count} roots, "
                f"exceeding max_roots={self.max_roots}."
            )

    @cached_property
    def cartan(self) -> tuple[tuple[int, ...], ...]:
        return cartan(self.family, self.rank)

    @property
    def positive_root_count(self) -> int:
        if self.family == "A":
            return self.rank * (self.rank + 1) // 2
        if self.family in ("B", "C"):
            return self.rank * self.rank
        if self.family == "D":
            return self.rank * (self.rank - 1)
        if self.family == "E":
            return {6: 36, 7: 63, 8: 120}[self.rank]
        return 24 if self.family == "F" else 6

    @cached_property
    def d_scaled(self) -> tuple[int, ...]:
        """A common-denominator integer multiple of UVBuilder's root-length D."""
        if self.family == "B":
            return (2,) * (self.rank - 1) + (1,)
        if self.family == "C":
            return (1,) * (self.rank - 1) + (2,)
        if self.family == "F":
            return (2, 2, 1, 1)
        if self.family == "G":
            return (3, 1)
        return (1,) * self.rank

    @cached_property
    def positive_roots(self) -> tuple[tuple[int, ...], ...]:
        adapter = _native()
        root_function = getattr(adapter, "root_system", None)
        roots = root_function(self.cartan, capacity=2 * self.positive_root_count) if root_function is not None else None
        if roots is None:
            seeds = [
                tuple(sign if coordinate == i else 0 for coordinate in range(self.rank))
                for sign in (1, -1) for i in range(self.rank)
            ]
            known = set(seeds)
            pending = deque(seeds)
            while pending:
                root = pending.popleft()
                pairings = [
                    sum(root[row] * self.cartan[row][column] for row in range(self.rank))
                    for column in range(self.rank)
                ]
                for i, pairing in enumerate(pairings):
                    reflected = list(root)
                    reflected[i] -= pairing
                    image = tuple(reflected)
                    if image not in known:
                        if len(known) >= self.max_roots:
                            raise ResourceLimit(f"Root closure exceeded max_roots={self.max_roots}.")
                        known.add(image)
                        pending.append(image)
            roots = known
        roots = [tuple(root) for root in roots]
        if any(len(root) != self.rank or any(type(value) is not int for value in root) for root in roots):
            raise ArithmeticError("A root backend returned malformed root coordinates.")
        positive = {
            root for root in roots
            if all(value >= 0 for value in root) and any(root)
        }
        if len(positive) != self.positive_root_count:
            raise ArithmeticError(
                f"Expected {self.positive_root_count} positive roots for "
                f"{self.family}{self.rank}, obtained {len(positive)}."
            )
        return tuple(sorted(positive, key=lambda root: (sum(root), root)))

    def _labels(self, labels: Iterable[int]) -> tuple[int, ...]:
        try:
            value = tuple(labels)
        except TypeError as error:
            raise ValueError("Dynkin labels must be an iterable of nonnegative integers.") from error
        if len(value) != self.rank or any(type(entry) is not int or entry < 0 for entry in value):
            raise ValueError(f"Expected {self.rank} nonnegative integer Dynkin labels.")
        return value

    def dimension(self, labels: Iterable[int]) -> int:
        labels = self._labels(labels)
        adapter = _native()
        dimension_function = getattr(adapter, "weyl_dimension", None)
        if dimension_function is not None:
            answer = dimension_function(labels, self.positive_roots, self.d_scaled)
            if answer is not None:
                if type(answer) is not int or answer < 1:
                    raise ArithmeticError("A native Weyl dimension must be a positive integer.")
                return answer
        answer = Fraction(1)
        for root in self.positive_roots:
            denominator = sum(length * entry for length, entry in zip(self.d_scaled, root))
            numerator = sum(
                (label + 1) * length * entry
                for label, length, entry in zip(labels, self.d_scaled, root)
            )
            answer *= Fraction(numerator, denominator)
        if answer.denominator != 1 or answer.numerator < 1:
            raise ArithmeticError(f"The Weyl formula returned the invalid dimension {answer}.")
        return answer.numerator

    @cached_property
    def _metric(self) -> tuple[tuple[tuple[int, ...], ...], int]:
        inverse = _inverse(self.cartan)
        metric = tuple(
            tuple(inverse[i][j] * self.d_scaled[j] for j in range(self.rank))
            for i in range(self.rank)
        )
        denominator = lcm(*(entry.denominator for row in metric for entry in row))
        integer = tuple(tuple(int(entry * denominator) for entry in row) for row in metric)
        if any(integer[i][j] != integer[j][i] for i in range(self.rank) for j in range(self.rank)):
            raise ArithmeticError("The Dynkin weight metric is not symmetric.")
        return integer, denominator

    def _norm(self, weight: tuple[int, ...]) -> int:
        matrix, _ = self._metric
        return sum(
            weight[i] * matrix[i][j] * weight[j]
            for i in range(self.rank) for j in range(self.rank)
        )

    def weights(self, labels: Iterable[int], max_weights: int = 20000) -> dict[tuple[int, ...], int]:
        """Compute exact Freudenthal multiplicities in breadth-first lowering order."""
        highest = self._labels(labels)
        if type(max_weights) is not int or max_weights < 1:
            raise ValueError("max_weights must be a positive integer.")
        multiplicities = {highest: 1}
        pending = deque()
        queued = {highest}
        highest_norm = self._norm(tuple(value + 1 for value in highest))
        _, metric_denominator = self._metric
        roots = [
            (
                root,
                tuple(
                    sum(root[row] * self.cartan[row][column] for row in range(self.rank))
                    for column in range(self.rank)
                ),
                sum(root),
            )
            for root in self.positive_roots
        ]

        def enqueue_children(weight, depth):
            for simple_root in self.cartan:
                candidate = tuple(value - shift for value, shift in zip(weight, simple_root))
                if candidate not in queued:
                    queued.add(candidate)
                    pending.append((candidate, depth + 1))

        enqueue_children(highest, 0)
        while pending:
            weight, depth = pending.popleft()
            denominator = highest_norm - self._norm(tuple(value + 1 for value in weight))
            if denominator <= 0:
                continue
            numerator = 0
            for root, root_dynkin, height in roots:
                for step in range(1, depth // height + 1):
                    upper = tuple(value + step * shift for value, shift in zip(weight, root_dynkin))
                    multiplicity = multiplicities.get(upper, 0)
                    if multiplicity:
                        inner = sum(
                            entry * length * coefficient
                            for entry, length, coefficient in zip(upper, self.d_scaled, root)
                        )
                        numerator += 2 * metric_denominator * inner * multiplicity
            if not numerator:
                continue
            multiplicity, remainder = divmod(numerator, denominator)
            if remainder or multiplicity < 0:
                raise ArithmeticError("Freudenthal recurrence produced a non-integral or negative multiplicity.")
            if multiplicity:
                if len(multiplicities) >= max_weights:
                    raise ResourceLimit(
                        f"Weight enumeration for {self.family}{self.rank} {highest} "
                        f"exceeded max_weights={max_weights}."
                    )
                multiplicities[weight] = multiplicity
                enqueue_children(weight, depth)
        if sum(multiplicities.values()) != self.dimension(highest):
            raise ArithmeticError("Weight multiplicities do not sum to the Weyl dimension.")
        return multiplicities

    def tensor_product(
        self, left: Iterable[int], right: Iterable[int], max_weights: int = 20000
    ) -> dict[tuple[int, ...], int]:
        """Decompose a tensor product by exact Klimyk reflections."""
        left, right = self._labels(left), self._labels(right)
        left_dimension, right_dimension = self.dimension(left), self.dimension(right)
        if left_dimension < right_dimension:
            left, right = right, left
        result = defaultdict(int)
        for weight, multiplicity in self.weights(right, max_weights=max_weights).items():
            candidate = [value + shift + 1 for value, shift in zip(left, weight)]
            sign = 1
            while True:
                if any(value == 0 for value in candidate):
                    break
                negative = next((i for i, value in enumerate(candidate) if value < 0), None)
                if negative is None:
                    highest = tuple(value - 1 for value in candidate)
                    result[highest] += sign * multiplicity
                    break
                pairing = candidate[negative]
                candidate = [
                    value - pairing * shift
                    for value, shift in zip(candidate, self.cartan[negative])
                ]
                sign = -sign
        answer = {highest: multiplicity for highest, multiplicity in sorted(result.items()) if multiplicity}
        if any(multiplicity < 0 for multiplicity in answer.values()):
            raise ArithmeticError("Klimyk decomposition produced negative final multiplicities.")
        if sum(self.dimension(highest) * multiplicity for highest, multiplicity in answer.items()) != (
            left_dimension * right_dimension
        ):
            raise ArithmeticError("Tensor-product dimensions do not match the input dimensions.")
        return answer

    def conjugate(self, labels: Iterable[int]) -> tuple[int, ...]:
        labels = self._labels(labels)
        if self.family == "A":
            return labels[::-1]
        if self.family == "D" and self.rank % 2:
            return labels[:-2] + (labels[-1], labels[-2])
        if self.family == "E" and self.rank == 6:
            return (labels[4], labels[3], labels[2], labels[1], labels[0], labels[5])
        return labels
