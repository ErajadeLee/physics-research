# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact finite-group characters and matrix representations without Wolfram."""

from __future__ import annotations

from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import permutations
import json
from math import factorial, gcd, lcm
import os
from pathlib import Path


def _trim(poly):
    values = [Fraction(value) for value in poly]
    while values and not values[-1]:
        values.pop()
    return values


def _divmod_poly(left, right):
    left = _trim(left)
    right = _trim(right)
    if not right:
        raise ZeroDivisionError("Polynomial division by zero.")
    quotient = [Fraction(0)] * max(0, len(left) - len(right) + 1)
    while len(left) >= len(right):
        index = len(left) - len(right)
        factor = left[-1] / right[-1]
        quotient[index] = factor
        for offset, value in enumerate(right):
            left[index + offset] -= factor * value
        left = _trim(left)
    return _trim(quotient), left


def _add_poly(left, right):
    out = [Fraction(0)] * max(len(left), len(right))
    for index, value in enumerate(left):
        out[index] += value
    for index, value in enumerate(right):
        out[index] += value
    return _trim(out)


def _mul_poly(left, right):
    if not left or not right:
        return []
    out = [Fraction(0)] * (len(left) + len(right) - 1)
    for i, a in enumerate(left):
        for j, b in enumerate(right):
            out[i + j] += a * b
    return _trim(out)


@lru_cache(maxsize=None)
def cyclotomic_polynomial(order):
    if type(order) is not int or order < 1:
        raise ValueError("A root of unity needs a positive integer order.")
    polynomial = [Fraction(-1)] + [Fraction(0)] * (order - 1) + [Fraction(1)]
    for divisor in range(1, order):
        if order % divisor == 0:
            polynomial, remainder = _divmod_poly(polynomial, cyclotomic_polynomial(divisor))
            if remainder:
                raise ArithmeticError("Cyclotomic polynomial division was not exact.")
    return tuple(polynomial)


class Cyclotomic:
    """An exact element of Q[zeta_order], in its cyclotomic polynomial basis."""

    __slots__ = ("order", "coefficients")

    def __init__(self, order, coefficients=()):
        modulus = cyclotomic_polynomial(order)
        reduced = _trim(coefficients)
        if len(reduced) >= len(modulus):
            _, reduced = _divmod_poly(reduced, modulus)
        self.order = order
        self.coefficients = tuple(reduced)

    @classmethod
    def _reduced(cls, order, coefficients):
        """Construct an already reduced exact polynomial without division."""
        values = list(coefficients)
        while values and not values[-1]:
            values.pop()
        result = object.__new__(cls)
        result.order, result.coefficients = order, tuple(values)
        return result

    @classmethod
    def scalar(cls, order, value):
        if isinstance(value, cls):
            if value.order != order:
                raise ValueError("Different cyclotomic fields require an explicit embedding.")
            return value
        return cls(order, [Fraction(value)])

    @classmethod
    @lru_cache(maxsize=8192)
    def root(cls, order, exponent):
        if type(order) is not int or order < 1 or type(exponent) is not int:
            raise ValueError("A root of unity needs a positive order and an integer exponent.")
        exponent %= order
        return cls(order, [0] * exponent + [1])

    def embed(self, order):
        if order % self.order:
            raise ValueError("A cyclotomic embedding needs a multiple of the conductor.")
        if order == self.order:
            return self
        if len(self.coefficients) <= 1:
            return self._reduced(order, self.coefficients)
        result = self.scalar(order, 0)
        for exponent, coefficient in enumerate(self.coefficients):
            if coefficient:
                result += coefficient * self.root(order, exponent * (order // self.order))
        return result

    def _other(self, value):
        return self.scalar(self.order, value)

    def __add__(self, other):
        if isinstance(other, Cyclotomic) and other.order != self.order:
            conductor = lcm(self.order, other.order)
            return self.embed(conductor) + other.embed(conductor)
        other = self._other(other)
        if not self:
            return other
        if not other:
            return self
        left, right = self.coefficients, other.coefficients
        common = min(len(left), len(right))
        coefficients = [left[index] + right[index] for index in range(common)]
        coefficients.extend(left[common:] or right[common:])
        return self._reduced(self.order, coefficients)

    __radd__ = __add__

    def __neg__(self):
        return self._reduced(self.order, [-value for value in self.coefficients])

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, Cyclotomic) and other.order != self.order:
            conductor = lcm(self.order, other.order)
            return self.embed(conductor) * other.embed(conductor)
        other = self._other(other)
        if not self or not other:
            return self._reduced(self.order, ())
        if len(self.coefficients) == 1:
            scalar = self.coefficients[0]
            if scalar == 1:
                return other
            return self._reduced(self.order, [scalar*value for value in other.coefficients])
        if len(other.coefficients) == 1:
            scalar = other.coefficients[0]
            if scalar == 1:
                return self
            return self._reduced(self.order, [scalar*value for value in self.coefficients])
        return Cyclotomic(self.order, _mul_poly(self.coefficients, other.coefficients))

    __rmul__ = __mul__

    def inverse(self):
        if not self:
            raise ZeroDivisionError("Cannot invert zero.")
        if len(self.coefficients) == 1:
            return self._reduced(self.order, (1/self.coefficients[0],))
        old_remainder = list(cyclotomic_polynomial(self.order))
        remainder = list(self.coefficients)
        old_coefficient, coefficient = [], [Fraction(1)]
        while remainder:
            quotient, next_remainder = _divmod_poly(old_remainder, remainder)
            next_coefficient = _add_poly(
                old_coefficient, [-value for value in _mul_poly(quotient, coefficient)]
            )
            old_remainder, remainder = remainder, next_remainder
            old_coefficient, coefficient = coefficient, next_coefficient
        if len(old_remainder) != 1:
            raise ArithmeticError("Cyclotomic inversion failed.")
        return Cyclotomic(self.order, [value / old_remainder[0] for value in old_coefficient])

    def __truediv__(self, other):
        if isinstance(other, Cyclotomic) and other.order != self.order:
            conductor = lcm(self.order, other.order)
            return self.embed(conductor) / other.embed(conductor)
        other = self._other(other)
        if len(other.coefficients) <= 1:
            divisor = other.as_rational()
            if not divisor:
                raise ZeroDivisionError("Cannot divide by zero.")
            return self._reduced(self.order, [value / divisor for value in self.coefficients])
        return self * other.inverse()

    def __rtruediv__(self, other):
        return self._other(other) / self

    def __pow__(self, power):
        if type(power) is not int:
            return NotImplemented
        if power < 0:
            return self.inverse() ** (-power)
        result = self.scalar(self.order, 1)
        base = self
        while power:
            if power & 1:
                result *= base
            base *= base
            power //= 2
        return result

    def conjugate(self):
        if len(self.coefficients) <= 1:
            return self
        return _conjugate_coefficients(self.order, self.coefficients)

    def as_rational(self):
        if len(self.coefficients) > 1:
            raise ValueError("The algebraic number is not rational.")
        return self.coefficients[0] if self.coefficients else Fraction(0)

    def as_integer(self):
        value = self.as_rational()
        if value.denominator != 1:
            raise ArithmeticError("The representation multiplicity is not an integer.")
        return value.numerator

    def to_json(self):
        if len(self.coefficients) <= 1:
            value = self.as_rational()
            return value.numerator if value.denominator == 1 else str(value)
        return {"cyclotomic_order": self.order, "coefficients": [str(c) for c in self.coefficients]}

    def __bool__(self):
        return bool(self.coefficients)

    def __eq__(self, other):
        if isinstance(other, Cyclotomic):
            if self.order != other.order:
                conductor = lcm(self.order, other.order)
                return self.embed(conductor).coefficients == other.embed(conductor).coefficients
            return self.coefficients == other.coefficients
        try:
            return self == self._other(other)
        except (TypeError, ValueError):
            return False

    def __hash__(self):
        if len(self.coefficients) <= 1:
            return hash(self.as_rational())
        # Equal algebraic numbers can have different cyclotomic conductors.
        # A conductor-independent hash preserves equality's dictionary contract.
        return hash("nonrational Cyclotomic")

    def __repr__(self):
        return f"Cyclotomic({self.order}, {self.coefficients!r})"


@lru_cache(maxsize=8192)
def _conjugate_coefficients(order, coefficients):
    # Internal caches use canonical polynomial tuples. Public Cyclotomic hashes
    # must remain conductor independent, which is unsuitable for large caches.
    result = Cyclotomic.scalar(order, 0)
    for exponent, coefficient in enumerate(coefficients):
        if coefficient:
            result += coefficient * Cyclotomic.root(order, -exponent)
    return result


CATALOG_SHA256 = "5c0bed2d82391d6fcbe4708dad4de36d36bbd4ec2713f93ccc742434a8c95056"
BUNDLED_CATALOG = Path(__file__).with_name("data") / "BundledFiniteGroups.json"


def _reference_key():
    """Invalidate cached groups if the configured catalog changes."""
    source = os.environ.get("PHYSICS_FINITE_GROUPS")
    try:
        file = Path(source).expanduser().resolve() if source else BUNDLED_CATALOG
        stat = file.stat()
    except (OSError, RuntimeError) as exc:
        if source:
            raise ValueError("Cannot access PHYSICS_FINITE_GROUPS. Check the path or unset it.") from exc
        raise ValueError("Cannot access the bundled UVBuilder catalog. Reinstall Physics Research.") from exc
    return file, stat.st_size, stat.st_mtime_ns, stat.st_ctime_ns


def _catalog(data_path):
    # Explicit per-model files may use a different selection or ordering.
    if data_path is not None:
        return _catalog_content(Path(data_path).read_bytes())
    file = _reference_key()[0]
    label = "PHYSICS_FINITE_GROUPS" if os.environ.get("PHYSICS_FINITE_GROUPS") else "Bundled UVBuilder catalog"
    try:
        payload = file.read_bytes()
    except OSError as exc:
        raise ValueError(f"Cannot read {label}. See physics_core/data/PROVENANCE.md.") from exc
    if sha256(payload).hexdigest() != CATALOG_SHA256:
        raise ValueError(f"{label} SHA-256 mismatch. See physics_core/data/PROVENANCE.md "
                         "for the required snapshot or use an explicit data_file for a custom catalog.")
    return _catalog_content(payload)


@lru_cache(maxsize=4)
def _catalog_content(payload):
    document = json.loads(payload)
    if document.get("Format") != "UVBuilderFiniteGroupBundle-v1":
        raise ValueError("Unsupported finite-group data format.")
    return {(record["Order"], record["ID"]): record for record in document["Groups"]}


def finite_group_catalog(data_path=None):
    records = _catalog(data_path)
    return [
        {"order": order, "catalog_id": identifier, "name": record["Name"],
         "abelian": record["Abelian"], "has_matrices": bool(record["Matrices"])}
        for (order, identifier), record in sorted(records.items())
    ]


def _sparse_cyclotomic_order(value):
    return (
        isinstance(value, list) and len(value) == 2 and type(value[0]) is int
        and value[0] > 0 and isinstance(value[1], list)
        and all(isinstance(pair, list) and len(pair) == 2 and type(pair[0]) is int
                and isinstance(pair[1], (int, str)) for pair in value[1])
    )


def _decode(value, conductor):
    if isinstance(value, (int, str)):
        return Cyclotomic.scalar(conductor, Fraction(value))
    if not _sparse_cyclotomic_order(value):
        raise ValueError("Malformed exact cyclotomic entry.")
    order, pairs = value
    if conductor % order:
        raise ValueError("The chosen cyclotomic field does not contain this root.")
    result = Cyclotomic.scalar(conductor, 0)
    for exponent, coefficient in pairs:
        result += Fraction(coefficient) * Cyclotomic.root(conductor, exponent * (conductor // order))
    return result


def _matrix_conductor(value, conductor):
    if _sparse_cyclotomic_order(value):
        return lcm(conductor, value[0])
    if isinstance(value, list):
        for item in value:
            conductor = _matrix_conductor(item, conductor)
    return conductor


class FiniteGroup:
    """A finite group pinned to the catalogue's 1-based character-table labels."""

    def __init__(self, order, catalog_id, data_path=None):
        if type(order) is not int or type(catalog_id) is not int or min(order, catalog_id) < 1:
            raise ValueError("Finite groups need positive integer order and catalogue ID.")
        try:
            self.record = _catalog(data_path)[(order, catalog_id)]
        except KeyError as error:
            raise ValueError(f"FiniteGroup({order}, {catalog_id}) has no supplied data.") from error
        self.order, self.catalog_id = order, catalog_id
        raw = self.record["Characters"]
        if len(raw) != 11 or raw[:2] != [order, catalog_id]:
            raise ValueError("Invalid finite-group character record.")
        self.class_sizes, self.class_orders, self.exponent = raw[2:5]
        self.conjugates, self.indicators = tuple(raw[6]), tuple(raw[7])
        self.power_maps = tuple(tuple(index - 1 for index in mapping) for mapping in raw[8])
        self.characters = tuple(tuple(_decode(value, self.exponent) for value in row) for row in raw[5])
        self.identity_class = self.class_orders.index(1)
        self.dimensions = tuple(row[self.identity_class].as_integer() for row in self.characters)
        self.trivial_irrep = next(index + 1 for index, row in enumerate(self.characters) if all(x == 1 for x in row))
        self._fusion = {}
        self._row_index = {
            tuple(value.coefficients for value in row): index + 1
            for index, row in enumerate(self.characters)
        }
        self.validate()

    def validate_irrep(self, irrep):
        if type(irrep) is not int or not 1 <= irrep <= len(self.characters):
            raise ValueError(f"Invalid irrep {irrep!r} for finite group ({self.order},{self.catalog_id}).")
        return irrep

    def validate(self, full=False):
        count = len(self.characters)
        if sum(self.class_sizes) != self.order or sum(d*d for d in self.dimensions) != self.order:
            raise ArithmeticError("Finite-group dimension or class-size identity failed.")
        if any(len(row) != count for row in self.characters):
            raise ValueError("The finite-group character table is not square.")
        if len(self.class_sizes) != count or len(self.class_orders) != count:
            raise ValueError("Finite-group conjugacy classes do not match the table.")
        if len(self.conjugates) != count or len(self.indicators) != count:
            raise ValueError("Invalid finite-group dual or reality data.")
        if len(self.power_maps) != 4 or any(len(row) != count for row in self.power_maps):
            raise ValueError("Power maps are required through fourth powers.")
        if any(index < 0 or index >= count for row in self.power_maps for index in row):
            raise ValueError("A finite-group power map names an invalid class.")
        for index, dual in enumerate(self.conjugates):
            self.validate_irrep(dual)
            if tuple(x.conjugate() for x in self.characters[index]) != self.characters[dual - 1]:
                raise ArithmeticError("Finite-group conjugation data are inconsistent.")
        if full:
            for left, row in enumerate(self.characters):
                for right, other in enumerate(self.characters):
                    total = sum(size*a*b.conjugate() for size, a, b in zip(self.class_sizes, row, other))
                    if total / self.order != int(left == right):
                        raise ArithmeticError("Finite-group character orthogonality failed.")
        return True

    def decompose_character(self, values, allow_virtual=False):
        values = tuple(values)
        if len(values) != len(self.class_sizes):
            raise ValueError("A character needs one value per conjugacy class.")
        # All table rows share the group's conductor. Use polynomial tuples
        # for this lookup instead of hashes that identify equal numbers across
        # different cyclotomic fields. Other input conductors use the exact
        # inner product below, which performs their necessary embeddings.
        direct = None
        if all(isinstance(value, Cyclotomic) and value.order == self.exponent for value in values):
            direct = self._row_index.get(tuple(value.coefficients for value in values))
        if direct is not None:
            return {direct: 1}
        result = {}
        for index, character in enumerate(self.characters, 1):
            value = sum(size*a*b.conjugate() for size, a, b in zip(self.class_sizes, values, character))
            multiplicity = (value / self.order).as_integer()
            if multiplicity < 0 and not allow_virtual:
                raise ArithmeticError("A representation has a negative multiplicity.")
            if multiplicity:
                result[index] = multiplicity
        return result

    def fusion(self, left, right):
        self.validate_irrep(left)
        self.validate_irrep(right)
        key = tuple(sorted((left, right)))
        if key not in self._fusion:
            values = tuple(a*b for a, b in zip(self.characters[left-1], self.characters[right-1]))
            self._fusion[key] = self.decompose_character(values)
        return dict(self._fusion[key])

    def tensor_product(self, irreps):
        result = {self.trivial_irrep: 1}
        for irrep in irreps:
            self.validate_irrep(irrep)
            combined = Counter()
            for current, multiplicity in result.items():
                for target, coefficient in self.fusion(current, irrep).items():
                    combined[target] += multiplicity * coefficient
            result = dict(combined)
        return result

    def invariant_cycle_trace(self, terms):
        """Trace of a slot permutation on the invariant subspace.

        Each pair is (irrep, cycle_length); Adams character evaluations use
        the exact catalogue power maps, available through cycle length four.
        """
        values = [Cyclotomic.scalar(self.exponent, 1) for _ in self.class_sizes]
        for irrep, length in terms:
            self.validate_irrep(irrep)
            if type(length) is not int or not 1 <= length <= len(self.power_maps):
                raise ValueError("Finite-group cycle traces support cycle lengths 1 through 4.")
            row = self.characters[irrep - 1]
            values = [old * row[index] for old, index in zip(values, self.power_maps[length - 1])]
        return (sum(size*value for size, value in zip(self.class_sizes, values)) / self.order).as_integer()

    def _complete_character_powers(self, irrep, degree):
        self.validate_irrep(irrep)
        if type(degree) is not int or not 0 <= degree <= 4:
            raise ValueError("Finite-group Schur powers support degrees zero through four.")
        powers = [[Cyclotomic.scalar(self.exponent, 1) for _ in self.class_sizes]]
        row = self.characters[irrep-1]
        for n in range(1, degree+1):
            out = [Cyclotomic.scalar(self.exponent, 0) for _ in self.class_sizes]
            for length in range(1, n+1):
                adams = [row[index] for index in self.power_maps[length-1]]
                out = [value + a*b for value, a, b in zip(out, adams, powers[n-length])]
            powers.append([value / n for value in out])
        return powers

    def schur_power(self, irrep, partition):
        partition = tuple(partition)
        if not partition or any(type(x) is not int or x < 1 for x in partition) or tuple(sorted(partition, reverse=True)) != partition:
            raise ValueError("Use a nonempty partition in decreasing order.")
        degree = sum(partition)
        complete = self._complete_character_powers(irrep, degree)
        width = len(partition)
        zero = [Cyclotomic.scalar(self.exponent, 0) for _ in self.class_sizes]
        character = list(zero)
        for permutation in permutations(range(width)):
            inversions = sum(permutation[i] > permutation[j] for i in range(width) for j in range(i+1, width))
            term = [Cyclotomic.scalar(self.exponent, (-1)**inversions) for _ in self.class_sizes]
            for i, j in enumerate(permutation):
                index = partition[i] - i + j
                factor = complete[index] if 0 <= index < len(complete) else zero
                term = [a*b for a, b in zip(term, factor)]
            character = [a+b for a, b in zip(character, term)]
        return self.decompose_character(character)

    def symmetric_power(self, irrep, degree):
        if degree == 0:
            self.validate_irrep(irrep)
            return {self.trivial_irrep: 1}
        return self.schur_power(irrep, (degree,))

    def exterior_power(self, irrep, degree):
        if degree == 0:
            self.validate_irrep(irrep)
            return {self.trivial_irrep: 1}
        return self.schur_power(irrep, (1,)*degree)

    def generator_matrices(self, irrep):
        self.validate_irrep(irrep)
        payload = self.record.get("Matrices")
        if not payload:
            raise ValueError("No explicit matrices were supplied for this finite group.")
        raw = payload[0][irrep-1]
        conductor = _matrix_conductor(raw, self.exponent)
        matrices = tuple(tuple(tuple(_decode(value, conductor) for value in row) for row in matrix) for matrix in raw)
        dimension = self.dimensions[irrep-1]
        if any(len(matrix) != dimension or any(len(row) != dimension for row in matrix) for matrix in matrices):
            raise ValueError("Finite-group matrix dimensions are inconsistent.")
        return matrices
