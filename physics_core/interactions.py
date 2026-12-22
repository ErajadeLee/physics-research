# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Derivative-free invariant counts with full field-slot Bose/Fermi statistics.

Cycle-index projection acts on Lorentz, internal and flavor indices together.
Counts are complex dimensions of invariant tensor spaces. Hermitian partner
records identify field monomials, while component-basis conjugation is separate.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import comb, factorial, lcm

from .finite import FiniteGroup
from .lie import LieGroup, ResourceLimit
from .schema import conjugate_representation, _finite_group


@lru_cache(maxsize=32)
def _lie_group(family, rank):
    return LieGroup(family, rank)


@lru_cache(maxsize=32)
def _weight_items(family, rank, labels, max_weights):
    return tuple(_lie_group(family, rank).weights(labels, max_weights=max_weights).items())


@lru_cache(maxsize=32)
def _height_coefficients(family, rank):
    group = _lie_group(family, rank)
    metric, denominator = group._metric
    coefficients = [
        sum(Fraction(metric[i][j], denominator * group.d_scaled[j]) for j in range(rank))
        for i in range(rank)
    ]
    scale = lcm(*(coefficient.denominator for coefficient in coefficients))
    return tuple(int(coefficient * scale) for coefficient in coefficients)


def _convolve(left, right, max_weights):
    result = defaultdict(int)
    for first, first_multiplicity in left.items():
        for second, second_multiplicity in right.items():
            weight = tuple(a + b for a, b in zip(first, second))
            result[weight] += first_multiplicity * second_multiplicity
            if len(result) > max_weights:
                raise ResourceLimit(
                    f"A product character exceeded max_weights={max_weights} distinct weights."
                )
    return {weight: value for weight, value in result.items() if value}


@lru_cache(maxsize=4096)
def _lie_cycle_trace(family, rank, terms, max_weights):
    """Integrate a product of Adams characters, retaining signed virtual irreps."""
    group = _lie_group(family, rank)
    character = {(0,) * rank: 1}
    for labels, cycle_length in terms:
        if not any(labels):
            continue
        adams_character = {
            tuple(cycle_length * value for value in weight): multiplicity
            for weight, multiplicity in _weight_items(family, rank, labels, max_weights)
        }
        character = _convolve(character, adams_character, max_weights)
    heights = _height_coefficients(family, rank)
    singlet = 0
    while character:
        highest = max(
            character,
            key=lambda weight: (sum(a * b for a, b in zip(weight, heights)), weight),
        )
        if any(value < 0 for value in highest):
            raise ArithmeticError("A virtual character did not have a dominant highest weight.")
        multiplicity = character[highest]
        if not any(highest):
            singlet += multiplicity
        for weight, value in _weight_items(family, rank, highest, max_weights):
            remaining = character.get(weight, 0) - multiplicity * value
            if remaining:
                character[weight] = remaining
                if len(character) > max_weights:
                    raise ResourceLimit(
                        f"Virtual character decomposition exceeded max_weights={max_weights}."
                    )
            else:
                character.pop(weight, None)
    return singlet


def _finite_cycle_trace(order, catalog_id, terms, data_file=None):
    # Never reuse a trace from another revision of a custom catalog.
    group = _finite_group(order, catalog_id, data_file)
    calc = _trace_reference if data_file is None else _trace_reference.__wrapped__
    return calc(group, terms)


@lru_cache(maxsize=4096)
def _trace_reference(group, terms):
    if any(length > 4 for _, length in terms):
        raise NotImplementedError(
            "Finite-group cycle traces support repeated-species powers through four."
        )
    return group.invariant_cycle_trace(terms)


@lru_cache(maxsize=64)
def _partitions(size, largest=None):
    if not size:
        return ((),)
    largest = min(size, size if largest is None else largest)
    return tuple(
        (first,) + tail
        for first in range(largest, 0, -1)
        for tail in _partitions(size - first, first)
    )


def _cycle_coefficient(partition, fermionic):
    multiplicities = Counter(partition)
    denominator = 1
    for length, count in multiplicities.items():
        denominator *= length ** count * factorial(count)
    sign = -1 if fermionic and (sum(partition) - len(partition)) % 2 else 1
    return Fraction(sign, denominator)


def _charged_singlet_possible(species, groups):
    for group in groups:
        if group["kind"] == "u1":
            charge = sum(
                Fraction(field["representations"][group["id"]]) * count
                for field, count in species
            )
            if charge:
                return False
        elif group["kind"] == "cyclic":
            charge = sum(
                field["representations"][group["id"]] * count
                for field, count in species
            )
            if charge % group["order"]:
                return False
    return True


def invariant_count(species, groups, max_weights=20000):
    """Count invariants for (normalized_field, repeated_count) pairs.

    Each distinct field or conjugate field is a separate species. Repeating the
    same representation in different species does not identify those fields.
    """
    if type(max_weights) is not int or max_weights < 1:
        raise ValueError("max_weights must be a positive integer.")
    species = list(species)
    if any(type(count) is not int or count < 0 for _, count in species):
        raise ValueError("Field powers must be nonnegative integers.")
    species = [(field, count) for field, count in species if count]
    if len({field["id"] for field, _ in species}) != len(species):
        raise ValueError("Combine repeated occurrences of the same species before counting.")
    if not _charged_singlet_possible(species, groups):
        return 0
    choices = [_partitions(count) for _, count in species]
    result = Fraction(0)
    for cycle_types in product(*choices):
        coefficient = Fraction(1)
        for (field, _), partition in zip(species, cycle_types):
            coefficient *= _cycle_coefficient(partition, field["statistics"] == "fermion")
            coefficient *= field["flavours"] ** len(partition)
        for chirality in range(2):
            terms = tuple(sorted(
                ((int(2 * Fraction(field["lorentz"][chirality])),), length)
                for (field, _), partition in zip(species, cycle_types)
                for length in partition
            ))
            coefficient *= _lie_cycle_trace("A", 1, terms, max_weights)
            if not coefficient:
                break
        if not coefficient:
            continue
        for group in groups:
            kind = group["kind"]
            if kind == "lie":
                terms = tuple(sorted(
                    (tuple(field["representations"][group["id"]]), length)
                    for (field, _), partition in zip(species, cycle_types)
                    for length in partition
                ))
                coefficient *= _lie_cycle_trace(group["family"], group["rank"], terms, max_weights)
            elif kind == "finite":
                terms = tuple(sorted(
                    (field["representations"][group["id"]], length)
                    for (field, _), partition in zip(species, cycle_types)
                    for length in partition
                ))
                coefficient *= _finite_cycle_trace(group["order"], group["catalog_id"], terms, group.get("data_file"))
            elif kind not in {"u1", "cyclic"}:
                raise NotImplementedError(f"Interaction counting has no adapter for {kind}.")
            if not coefficient:
                break
        result += coefficient
    if result.denominator != 1 or result < 0:
        raise ArithmeticError(f"The full Bose/Fermi projector returned {result} invariants.")
    return result.numerator


def _field_catalog(model):
    groups = model["groups"]
    fields = {}
    conjugates = {}
    for field in model["fields"]:
        identifier = field["id"]
        fields[identifier] = field
        if field["reality"] == "real":
            conjugates[identifier] = identifier
            continue
        opposite = dict(field)
        opposite["id"] = "~" + identifier
        opposite["lorentz"] = field["lorentz"][::-1]
        opposite["representations"] = {
            group["id"]: conjugate_representation(field["representations"][group["id"]], group)
            for group in groups
        }
        fields[opposite["id"]] = opposite
        conjugates[identifier] = opposite["id"]
        conjugates[opposite["id"]] = identifier
    return fields, conjugates


def _record(factors, catalog, conjugates, groups, max_weights):
    counts = Counter(factors)
    species = [(catalog[name], count) for name, count in sorted(counts.items())]
    count = invariant_count(species, groups, max_weights=max_weights)
    dimension = sum(
        Fraction(field["canonical_dimension"]) * power
        for field, power in species
    )
    factors = sorted(factors)
    opposite = sorted(conjugates[name] for name in factors)
    return {
        "factors": factors,
        "dimension": str(dimension),
        "allowed": bool(count),
        "invariant_count": count,
        "hermitian_conjugate": opposite,
        "self_conjugate": factors == opposite,
    }


def validate_monomial(model, factors, max_weights=20000):
    """Check a supplied derivative-free field monomial and count its contractions."""
    if not isinstance(factors, (list, tuple)) or any(not isinstance(name, str) for name in factors):
        raise ValueError("A derivative-free monomial needs a list of field IDs or ~field conjugates.")
    catalog, conjugates = _field_catalog(model)
    factors = [
        name[1:] if name.startswith("~") and name[1:] in catalog
        and catalog[name[1:]]["reality"] == "real" else name
        for name in factors
    ]
    unknown = sorted(set(factors) - set(catalog))
    if unknown:
        raise ValueError("Unknown field references: " + ", ".join(unknown))
    return _record(factors, catalog, conjugates, model["groups"], max_weights)


def enumerate_interactions(
    model, max_dimension=4, max_factors=4, max_monomials=5000, max_weights=20000
):
    """Enumerate derivative-free local monomials with complete slot statistics."""
    maximum_dimension = Fraction(str(max_dimension))
    if maximum_dimension <= 0:
        raise ValueError("max_dimension must be positive.")
    for name, value in (("max_factors", max_factors), ("max_monomials", max_monomials),
                        ("max_weights", max_weights)):
        if type(value) is not int or value < 1:
            raise ValueError(f"{name} must be a positive integer.")
    catalog, conjugates = _field_catalog(model)
    identifiers = sorted(catalog)
    operators = []
    unresolved = []
    visited = eligible = 0
    stopped = False
    for size in range(1, max_factors + 1):
        for factors in combinations_with_replacement(identifiers, size):
            if visited >= max_monomials:
                stopped = True
                break
            visited += 1
            dimension = sum(Fraction(catalog[name]["canonical_dimension"]) for name in factors)
            if dimension > maximum_dimension:
                continue
            eligible += 1
            try:
                record = _record(factors, catalog, conjugates, model["groups"], max_weights)
            except (ResourceLimit, NotImplementedError) as error:
                unresolved.append({"factors": list(factors), "reason": str(error)})
                continue
            if record["allowed"]:
                record["id"] = "O" + str(len(operators) + 1)
                operators.append(record)
        if stopped:
            break
    by_factors = {tuple(record["factors"]): record["id"] for record in operators}
    for record in operators:
        record["hermitian_partner"] = by_factors.get(tuple(record["hermitian_conjugate"]))
    return {
        "operators": operators,
        "coverage": {
            "complete": not stopped and not unresolved,
            "scope": "Derivative-free local Lorentz/internal invariants with full Bose/Fermi and flavor projection.",
            "max_dimension": str(maximum_dimension),
            "max_factors": max_factors,
            "max_monomials": max_monomials,
            "max_weights": max_weights,
            "candidate_count_upper_bound": sum(
                comb(len(identifiers) + size - 1, size) if identifiers else 0
                for size in range(1, max_factors + 1)
            ),
            "visited_monomials": visited,
            "dimension_eligible_monomials": eligible,
            "monomial_budget_exhausted": stopped,
            "unresolved": unresolved,
            "count_convention": "Complex invariant-space dimensions including flavor multiplicity. Hermitian pairing refers to monomials.",
        },
    }
