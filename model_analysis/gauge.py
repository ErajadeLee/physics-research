# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact compact gauge actions and renormalizable Yang–Mills terms."""

from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import combinations

from physics_core.finite import Cyclotomic
from physics_core.lie import LieGroup, ResourceLimit
from physics_core.tensors import encode_exact


def _sum(a, b, sign=1):
    result = dict(a)
    for key, value in b.items():
        total = result.get(key, 0) + sign * value
        if total:
            result[key] = total
        else:
            result.pop(key, None)
    return result


def _scale(matrix, factor):
    return {key: value * factor for key, value in matrix.items()} if factor else {}


def _multiply(left, right):
    rows = {}
    for (j, k), value in right.items():
        rows.setdefault(j, []).append((k, value))
    product = {}
    for (i, j), left_value in left.items():
        for k, right_value in rows.get(j, ()):
            key = i, k
            product[key] = product.get(key, 0) + left_value * right_value
    return {key: value for key, value in product.items() if value}


def _compact_matrices(rep, rank):
    """Use one real matrix and an i-parity for each compact generator."""
    entries = tuple(rep.full_sparse_generators())
    if len(entries) < rank or (len(entries) - rank) % 2:
        raise ArithmeticError("The full generator list must include Cartan and paired root matrices.")
    for _, matrix in entries[:rank]:
        yield 1, matrix
    for index in range(rank, len(entries), 2):
        _, raising = entries[index]
        _, lowering = entries[index + 1]
        yield 0, _sum(raising, lowering, -1)
        yield 1, _sum(raising, lowering)


def _bracket(left, right):
    aphase, a = left
    bphase, b = right
    phase = aphase + bphase
    result = _sum(_multiply(a, b), _multiply(b, a), -1)
    return _vector(phase % 2, _scale(result, -1) if phase == 2 else result)


def _vector(phase, matrix):
    return {(phase, i, j): value for (i, j), value in matrix.items()}


def _trace_metric(left, right):
    aphase, a = left
    bphase, b = right
    phase = aphase + bphase
    value = sum(entry * b.get((j, i), 0) for (i, j), entry in a.items())
    if phase == 1:
        if value:
            raise ArithmeticError("Compact gauge trace metric must be real.")
        return Fraction(0)
    return Fraction(value if phase == 2 else -value)


def _eliminate(vector, echelon):
    result = {}
    for key, row, combination in echelon:
        scale = vector.get(key, 0)
        if scale:
            vector = _sum(vector, row, -scale)
            result = _sum(result, combination, scale)
        if not vector:
            break
    return vector, result


def _echelon(matrices):
    pivots = []
    for index, (phase, matrix) in enumerate(matrices):
        remainder, coefficients = _eliminate(_vector(phase, matrix), pivots)
        if not remainder:
            raise ArithmeticError("Compact gauge basis generators are linearly dependent.")
        pivot = min(remainder)
        scale = Fraction(1, remainder[pivot])
        combination = _sum({index: Fraction(1)}, coefficients, -1)
        pivots.append((pivot, _scale(remainder, scale), _scale(combination, scale)))
    return pivots


@dataclass(frozen=True)
class GaugeBasis:
    family: str
    rank: int
    faithful_labels: tuple[int, ...]
    names: tuple[str, ...]
    metric: tuple[tuple[Fraction, ...], ...]
    brackets: tuple[tuple[int, int, int, Fraction], ...]
    positive_roots: tuple[tuple[int, ...], ...]

    def actions(self, rep):
        """Lift the compact basis to any representation in the same Lie conventions."""
        if (rep.family, rep.rank) != (self.family, self.rank):
            raise ValueError("The representation does not use this Lie generator basis.")
        required = len(self.names) * rep.dimension**2
        if required > 4_000_000:
            raise ResourceLimit(f"Dense matter gauge actions need {required} entries, above 4000000.")
        matrix_list = tuple(_compact_matrices(rep, self.rank))
        if len(matrix_list) != len(self.names):
            raise ValueError("The representation does not use this Lie generator basis.")
        imaginary = Cyclotomic.root(4, 1)
        actions = {}
        for name, (phase, matrix) in zip(self.names, matrix_list):
            action = _scale(matrix, imaginary) if phase else matrix
            actions[name] = tuple(tuple(action.get((i, j), 0) for j in range(rep.dimension))
                                  for i in range(rep.dimension))
        return actions

    def report(self):
        return encode_exact({
            "basis": self.names,
            "basis_definition": {"cartan": "i H_j", "root_real": "E_alpha - F_alpha",
                                 "root_imaginary": "i (E_alpha + F_alpha)",
                                 "root_order_simple_root_coordinates": self.positive_roots},
            "kinetic_metric": self.metric,
            "metric_normalization": {"form": "-Tr(T_a T_b)",
                                     "trace_representation_dynkin_labels": self.faithful_labels},
            "structure_constants": [{"a": a, "b": b, "c": c, "coefficient": value}
                                    for a, b, c, value in self.brackets],
            "structure_constant_convention": "[T_a,T_b] = f^c_ab T_c; only a<b stored; reverse pair changes sign.",
            "index_origin": 0,
        })


@lru_cache(maxsize=32)
def compact_gauge_basis(family, rank, *, max_generators=128, max_rep_dimension=128):
    """Construct the compact-real Lie basis, its bracket and positive trace form."""
    group = LieGroup(family, rank)
    dimension = rank + 2 * group.positive_root_count
    if type(max_generators) is not int or max_generators < 1:
        raise ValueError("max_generators must be a positive integer.")
    if dimension > max_generators:
        raise ResourceLimit(f"{group.family}{rank} has {dimension} gauge generators, above max_generators={max_generators}.")
    options = [tuple(int(i == j) for j in range(rank)) for i in range(rank)]
    labels = min(options, key=group.dimension)
    from physics_core.generators import lie_representation

    faithful = lie_representation(group.family, rank, labels, max_dimension=max_rep_dimension)
    matrices = tuple(_compact_matrices(faithful, rank))
    if len(matrices) != dimension:
        raise ArithmeticError("Incorrect number of compact gauge generators.")
    metric = tuple(tuple(_trace_metric(a, b) for b in matrices) for a in matrices)
    if any(metric[i][i] <= 0 for i in range(dimension)):
        raise ArithmeticError("The compact gauge metric must give every generator positive norm.")
    echelon = _echelon(matrices)
    brackets = []
    for a, b in combinations(range(dimension), 2):
        remainder, coefficients = _eliminate(_bracket(matrices[a], matrices[b]), echelon)
        if remainder:
            raise ArithmeticError("The compact gauge generators are not closed under commutation.")
        brackets.extend((a, b, i, value) for i, value in sorted(coefficients.items()))
    names = tuple(f"K{i}" for i in range(rank)) + tuple(
        f"{symbol}{i}" for i in range(group.positive_root_count) for symbol in ("R", "I"))
    return GaugeBasis(group.family, rank, labels, names, metric, tuple(brackets), group.positive_roots)


def compile_gauge_sector(groups, *, include_topological=False, max_generators=128, max_rep_dimension=128):
    """Build gauge fields, curvature tensors and their invariant quadratic forms."""
    gauge_fields, couplings, kinetic, abelian_mixing, topological = [], [], [], [], []
    abelian = []
    for group in groups:
        if group["role"] != "gauge" or group["kind"] not in {"lie", "u1"}:
            continue
        identifier = group["id"]
        field, strength, coupling = "A_" + identifier, "F_" + identifier, "g_" + identifier
        couplings.append({"id": coupling, "type": "real", "mass_dimension": 0, "kind": "gauge"})
        definition = {"id": field, "factor": identifier, "field_strength": strength, "coupling": coupling,
                      "reality": "real", "mass_dimension": 1}
        if group["kind"] == "lie":
            basis = compact_gauge_basis(group["family"], group["rank"], max_generators=max_generators,
                                        max_rep_dimension=max_rep_dimension)
            definition.update(basis.report())
            definition["components"] = len(basis.names)
            definition["curvature"] = {"op": "yang_mills_field_strength", "connection": field,
                                       "coupling": coupling, "structure_constants_from": field}
        else:
            definition.update(basis=["Q"], components=1, kinetic_metric=[[1]], structure_constants=[])
            definition["curvature"] = {"op": "abelian_field_strength", "connection": field}
            abelian.append(definition)
        gauge_fields.append(definition)
        kinetic.append({"op": "contract_field_strengths", "factor": identifier,
                        "left": strength, "right": strength, "prefactor": "-1/4",
                        "metric_from": field})
        if include_topological:
            parameter = "theta_self_" + identifier
            couplings.append({"id": parameter, "type": "real", "mass_dimension": 0, "kind": "topological"})
            topological.append({"op": "contract_field_strengths", "factor": identifier,
                                "left": strength, "right": strength, "right_dual": True,
                                "prefactor": "1/4", "coupling": parameter, "metric_from": field,
                                "locally_total_derivative": True})

    for left, right in combinations(abelian, 2):
        suffix = f"{len(left['factor'])}_{left['factor']}_{right['factor']}"
        mixing = "kappa_" + suffix
        couplings.append({"id": mixing, "type": "real", "mass_dimension": 0, "kind": "abelian_kinetic_mixing"})
        abelian_mixing.append({"op": "contract_field_strengths", "left": left["field_strength"],
                               "right": right["field_strength"], "prefactor": "-1/2", "coupling": mixing})
        if include_topological:
            parameter = "theta_mix_" + suffix
            couplings.append({"id": parameter, "type": "real", "mass_dimension": 0, "kind": "topological"})
            topological.append({"op": "contract_field_strengths", "left": left["field_strength"],
                                "right": right["field_strength"], "right_dual": True,
                                "prefactor": "1/2", "coupling": parameter, "locally_total_derivative": True})

    return {"gauge_fields": gauge_fields, "parameters": couplings,
            "gauge_kinetic_terms": kinetic, "abelian_mixing": abelian_mixing,
            "topological_terms": topological, "conventions": {
                "covariant_derivative": "D_mu = partial_mu + sum_f g_f A^a_mu T^f_a, T anti-Hermitian; U(1) T=i q.",
                "curvature": "F^c_mu_nu = partial_mu A^c_nu - partial_nu A^c_mu + g f^c_ab A^a_mu A^b_nu, sum over all a,b.",
                "abelian_kinetic_mixing": "Diagonal kinetic entries are 1 by field rescaling; off-diagonal entries are kappa. Require the full kinetic matrix positive definite.",
                "hodge_dual": "Ftilde^{mu nu} = epsilon^{mu nu rho sigma} F_{rho sigma}/2, epsilon^{0123}=+1.",
            }}


class GaugeSector:
    """Gauge curvatures and matter connections in the interaction component basis."""

    def __init__(self, groups, *, max_rep_dimension=128, max_generators=128):
        self.groups = tuple(groups)
        self.max_rep_dimension = max_rep_dimension
        self.max_generators = max_generators
        self.bases = {}
        selected = []
        unresolved = []
        for group in self.groups:
            if group["role"] != "gauge" or group["kind"] not in {"lie", "u1"}:
                continue
            if group["kind"] == "lie":
                try:
                    basis = compact_gauge_basis(group["family"], group["rank"],
                                                max_generators=self.max_generators,
                                                max_rep_dimension=self.max_rep_dimension)
                except ResourceLimit as error:
                    unresolved.append({"factor": group["id"], "reason": str(error)})
                    continue
                self.bases[group["id"]] = basis
            selected.append(group)
        self.compiled = compile_gauge_sector(selected, include_topological=True,
                                             max_generators=self.max_generators,
                                             max_rep_dimension=self.max_rep_dimension)
        self.compiled["unresolved"] = unresolved
        self.connections = {item["factor"]: item for item in self.compiled["gauge_fields"]}

    def report(self):
        return self.compiled

    def matter_connections(self, field, solver):
        """Return factorwise terms in D, with identity action on the other indices."""
        terms = []
        for slot, group in enumerate(self.groups):
            identifier = group["id"]
            charge = field["representations"][identifier]
            if group["role"] != "gauge" or group["kind"] not in {"lie", "u1"}:
                continue
            if group["kind"] == "lie":
                labels = tuple(charge)
                if not any(labels):
                    continue
                if identifier not in self.bases:
                    raise ResourceLimit(f"Matter connection uses unresolved gauge factor {identifier}.")
                representation = solver.representation(field["id"], identifier)
                actions = self.bases[identifier].actions(representation)
            else:
                value = Fraction(charge)
                if not value:
                    continue
                actions = {"Q": [[Cyclotomic.root(4, 1) * value]]}
            connection = self.connections[identifier]
            terms.append({"op": "gauge_connection_action", "factor": identifier,
                          "internal_slot": slot, "connection": connection["id"],
                          "coupling": connection["coupling"], "actions": actions})
        return encode_exact(terms)
