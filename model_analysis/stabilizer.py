# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact stabilizers of scalar backgrounds in compact continuous symmetries."""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import prod

from physics_core.finite import Cyclotomic
from .gauge import compact_gauge_basis
from physics_core.generators import factor_representation
from physics_core.lie import ResourceLimit
from physics_core.tensors import decode_exact, encode_exact


_I = Cyclotomic.root(4, 1)


def _simplify(value):
    if isinstance(value, Cyclotomic) and len(value.coefficients) <= 1:
        return value.as_rational()
    return value


def _add(target, index, value):
    if value:
        value = _simplify(target.get(index, 0) + value)
        if value:
            target[index] = value
        else:
            target.pop(index, None)


def _add_scaled(target, source, scale):
    if scale:
        for index, value in source.items():
            _add(target, index, scale * value)


def real_equations(row):
    """Split a complex linear constraint on real unknowns into real rows."""
    real, imaginary = {}, {}
    for index, value in row.items():
        if isinstance(value, Cyclotomic):
            conjugate = value.conjugate()
            _add(real, index, (value + conjugate) / 2)
            if value != conjugate:
                _add(imaginary, index, (value - conjugate) / (2 * _I))
        else:
            _add(real, index, Fraction(value))
    return tuple(constraint for constraint in (real, imaginary) if constraint)


class _LinearSpan:
    """Incremental exact echelon reduction with coordinates in the input rows."""

    def __init__(self, max_entries):
        self.pivots = []
        self.max_entries = max_entries
        self.entries = 0

    def reduce(self, vector):
        remainder, coordinates = dict(vector), {}
        for index, row, combination in self.pivots:
            scale = remainder.get(index, 0)
            if scale:
                _add_scaled(remainder, row, -scale)
                _add_scaled(coordinates, combination, scale)
        return remainder, coordinates

    def add(self, vector, label=None):
        remainder, old_coordinates = self.reduce(vector)
        if not remainder:
            return False
        index = min(remainder)
        coefficient = remainder[index]
        denominator = coefficient if isinstance(coefficient, Cyclotomic) else Fraction(coefficient)
        row = {column: _simplify(value / denominator) for column, value in remainder.items()}
        coordinates = {}
        if label is not None:
            coordinates = {label: Fraction(1)}
            _add_scaled(coordinates, old_coordinates, -1)
            coordinates = {i: _simplify(value / denominator) for i, value in coordinates.items()}
        self.entries += len(row) + len(coordinates)
        if self.entries > self.max_entries:
            raise ResourceLimit(f"Stabilizer elimination exceeds {self.max_entries} exact entries.")
        self.pivots.append((index, row, coordinates))
        return True


def real_nullspace(rows, columns, *, max_entries=2_000_000):
    """Return sparse exact real nullspace vectors for a matrix given by rows."""
    echelon = _LinearSpan(max_entries)
    for row in rows:
        echelon.add(row)
    pivot_columns = {index for index, _, _ in echelon.pivots}
    basis = []
    for free in range(columns):
        if free in pivot_columns:
            continue
        vector = {free: Fraction(1)}
        for pivot, row, _ in reversed(echelon.pivots):
            value = -sum(coefficient * vector.get(column, 0) for column, coefficient in row.items()
                         if column != pivot)
            if value:
                vector[pivot] = _simplify(value)
        basis.append(vector)
    return tuple(basis)


def span_coordinates(vector, basis, *, max_entries=2_000_000):
    """Return the coordinates in an independent basis, or None outside its span."""
    span = _LinearSpan(max_entries)
    for index, row in enumerate(basis):
        if not span.add(row, index):
            raise ValueError("The supplied embedding basis is linearly dependent.")
    remainder, coordinates = span.reduce(vector)
    return None if remainder else coordinates


class ContinuousParent:
    """Common compact generator basis for the gauge and global Lie algebras."""

    def __init__(self, report, *, max_rep_dimension=128, max_gauge_generators=128):
        model = report["structured_input"]
        self.fields = {field["id"]: field for field in model["fields"]}
        self.max_rep_dimension = max_rep_dimension
        self.omitted_factors = []
        self.factors = {}
        self._bases = {}
        self._actions = {}
        self._parent_brackets = {}
        generators = []
        gauge_fields = {row["factor"]: row for row in report["gauge"]["gauge_fields"]}
        for slot, group in enumerate(model["groups"]):
            kind = group["kind"]
            if kind not in {"lie", "u1"}:
                continue
            identifier = group["id"]
            if kind == "u1":
                names, brackets = ("Q",), ()
            else:
                try:
                    basis = compact_gauge_basis(
                        group["family"], group["rank"],
                        max_generators=max_gauge_generators, max_rep_dimension=max_rep_dimension,
                    )
                except ResourceLimit as error:
                    self.omitted_factors.append({"factor": identifier, "reason": str(error)})
                    continue
                if identifier in gauge_fields and list(basis.names) != gauge_fields[identifier]["basis"]:
                    raise ArithmeticError(f"Compact-basis ordering changed for {identifier}.")
                self._bases[identifier] = basis
                names, brackets = basis.names, basis.brackets
            start = len(generators)
            self.factors[identifier] = (slot, group, range(start, start + len(names)))
            generators.extend({"factor": identifier, "name": name, "role": group["role"]} for name in names)
            for a, b, c, value in brackets:
                self._parent_brackets.setdefault((start + a, start + b), {})[start + c] = value
        self.generators = tuple(generators)

    def field_actions(self, field_id):
        """Map each nonzero parent generator to its internal slot and exact matrix."""
        if field_id in self._actions:
            return self._actions[field_id]
        field = self.fields[field_id]
        actions = {}
        for identifier, (slot, group, indices) in self.factors.items():
            labels = field["representations"][identifier]
            if group["kind"] == "u1":
                charge = Fraction(labels)
                if charge:
                    actions[indices.start] = (slot, ((_I * charge,),))
            elif any(labels):
                rep = factor_representation(group, labels, max_dimension=self.max_rep_dimension)
                matrices = self._bases[identifier].actions(rep)
                for index in indices:
                    name = self.generators[index]["name"]
                    if any(any(row) for row in matrices[name]):
                        actions[index] = (slot, matrices[name])
        self._actions[field_id] = actions
        return actions

    def bracket(self, left, right):
        """Take a Lie bracket in sparse coordinates of the parent algebra."""
        result = {}
        for a, x in left.items():
            for b, y in right.items():
                if a < b and (a, b) in self._parent_brackets:
                    _add_scaled(result, self._parent_brackets[a, b], x * y)
                elif b < a and (b, a) in self._parent_brackets:
                    _add_scaled(result, self._parent_brackets[b, a], -x * y)
        return result


def _vev_equations(parent, vevs, max_entries):
    constraints = defaultdict(dict)
    columns = {}
    entries = 0
    for component, polynomial in vevs.items():
        field_id = component[0]
        if field_id not in columns:
            columns[field_id] = parent.field_actions(field_id)
        for index, (slot, matrix) in columns[field_id].items():
            axis = 4 + slot
            source = component[axis]
            for target, row in enumerate(matrix):
                if row[source]:
                    new_component = (*component[:axis], target, *component[axis + 1:])
                    for monomial, coefficient in polynomial.items():
                        constraint = constraints[new_component, monomial]
                        previous_size = len(constraint)
                        _add(constraint, index, row[source] * coefficient)
                        entries += len(constraint) - previous_size
                        if entries > max_entries:
                            raise ResourceLimit(f"VEV generator constraints exceed {max_entries} exact entries.")
    return tuple(equation for row in constraints.values() for equation in real_equations(row))


def _restrict(rows, selected):
    indices = {ambient: local for local, ambient in enumerate(selected)}
    return ({indices[index]: value for index, value in row.items() if index in indices}
            for row in rows)


def _separate_gauge(rows, parent, max_entries):
    """Choose the joint stabilizer basis with a pure-gauge basis first."""
    dimension = len(parent.generators)
    joint = real_nullspace(rows, dimension, max_entries=max_entries)
    gauge = [i for i, gen in enumerate(parent.generators) if gen["role"] == "gauge"]
    if len(gauge) == dimension:
        return joint, len(joint)
    gauge_basis = real_nullspace(_restrict(rows, gauge), len(gauge), max_entries=max_entries)
    basis = [{gauge[index]: value for index, value in vector.items()} for vector in gauge_basis]
    span = _LinearSpan(max_entries)
    for vector in basis:
        span.add(vector)
    for vector in joint:
        if span.add(vector):
            basis.append(vector)
    return tuple(basis), len(gauge_basis)


def _residual_brackets(parent, basis, max_entries):
    span = _LinearSpan(max_entries)
    entries = []
    adjoint_constraints = defaultdict(dict)
    for index, vector in enumerate(basis):
        span.add(vector, index)
    for a, b in combinations(range(len(basis)), 2):
        bracket = parent.bracket(basis[a], basis[b])
        if not bracket:
            continue
        remainder, coefficients = span.reduce(bracket)
        if remainder:
            raise ArithmeticError("The computed residual Lie algebra failed closure.")
        for c, value in sorted(coefficients.items()):
            entries.append({"a": a, "b": b, "c": c, "coefficient": value})
            adjoint_constraints[a, c][b] = value
            adjoint_constraints[b, c][a] = -value
        if len(entries) > max_entries:
            raise ResourceLimit(f"Stabilizer structure constants exceed {max_entries} entries.")
    center = real_nullspace(adjoint_constraints.values(), len(basis), max_entries=max_entries)
    return entries, center


def _embedding(parent, vector):
    return [{"parent_index": index, "factor": parent.generators[index]["factor"],
             "generator": parent.generators[index]["name"], "coefficient": value}
            for index, value in sorted(vector.items())]


def _factor_status(parent, rows, basis, max_entries):
    result = []
    for identifier, (_, group, indices) in parent.factors.items():
        dim = len(indices)
        pure = len(real_nullspace(_restrict(rows, indices), dim, max_entries=max_entries))
        span = _LinearSpan(max_entries)
        for vector in basis:
            span.add({index: value for index, value in vector.items() if index in indices})
        projected = len(span.pivots)
        status = ("unchanged" if pure == dim else "removed" if projected == 0
                  else "mixed" if projected > pure else "partially_preserved")
        result.append({"factor": identifier, "role": group["role"], "kind": group["kind"],
                       "parent_dimension": dim, "pure_residual_dimension": pure,
                       "projected_residual_dimension": projected, "status": status})
    return result


def _field_action_record(parent_actions, vector, parent_generators):
    result = {}
    for index, coefficient in sorted(vector.items()):
        if index not in parent_actions:
            continue
        slot, matrix = parent_actions[index]
        factor = parent_generators[index]["factor"]
        if factor not in result:
            result[factor] = {"internal_slot": slot, "matrix": [[0] * len(matrix) for _ in matrix]}
        output = result[factor]["matrix"]
        for i, row in enumerate(matrix):
            for j, value in enumerate(row):
                if value:
                    output[i][j] = _simplify(output[i][j] + coefficient * value)
    return {factor: value for factor, value in result.items() if any(any(row) for row in value["matrix"])}


def _diagonal_charges(action):
    charges = {}
    for factor, entry in action.items():
        matrix = entry["matrix"]
        if any(value for i, row in enumerate(matrix) for j, value in enumerate(row) if i != j):
            return None
        charges[factor] = [_simplify(row[i] / _I) for i, row in enumerate(matrix)]
    return charges


def _component_charges(charges, factors, max_entries):
    dimensions = [factor["dimension"] for factor in factors]
    if not charges or prod(dimensions) * len(charges) > max_entries:
        return {}
    return {
        generator: [
            {"indices": indices,
             "charge": _simplify(sum(values[factor["factor"]][index]
                                     for factor, index in zip(factors, indices)
                                     if factor["factor"] in values))}
            for indices in product(*(range(dimension) for dimension in dimensions))
        ]
        for generator, values in charges.items()
    }


def _describe_algebra(parent, factor_status, dimension, center_dimension):
    unchanged = []
    semisimple_dimension = dimension - center_dimension
    for factor in factor_status:
        if factor["kind"] == "lie" and factor["status"] == "unchanged":
            _, group, indices = parent.factors[factor["factor"]]
            unchanged.append({"factor": group["id"], "family": group["family"], "rank": group["rank"]})
            semisimple_dimension -= len(indices)
    new_factors = []
    if semisimple_dimension == 3:
        # A nonzero compact semisimple Lie algebra of dimension three is A1.
        new_factors.append({"family": "A", "rank": 1})
        semisimple_dimension = 0
    return {"unchanged_simple_factors": unchanged, "new_simple_factors_identified": new_factors,
            "abelian_dimension": center_dimension,
            "unclassified_semisimple_dimension": semisimple_dimension}


def _gauge_field_actions(parent, basis, max_entries):
    result, unresolved = {}, []
    for identifier, (_, group, indices) in parent.factors.items():
        if group["role"] != "gauge":
            continue
        actions = {}
        count = 0
        for index, vector in enumerate(basis):
            local = {i: coefficient for i, coefficient in vector.items() if i in indices}
            if not local or group["kind"] == "u1":
                continue
            entries = []
            for source in indices:
                for target, value in sorted(parent.bracket(local, {source: Fraction(1)}).items()):
                    entries.append({"row": target - indices.start, "column": source - indices.start,
                                    "coefficient": value})
                    count += 1
                    if count > max_entries:
                        break
                if count > max_entries:
                    break
            if count > max_entries:
                break
            if entries:
                actions[f"R{index}"] = entries
        if count > max_entries:
            unresolved.append({"factor": identifier,
                               "reason": f"Residual gauge field actions exceed {max_entries} exact entries."})
        else:
            result[identifier] = {"parent_basis": [parent.generators[i]["name"] for i in indices],
                                  "actions": actions}
    return result, unresolved


def continuous_stabilizer(report, vevs, *, max_entries=2_000_000,
                          max_rep_dimension=128, max_gauge_generators=128):
    """Solve Xv=0 jointly in the gauge and global compact Lie algebras.

    The scalar background is a dictionary of component tuples to exact
    polynomials in independent real symbolic amplitudes. A field flavour
    can carry a single fixed direction times a nonzero amplitude.
    """
    parent = ContinuousParent(report, max_rep_dimension=max_rep_dimension,
                              max_gauge_generators=max_gauge_generators)
    rows = _vev_equations(parent, vevs, max_entries)
    basis, gauge_dimension = _separate_gauge(rows, parent, max_entries)
    if any(sum(value * vector.get(column, 0) for column, value in row.items())
           for row in rows for vector in basis):
        raise ArithmeticError("A reported residual generator does not annihilate the VEV.")
    brackets, center = _residual_brackets(parent, basis, max_entries)
    gauge_parent_dimension = sum(gen["role"] == "gauge" for gen in parent.generators)
    pure_global_support = {k for k, gen in enumerate(parent.generators) if gen["role"] == "global"}
    generators = []
    for index, vector in enumerate(basis):
        role = ("gauge" if index < gauge_dimension else "global" if set(vector) <= pure_global_support
                else "mixed")
        generators.append({"id": f"R{index}", "coefficients": _embedding(parent, vector), "role": role})

    gauge_actions, gauge_unresolved = _gauge_field_actions(parent, basis, max_entries)
    fields, charges, component_charges = {}, {}, {}
    diagnostics = list(parent.omitted_factors) + gauge_unresolved
    field_basis = {entry["field"]: entry["internal_factors"] for entry in report["field_basis"]}
    center_names = [f"Z{i}" for i in range(len(center))]
    center_vectors = []
    for coordinates in center:
        vector = {}
        for index, scale in coordinates.items():
            _add_scaled(vector, basis[index], scale)
        center_vectors.append(vector)

    for field_id in parent.fields:
        try:
            actions = parent.field_actions(field_id) if basis else {}
            generators_for_field = {}
            count = 0
            for gen, vector in zip(generators, basis):
                action = _field_action_record(actions, vector, parent.generators)
                count += sum(len(row["matrix"])**2 for row in action.values())
                if count > max_entries:
                    raise ResourceLimit(f"Residual field actions exceed {max_entries} exact entries.")
                if action:
                    generators_for_field[gen["id"]] = action
            fields[field_id] = generators_for_field
            charges[field_id] = {
                name: values for name, vector in zip(center_names, center_vectors)
                if (values := _diagonal_charges(_field_action_record(actions, vector, parent.generators))) is not None
            }
            if field_id in field_basis:
                component_charges[field_id] = _component_charges(charges[field_id], field_basis[field_id], max_entries)
        except ResourceLimit as error:
            diagnostics.append({"field": field_id, "reason": str(error)})

    factor_status = _factor_status(parent, rows, basis, max_entries)
    return encode_exact({
        "status": "partial" if diagnostics else "complete",
        "parent_generators": parent.generators,
        "dimension": len(basis),
        "dimension_is_lower_bound": bool(parent.omitted_factors),
        "gauge_dimension": gauge_dimension,
        "global_quotient_dimension": len(basis) - gauge_dimension,
        "broken_gauge_dimension": None if parent.omitted_factors else gauge_parent_dimension - gauge_dimension,
        "generators": generators,
        "structure_constants": brackets,
        "abelian": not brackets,
        "center_dimension": len(center),
        "center": [{"id": name, "coefficients": _embedding(parent, vector)}
                   for name, vector in zip(center_names, center_vectors)],
        "factors": factor_status,
        "algebra": _describe_algebra(parent, factor_status, len(basis), len(center)),
        "field_actions": fields,
        "gauge_field_actions": gauge_actions,
        "diagonal_center_charges": charges,
        "component_center_charges": component_charges,
        "diagnostics": diagnostics,
        "conventions": {
            "scope": "Continuous stabilizer Lie algebra, with full linear embeddings into the parent generators.",
            "index_origin": 0,
            "generators": "Compact anti-Hermitian basis. Gauge directions precede generators representing the global quotient.",
            "bracket": "[R_a,R_b] = sum_c f^c_ab R_c; entries store a<b.",
            "field_actions": "Sum the factor actions at their internal slots. Unlisted factors and generators act by zero.",
            "gauge_field_actions": "Sparse homogeneous adjoint actions [R,T_b] in the parent gauge-field basis. Unlisted entries vanish.",
            "center_charges": "Charges are T/i on each diagonal factor. The component table sums the internal charge contributions where its calculation fits the output budget.",
        },
    })
