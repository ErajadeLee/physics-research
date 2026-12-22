# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Explicit derivative-free operators in a common component convention."""

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import isqrt, prod

from .finite import Cyclotomic
from .interactions import _charged_singlet_possible, _field_catalog, validate_monomial
from .lie import ResourceLimit
from .tensors import TensorResourceLimit, _rref, decode_exact, encode_exact, invariant_tensors


def _conjugate(value):
    return value.conjugate() if isinstance(value, Cyclotomic) else value


def _identity(size):
    return tuple(tuple(Fraction(row == column) for column in range(size)) for row in range(size))


def _adjoint_action_intertwiner(rep, max_entries):
    """Return C and its scalar square, with bar(x)=C x in the real form.

    On a pseudoreal factor the square is negative. In a real product the
    product of these scalar squares is positive and gets normalized once.
    """
    size = rep.dimension
    opposite = rep.conjugate().generators
    if opposite == rep.generators:
        return _identity(size), Fraction(1)
    rows = []
    entries = 0
    for matrix, conjugate in zip(rep.generators, opposite):
        for row, column in product(range(size), repeat=2):
            equation = {}
            for index in range(size):
                _add(equation, index * size + column, conjugate[row][index])
                _add(equation, row * size + index, -matrix[index][column])
            if equation:
                rows.append(equation)
                entries += len(equation)
                if entries > max_entries:
                    raise ResourceLimit("Reality intertwiner exceeded the exact matrix entry budget.")
    vectors = _nullspace(rows, size * size, max_entries)
    if len(vectors) != 1:
        raise ArithmeticError("A self-conjugate irreducible factor needs one antilinear intertwiner.")
    vector = vectors[0]
    matrix = tuple(tuple(vector.get(row * size + column, Fraction(0))
                         for column in range(size)) for row in range(size))
    square = tuple(tuple(sum(matrix[row][k] * _conjugate(matrix[k][column]) for k in range(size))
                         for column in range(size)) for row in range(size))
    scalar = square[0][0]
    if not scalar or any(value != (scalar if row == column else 0)
                         for row, values in enumerate(square) for column, value in enumerate(values)):
        raise ArithmeticError("The square of a reality intertwiner must be a nonzero scalar.")
    return matrix, scalar


def _positive_sqrt(value):
    """Normalize rational reality factors with small cyclotomic Gauss sums."""
    if isinstance(value, Cyclotomic):
        try:
            value = value.as_rational()
        except ValueError as error:
            raise ResourceLimit("The real structure needs an unsupported algebraic normalization.") from error
    value = Fraction(value)
    if value <= 0:
        raise ArithmeticError("A real field needs a positive total conjugation square.")
    numerator, denominator = isqrt(value.numerator), isqrt(value.denominator)
    if numerator**2 == value.numerator and denominator**2 == value.denominator:
        return Fraction(numerator, denominator)

    # sqrt(p/q) = sqrt(p*q)/q. Extract squares from p*q, then express the
    # remaining small square-free radical with an explicit Gauss sum.
    remainder = value.numerator * value.denominator
    if remainder > 100_000_000:
        raise ResourceLimit("The real-structure radical exceeds the exact normalization budget.")
    square, squarefree = 1, 1
    factor = 2
    while factor**2 <= remainder:
        power = 0
        while remainder % factor == 0:
            power += 1
            remainder //= factor
        square *= factor ** (power // 2)
        if power % 2:
            squarefree *= factor
        factor += 1
    squarefree *= remainder
    odd = squarefree if squarefree % 2 else squarefree // 2
    if odd > 128:
        raise ResourceLimit("The real-structure radical exceeds the supported cyclotomic conductor.")
    root = sum(Cyclotomic.root(odd, k*k) for k in range(odd))
    if odd % 4 == 3:
        root *= -Cyclotomic.root(4, 1)
    if squarefree % 2 == 0:
        root *= Cyclotomic.root(8, 1) + Cyclotomic.root(8, -1)
    root *= Fraction(square, value.denominator)
    if root * root != value or _conjugate(root) != root:
        raise ArithmeticError("The real-structure radical failed exact reconstruction.")
    return root


def _add(polynomial, key, coefficient):
    if coefficient:
        value = polynomial.get(key, Fraction(0)) + coefficient
        if value:
            polynomial[key] = value
        else:
            polynomial.pop(key, None)


def _nullspace(rows, size, max_entries):
    try:
        pivots = _rref(rows, max_entries)
    except TensorResourceLimit as error:
        raise ResourceLimit(str(error)) from error
    vectors = []
    for free in range(size):
        if free in pivots:
            continue
        vector = {free: Fraction(1)}
        for leading, row in pivots.items():
            if row.get(free):
                vector[leading] = -row[free]
        if any(sum(coefficient * vector.get(index, 0) for index, coefficient in row.items())
               for row in rows):
            raise ArithmeticError("An exact operator tensor failed constraint reconstruction.")
        vectors.append(vector)
    return vectors


def _lie_basis(representations, max_components, max_entries):
    """Construct invariant covectors in the weight-zero subspace."""
    if not representations:
        return [{(): Fraction(1)}]
    if len(representations) == 1:
        return [{(0,): Fraction(1)}] if representations[0].dimension == 1 else []
    weights = [rep.weights for rep in representations]
    dimensions = tuple(rep.dimension for rep in representations)
    rank = len(weights[0][0])
    last_slots = defaultdict(list)
    for index, weight in enumerate(weights[-1]):
        last_slots[weight].append(index)
    indices = []
    if prod(dimensions[:-1]) > max_entries:
        raise ResourceLimit("The Lie weight-zero search exceeded the exact matrix entry budget.")
    for prefix in product(*(range(size) for size in dimensions[:-1])):
        opposite = tuple(-sum(weights[slot][index][node] for slot, index in enumerate(prefix))
                         for node in range(rank))
        for last in last_slots.get(opposite, ()):
            indices.append((*prefix, last))
            if len(indices) > max_components:
                raise ResourceLimit(f"A Lie factor needs more than {max_components} weight-zero components.")
    all_rows = []
    entries = 0
    for position, name in enumerate(representations[0].generator_names):
        if name.startswith("H_"):
            continue  # The initial weight projection already imposes Cartan constraints.
        matrices = [rep.generators[position] for rep in representations]
        actions = [[tuple((column, value) for column, value in enumerate(row) if value)
                    for row in matrix] for matrix in matrices]
        constraints = {}
        for source, index in enumerate(indices):
            for slot, component in enumerate(index):
                for target, coefficient in actions[slot][component]:
                    destination = (*index[:slot], target, *index[slot + 1:])
                    _add(constraints.setdefault(destination, {}), source, coefficient)
        for row in constraints.values():
            if row:
                all_rows.append(row)
                entries += len(row)
                if entries > max_entries:
                    raise ResourceLimit("Lie operator constraints exceeded the exact matrix entry budget.")
    return [{indices[index]: coefficient for index, coefficient in vector.items()}
            for vector in _nullspace(all_rows, len(indices), max_entries)]


def _finite_basis(representations, max_components, max_entries):
    dimensions = [rep.dimension for rep in representations]
    if any(rep.generator_names != representations[0].generator_names for rep in representations):
        raise ValueError("Finite representations must use the same ordered generators.")
    generators = [{"kind": "finite", "matrices": [tuple(zip(*matrix)) for matrix in slots]}
                  for slots in zip(*(rep.generators for rep in representations))]
    try:
        result = invariant_tensors(generators, dimensions, max_components=max_components,
                                   max_entries=max_entries)
    except TensorResourceLimit as error:
        raise ResourceLimit(str(error)) from error
    return [{tuple(entry["indices"]): decode_exact(entry["coefficient"]) for entry in vector["entries"]}
            for vector in result["basis"]]


class _IndependentVectors:
    """Incremental sparse echelon test; preserve the original output vectors."""

    def __init__(self, max_entries):
        self.pivots = {}
        self.entry_count = 0
        self.max_entries = max_entries

    def include(self, polynomial):
        row = dict(polynomial)
        for lead, pivot in self.pivots.items():
            factor = row.get(lead)
            if factor:
                for monomial, coefficient in pivot.items():
                    _add(row, monomial, -factor * coefficient)
        if not row:
            return False
        lead = min(row)
        scale = row[lead]
        self.pivots[lead] = {monomial: coefficient / scale for monomial, coefficient in row.items()}
        self.entry_count += len(row)
        if self.entry_count > self.max_entries:
            raise ResourceLimit("The independent operator basis exceeded the exact matrix entry budget.")
        return True


class OperatorBasis:
    """Build polynomial bases respecting simultaneous exchange of all field indices."""

    def __init__(self, model, *, max_components=4096, max_entries=2_000_000, max_rep_dimension=128):
        self.fields, self.conjugates = _field_catalog(model)
        self.groups = {group["id"]: group for group in model["groups"]}
        self.model = model
        for key, value in (("max_components", max_components), ("max_entries", max_entries),
                           ("max_rep_dimension", max_rep_dimension)):
            if type(value) is not int or value < 1:
                raise ValueError(f"{key} must be a positive integer.")
        self.max_components = max_components
        self.max_entries = max_entries
        self.max_rep_dimension = max_rep_dimension
        self._representations = {}
        self._factor_bases = {}
        self._reality = {}

    def representation(self, field_id, group_id):
        from .generators import factor_representation

        group = self.groups[group_id]
        original = self.fields[field_id.removeprefix("~")]
        value = original["representations"][group_id]
        labels = tuple(value) if isinstance(value, list) else value
        conjugate = field_id.startswith("~")
        key = (group_id, labels, conjugate)
        if key not in self._representations:
            if conjugate:
                rep = self.representation(original["id"], group_id).conjugate()
            else:
                rep = factor_representation(group, labels, max_dimension=self.max_rep_dimension)
            self._representations[key] = rep
        return self._representations[key]

    def reality_factors(self, field_id):
        """Matrices specifying (φ_i)* = C_ij φ_j for a declared real field."""
        if self.fields[field_id]["reality"] != "real":
            raise ValueError("A complex field does not obey a reality constraint.")
        if field_id not in self._reality:
            from .generators import lie_reality_matrix

            pairs = []
            for group_id, group in self.groups.items():
                if group["kind"] == "lie":
                    labels = self.fields[field_id]["representations"][group_id]
                    matrix = lie_reality_matrix(group["family"], group["rank"], labels,
                                                max_dimension=self.max_rep_dimension)
                    # Here we use R as the conjugation relation. Its square is
                    # the Frobenius–Schur sign; the total sign of a real field
                    # is +1, so the tensor product is its own inverse.
                    scalar = sum(a*b[0] for a, b in zip(matrix[0], matrix))
                    pairs.append((matrix, scalar))
                else:
                    pairs.append(_adjoint_action_intertwiner(self.representation(field_id, group_id), self.max_entries))
            scale = _positive_sqrt(prod(square for _, square in pairs))
            matrices = [matrix for matrix, _ in pairs]
            if matrices and scale != 1:
                matrices[0] = tuple(tuple(value / scale for value in row) for row in matrices[0])
            self._reality[field_id] = tuple(matrices)
        return self._reality[field_id]

    def _invariants(self, name, labels, reps, kind):
        key = (name, labels)
        if key not in self._factor_bases:
            solver = _finite_basis if kind == "finite" else _lie_basis
            self._factor_bases[key] = solver(reps, self.max_components, self.max_entries)
        return self._factor_bases[key]

    def _canonical(self, components):
        fermions = [entry for entry in components if self.fields[entry[0]]["statistics"] == "fermion"]
        if len(set(fermions)) != len(fermions):
            return (), 0
        sign = (-1) ** sum(left > right for i, left in enumerate(fermions) for right in fermions[i + 1:])
        return tuple(sorted(components)), sign

    def basis(self, factors, expected_count=None, *, max_weights=20000):
        """Return invariant polynomials, verifying their rank against the count."""
        from .generators import lie_representation

        if expected_count is None:
            record = validate_monomial(self.model, factors, max_weights=max_weights)
            factors = record["factors"]
            expected_count = record["invariant_count"]
        factors = tuple(sorted(factors))
        if type(expected_count) is not int or expected_count < 0:
            raise ValueError("The expected invariant count must be a nonnegative integer.")
        if not expected_count:
            return []
        if not factors:
            if expected_count == 1:
                return [{(): Fraction(1)}]
            raise ArithmeticError("The constant monomial has precisely one independent invariant.")
        fields = [self.fields[name] for name in factors]
        if not _charged_singlet_possible([(self.fields[name], count) for name, count in Counter(factors).items()],
                                         self.model["groups"]):
            raise ArithmeticError("An operator with a nonzero expected count violates an Abelian selection rule.")
        choices = []
        for chirality in range(2):
            spins = tuple(int(2 * Fraction(field["lorentz"][chirality])) for field in fields)
            reps = [lie_representation("A", 1, (spin,), max_dimension=self.max_rep_dimension)
                    for spin in spins]
            choices.append(self._invariants(("lorentz", chirality), spins, reps, "lie"))
        for group_id, group in self.groups.items():
            if group["kind"] in {"u1", "cyclic"}:
                # The independent character count has already checked the total charges.
                choices.append([{(0,) * len(factors): Fraction(1)}])
                continue
            reps = [self.representation(name, group_id) for name in factors]
            values = [self.fields[name.removeprefix("~")]["representations"][group_id] for name in factors]
            labels = tuple((name.startswith("~"), tuple(value) if isinstance(value, list) else value)
                           for name, value in zip(factors, values))
            choices.append(self._invariants(("internal", group_id), labels, reps, reps[0].kind))
        independent = _IndependentVectors(self.max_entries)
        basis = []
        flavours = [range(field["flavours"]) for field in fields]
        work = 0
        for contractions in product(*choices):
            per_polynomial = prod(len(item) for item in contractions)
            for assignments in product(*flavours):
                work += per_polynomial
                if work > self.max_entries:
                    raise ResourceLimit(f"Operator projection exceeded {self.max_entries} component products.")
                polynomial = {}
                for entries in product(*(tensor.items() for tensor in contractions)):
                    components = [(name, assignments[slot], *(entry[0][slot] for entry in entries))
                                  for slot, name in enumerate(factors)]
                    monomial, sign = self._canonical(components)
                    if sign:
                        _add(polynomial, monomial, sign * prod(entry[1] for entry in entries))
                if independent.include(polynomial):
                    basis.append(polynomial)
                    if len(basis) > expected_count:
                        raise ArithmeticError(f"Explicit operators exceed the independent count for {list(factors)}.")
        if len(basis) != expected_count:
            raise ArithmeticError(f"Explicit basis rank for {list(factors)} is {len(basis)}, expected {expected_count}.")
        return basis

    def _conjugate_component(self, component):
        name, flavour, left, right, *indices = component
        if self.fields[name]["reality"] != "real":
            yield (self.conjugates[name], flavour, right, left, *indices), Fraction(1)
            return
        rows = [((j, value) for j, value in enumerate(matrix[index]) if value)
                for matrix, index in zip(self.reality_factors(name), indices)]
        for selection in product(*rows):
            yield (name, flavour, right, left, *(item[0] for item in selection)), prod(item[1] for item in selection)

    def conjugate(self, polynomial):
        result = {}
        work = 0
        for monomial, coefficient in polynomial.items():
            choices = tuple(tuple(self._conjugate_component(component)) for component in reversed(monomial))
            work += prod(map(len, choices))
            if work > self.max_entries:
                raise ResourceLimit("Hermitian conjugation exceeded the component product budget.")
            for selection in product(*choices):
                new_key, sign = self._canonical([item[0] for item in selection])
                if sign:
                    _add(result, new_key, sign * _conjugate(coefficient) * prod(item[1] for item in selection))
        return result

    def hermitian_basis(self, basis):
        """Fix the involution on a self-conjugate monomial space."""
        independent = _IndependentVectors(self.max_entries)
        result = []
        for polynomial in basis:
            opposite = self.conjugate(polynomial)
            if self.conjugate(opposite) != polynomial:
                raise ArithmeticError("The operator conjugation is not an involution.")
            for sign, multiplier in ((1, Fraction(1, 2)), (-1, Cyclotomic.root(4, 1) / 2)):
                candidate = {monomial: multiplier * value for monomial, value in polynomial.items()}
                for monomial, coefficient in opposite.items():
                    _add(candidate, monomial, sign * multiplier * coefficient)
                if independent.include(candidate):
                    if self.conjugate(candidate) != candidate:
                        raise ArithmeticError("The reconstructed Hermitian operator failed conjugation.")
                    result.append(candidate)
        if len(result) != len(basis):
            raise ArithmeticError("The exact Hermitian basis did not retain the expected real dimension.")
        return result

    @staticmethod
    def serialize(polynomial):
        return [{"coefficient": encode_exact(value), "components": [list(component) for component in monomial]}
                for monomial, value in sorted(polynomial.items())]
