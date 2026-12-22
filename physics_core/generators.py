# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact matrices for field components in a fixed highest-weight basis."""

from collections import defaultdict
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from math import gcd

from .finite import Cyclotomic, FiniteGroup
from .lie import LieGroup, ResourceLimit


def _transpose(matrix):
    return tuple(zip(*matrix))


def _conjugate_matrix(matrix):
    return tuple(tuple(value.conjugate() for value in row) for row in matrix)


def _negative(matrix):
    return tuple(tuple(-value for value in row) for row in matrix)


def _diagonal(values):
    values = tuple(values)
    return tuple(tuple(value if i == j else 0 for j in range(len(values)))
                 for i, value in enumerate(values))


def _add_scaled(target, source, scale):
    if scale:
        for index, coefficient in source.items():
            value = target.get(index, 0) + scale * coefficient
            if value:
                target[index] = value
            else:
                target.pop(index, None)


def _apply(columns, vector):
    result = {}
    for index, coefficient in vector.items():
        _add_scaled(result, columns[index], coefficient)
    return result


def _dense(columns):
    return tuple(tuple(column.get(i, 0) for column in columns) for i in range(len(columns)))


def _columns(matrix):
    return tuple({i: entry for i, entry in enumerate(column) if entry}
                 for column in zip(*matrix))


def _commutator(left, right):
    columns = []
    for right_column, left_column in zip(right, left):
        result = _apply(left, right_column)
        _add_scaled(result, _apply(right, left_column), -1)
        columns.append(result)
    return tuple(columns)


@dataclass(frozen=True)
class Representation:
    """Matrices on component columns, with a positive invariant Hermitian form.

    A simple Lie representation has E_i, F_i, H_i in each adjacent triple.
    Its exact Hermitian form makes E_i and F_i adjoints of each other, with
    H_i self-adjoint. The coordinates need not be orthonormal.
    """

    kind: str
    generator_names: tuple
    generators: tuple
    metric: tuple
    weights: tuple = ()
    family: str | None = None
    rank: int | None = None

    @property
    def dimension(self):
        return len(self.metric)

    def conjugate(self):
        """Action on the entrywise complex conjugates of the field components."""
        if self.family:
            generators = tuple(_negative(_conjugate_matrix(self.generators[3*i+j]))
                               for i in range(self.rank) for j in (1, 0, 2))
        elif self.kind == "lie":
            generators = tuple(_negative(_conjugate_matrix(g)) for g in self.generators)
        else:
            generators = tuple(_conjugate_matrix(g) for g in self.generators)
        weights = tuple(tuple(-entry for entry in weight) for weight in self.weights)
        return Representation(self.kind, self.generator_names, generators,
                              _conjugate_matrix(self.metric), weights, self.family, self.rank)

    def dual(self):
        """Action on covectors dual to the component basis."""
        if not self.family:
            # For finite/abelian representations the invariant metric, rather
            # than entrywise conjugation alone, identifies a covector basis.
            raise ValueError("Use conjugate() for finite or abelian field components.")
        generators = tuple(_negative(_transpose(g)) for g in self.generators)
        metric = _diagonal(Fraction(1, self.metric[i][i]) for i in range(self.dimension))
        weights = tuple(tuple(-entry for entry in weight) for weight in self.weights)
        return Representation("lie", self.generator_names, generators, metric, weights,
                              self.family, self.rank)

    def full_generators(self, *, max_entries=4_000_000):
        """Return (name, matrix) pairs for an aligned Cartan and paired root basis."""
        if not self.family:
            return tuple(zip(self.generator_names, self.generators))
        algebra = LieGroup(self.family, self.rank)
        entries = (self.rank + 2*algebra.positive_root_count) * self.dimension**2
        if entries > max_entries:
            raise ResourceLimit(f"Full {self.family}{self.rank} basis needs {entries} entries, above {max_entries}.")
        return tuple((name, _dense(columns)) for name, columns in self._full_columns())

    def full_sparse_generators(self, *, max_entries=4_000_000):
        """Return aligned (name, {(row, col): coefficient}) generator pairs."""
        entries = 0
        result = []
        for name, columns in self._full_columns():
            sparse = {(i, j): value for j, column in enumerate(columns) for i, value in column.items()}
            entries += len(sparse)
            if entries > max_entries:
                raise ResourceLimit(f"Full sparse generator basis exceeds {max_entries} stored entries.")
            result.append((name, sparse))
        return tuple(result)

    def _full_columns(self):
        if not self.family:
            for name, matrix in zip(self.generator_names, self.generators):
                yield name, _columns(matrix)
            return
        algebra = LieGroup(self.family, self.rank)
        for i in range(self.rank):
            yield self.generator_names[3*i+2], _columns(self.generators[3*i+2])
        positive, negative = {}, {}
        roots = set(algebra.positive_roots)
        for root in algebra.positive_roots:
            if sum(root) == 1:
                i = root.index(1)
                positive[root] = _columns(self.generators[3*i])
                negative[root] = _columns(self.generators[3*i+1])
            else:
                i, previous = next((i, predecessor) for i, coefficient in enumerate(root) if coefficient
                                   and (predecessor := tuple(x-int(j == i) for j, x in enumerate(root))) in roots)
                simple = tuple(int(i == j) for j in range(self.rank))
                positive[root] = _commutator(positive[simple], positive[previous])
                negative[root] = _commutator(negative[previous], negative[simple])
            suffix = "_".join(map(str, root))
            yield "E_"+suffix, positive[root]
            yield "F_"+suffix, negative[root]


def _extend_basis(algebra, highest, expected):
    """Build a weight basis with diagonal contravariant (Shapovalov) form.

    Start at the highest vector. At each height, apply all F_i to the
    previous layer and project using E_i=F_i^†. The E_i action on a candidate
    follows from E_i F_j = F_j E_i + delta_ij H_i. All matrices and norms
    remain rational because normalization is deferred.
    """
    rank = algebra.rank
    weights, norms = [highest], [Fraction(1)]
    up = [[{}] for _ in range(rank)]
    down = [[{}] for _ in range(rank)]
    layer = [0]
    while layer:
        children = defaultdict(list)
        for state in layer:
            for i, root in enumerate(algebra.cartan):
                weight = tuple(value-shift for value, shift in zip(weights[state], root))
                children[weight].append((i, state))
        layer = []
        for weight, candidates in children.items():
            selected = []
            for i, state in candidates:
                actions = [_apply(down[i], up[j][state]) for j in range(rank)]
                _add_scaled(actions[i], {state: weights[state][i]}, 1)
                expansion = down[i][state]
                for j, parent, child in selected:
                    inner = norms[parent] * actions[j].get(parent, 0)
                    coefficient = inner / norms[child]
                    if coefficient:
                        expansion[child] = coefficient
                        for k in range(rank):
                            _add_scaled(actions[k], up[k][child], -coefficient)
                norm = norms[state] * actions[i].get(state, 0)
                if norm < 0:
                    raise ArithmeticError("A highest-weight module acquired a negative norm.")
                if not norm:
                    if any(actions):
                        raise ArithmeticError("A null descendant has a nonzero raising action.")
                    continue
                child = len(weights)
                if child >= expected:
                    raise ArithmeticError("Explicit representation exceeded its Weyl dimension.")
                expansion[child] = Fraction(1)
                selected.append((i, state, child))
                layer.append(child)
                weights.append(weight)
                norms.append(norm)
                for j, action in enumerate(actions):
                    up[j].append(action)
                    down[j].append({})
    if len(weights) != expected:
        raise ArithmeticError(f"Explicit representation dimension {len(weights)} differs from Weyl dimension {expected}.")
    for i in range(rank):
        for column, action in enumerate(down[i]):
            if any(norms[row]*value != norms[column]*up[i][row].get(column, 0) for row, value in action.items()):
                raise ArithmeticError("Explicit Lie action failed the invariant metric check.")
        for column, action in enumerate(up[i]):
            if any(norms[row]*value != norms[column]*down[i][row].get(column, 0) for row, value in action.items()):
                raise ArithmeticError("Explicit Lie action failed the invariant metric check.")
    return weights, norms, up, down


@lru_cache(maxsize=128)
def _lie_representation(family, rank, labels, dimension):
    algebra = LieGroup(family, rank)
    weights, norms, up, down = _extend_basis(algebra, labels, dimension)
    matrices, names = [], []
    for i in range(rank):
        names.extend((f"E_{i}", f"F_{i}", f"H_{i}"))
        matrices.extend((_dense(up[i]), _dense(down[i]), _diagonal(weight[i] for weight in weights)))
    return Representation("lie", tuple(names), tuple(matrices), _diagonal(norms), tuple(weights), family, rank)


def lie_representation(family, rank, labels, *, max_dimension=128):
    """Construct a finite-dimensional irrep of any supported simple algebra."""
    if type(max_dimension) is not int or max_dimension < 1:
        raise ValueError("max_dimension must be a positive integer.")
    algebra = LieGroup(family, rank)
    labels = algebra._labels(labels)
    dimension = 1 if not any(labels) else algebra.dimension(labels)
    if dimension > max_dimension:
        raise ResourceLimit(f"{algebra.family}{rank} {labels} has {dimension} components, above max_dimension={max_dimension}.")
    if (3*rank+1)*dimension**2 > 2_000_000:
        raise ResourceLimit("The dense simple-generator matrices exceed 2,000,000 entries.")
    return _lie_representation(algebra.family, rank, labels, dimension)


@lru_cache(maxsize=64)
def _lie_reality_matrix(family, rank, labels, dimension):
    algebra = LieGroup(family, rank)
    if algebra.conjugate(labels) != labels:
        raise ValueError("A non-self-conjugate Lie representation has no reality matrix.")
    rep = _lie_representation(family, rank, labels, dimension)
    up = [_columns(rep.generators[3*i]) for i in range(rank)]
    down = [_columns(rep.generators[3*i+1]) for i in range(rank)]
    weight = labels
    lowest = {0: Fraction(1)}
    while any(value > 0 for value in weight):
        i = next(i for i, value in enumerate(weight) if value > 0)
        length = weight[i]
        for step in range(1, length+1):
            lowest = {index: value/step for index, value in _apply(down[i], lowest).items()}
        weight = tuple(value-length*shift for value, shift in zip(weight, algebra.cartan[i]))
    if not lowest or weight != tuple(-x for x in labels):
        raise ArithmeticError("The reality-map seed did not reach the lowest weight.")

    # Every descendant basis vector is the last entry in at least one
    # lowering column. This lets J F_i = -E_i J propagate the image of the
    # highest vector, with already constructed images for the other entries.
    parents = {}
    for i, generator in enumerate(down):
        for parent, column in enumerate(generator):
            if column:
                child = max(column)
                parents.setdefault(child, (i, parent, column))
    images = [lowest]
    for child in range(1, dimension):
        i, parent, column = parents[child]
        vector = {index: -value for index, value in _apply(up[i], images[parent]).items()}
        for index, coefficient in column.items():
            if index != child:
                _add_scaled(vector, images[index], -coefficient)
        images.append({index: value/column[child] for index, value in vector.items()})

    indicator = _apply(images, images[0]).get(0)
    if indicator not in (-1, 1):
        raise ArithmeticError("A normalized reality matrix must square to +I or -I.")
    for i in range(dimension):
        if _apply(images, images[i]) != {i: indicator}:
            raise ArithmeticError("Reality-matrix square was inconsistent across the representation.")
        for j in range(rank):
            lhs = _apply(up[j], images[i])
            _add_scaled(lhs, _apply(images, down[j][i]), 1)
            if lhs:
                raise ArithmeticError("Reality matrix failed the compact intertwiner check.")
    return _dense(images)


def lie_reality_matrix(family, rank, labels, *, max_dimension=128):
    """Return R in the normalized antilinear structure Jv=R·conjugate(v).

    For a self-conjugate irrep, J preserves the invariant Hermitian form
    and squares to the Frobenius-Schur sign. The matrix R is rational in
    the component basis used by lie_representation().
    """
    rep = lie_representation(family, rank, labels, max_dimension=max_dimension)
    return _lie_reality_matrix(rep.family, rank, rep.weights[0], rep.dimension)


def _matmul(left, right):
    return tuple(tuple(sum(a*b for a, b in zip(row, col) if a and b)
                       for col in zip(*right)) for row in left)


@lru_cache(maxsize=64)
def _finite_representation(order, catalog_id, labels, data_file, max_dimension):
    group = FiniteGroup(order, catalog_id, data_path=data_file)
    dimension = group.dimensions[group.validate_irrep(labels)-1]
    if dimension > max_dimension:
        raise ResourceLimit(f"Finite representation has {dimension} components, above max_dimension={max_dimension}.")
    matrices = group.generator_matrices(labels)
    words = group.record["Matrices"][3]
    if len(words) != order:
        raise ValueError("Finite generator data need one word for each group element.")
    if order*dimension**2 > 1_000_000:
        raise ResourceLimit("Finite invariant metric averaging exceeds 1,000,000 entries.")
    identity = _diagonal([1]*dimension)
    products = {(): identity}
    total = [[0]*dimension for _ in range(dimension)]
    for word in words:
        prefix = ()
        for i in word:
            if type(i) is not int or not 1 <= i <= len(matrices):
                raise ValueError("Invalid generator index in finite group element word.")
            key = prefix + (i,)
            if key not in products:
                products[key] = _matmul(products[prefix], matrices[i-1])
            prefix = key
        matrix = products[prefix]
        gram = _matmul(_transpose(_conjugate_matrix(matrix)), matrix)
        for i, row in enumerate(gram):
            for j, value in enumerate(row):
                total[i][j] += value
    metric = tuple(tuple(value * Fraction(1, order) for value in row) for row in total)
    for matrix in matrices:
        reflected = _matmul(_transpose(_conjugate_matrix(matrix)), _matmul(metric, matrix))
        if reflected != metric:
            raise ArithmeticError("Finite group matrices failed the invariant metric check.")
    return Representation("finite", tuple(f"g_{i}" for i in range(len(matrices))), matrices, metric)


def factor_representation(group, labels, *, max_dimension=128):
    """Construct the action for a normalized schema group factor."""
    if type(max_dimension) is not int or max_dimension < 1:
        raise ValueError("max_dimension must be a positive integer.")
    kind = group["kind"]
    if kind == "lie":
        return lie_representation(group["family"], group["rank"], labels, max_dimension=max_dimension)
    if kind == "finite":
        representation = (_finite_representation if group.get("data_file") is None
                          else _finite_representation.__wrapped__)
        return representation(group["order"], group["catalog_id"], labels,
                              group.get("data_file"), max_dimension)
    if kind == "u1":
        return Representation("lie", ("Q",), (((Fraction(labels),),),), ((1,),))
    if kind == "cyclic":
        divisor = gcd(group["order"], labels)
        order = group["order"]//divisor
        if order > 512:
            raise ResourceLimit(f"Explicit cyclic phase needs a conductor of {order}, above 512.")
        phase = Cyclotomic.root(order, labels//divisor)
        return Representation("finite", ("g_0",), (((phase,),),), ((1,),))
    raise ValueError(f"Unsupported group kind {kind!r}.")
