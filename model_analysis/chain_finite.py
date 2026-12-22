# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact embeddings, restrictions and fixed spaces for finite symmetry products.

Elements use the same catalogue positions as ``discrete_stabilizer``.  The
automatic search enumerates injective homomorphisms by generator images; a
cutoff never becomes a statement that no embedding exists.
"""

from __future__ import annotations

from collections import deque
from fractions import Fraction
from itertools import product
from math import prod

from physics_core.finite import Cyclotomic, FiniteGroup
from physics_core.lie import ResourceLimit
from .stabilizer import real_equations, real_nullspace
from physics_core.tensors import decode_exact, encode_exact


class _Budget:
    def __init__(self, maximum):
        if type(maximum) is not int or maximum < 1:
            raise ValueError('A finite-chain resource budget must be a positive integer.')
        self.maximum, self.used = maximum, 0

    def spend(self, count=1):
        self.used += count
        if self.used > self.maximum:
            raise ResourceLimit(f'Finite-chain operations exceed max_operations={self.maximum}.')


def _finite_groups(groups):
    return [group for group in groups if group['kind'] in ('finite', 'cyclic')]


class FiniteProduct:
    """A finite direct product, certified through its right regular action."""

    def __init__(self, groups, *, max_elements=4096, max_operations=2_000_000):
        if type(max_elements) is not int or max_elements < 1:
            raise ValueError('max_elements must be a positive integer.')
        self.groups = _finite_groups(groups)
        if len({g['id'] for g in self.groups}) != len(self.groups):
            raise ValueError('Finite factor IDs must be distinct.')
        self.order = prod(group['order'] for group in self.groups)
        if self.order > max_elements:
            raise ResourceLimit(f'Finite product order {self.order} exceeds max_elements={max_elements}.')
        self.elements = tuple(product(*(range(group['order']) for group in self.groups)))
        self.positions = {element: i for i, element in enumerate(self.elements)}
        self.factors = []
        budget = _Budget(max_operations)
        for group in self.groups:
            order = group['order']
            if group['kind'] == 'cyclic':
                self.factors.append({'identity': 0, 'generators': (1,) if order > 1 else (),
                                     'group': None, 'words': None, 'right': None})
                continue
            finite = FiniteGroup(order, group['catalog_id'], data_path=group.get('data_file'))
            payload = finite.record.get('Matrices')
            if not payload or len(payload) < 4:
                raise ValueError(f"Finite factor {group['id']} needs catalogue words and Cayley transitions.")
            if (len(payload[2]) != order or any(type(x) is not int or not 1 <= x <= len(finite.class_sizes)
                                               for x in payload[2])):
                raise ValueError('Finite element conjugacy-class indices are invalid.')
            words = tuple(tuple(word) for word in payload[3])
            if len(words) != order or len(set(words)) != order or () not in words:
                raise ValueError('Finite catalogue element words are invalid.')
            identity = words.index(())
            transitions = payload[1]
            generators = len(transitions[0]) if transitions else 0
            if (len(transitions) != order or any(len(row) != generators for row in transitions)
                    or any(type(x) is not int or not 1 <= x <= order for row in transitions for x in row)
                    or any(type(x) is not int or not 1 <= x <= generators for word in words for x in word)):
                raise ValueError('Finite Cayley generator transitions are invalid.')
            right = tuple(tuple(x-1 for x in row) for row in transitions)
            if any(len({row[j] for row in right}) != order for j in range(generators)):
                raise ValueError('A finite generator must permute all group elements.')
            actions = []
            for word in words:
                image = list(range(order))
                for generator in word:
                    budget.spend(order)
                    image = [right[x][generator-1] for x in image]
                actions.append(tuple(image))
            if any(action[identity] != i for i, action in enumerate(actions)):
                raise ValueError('Finite words disagree with the Cayley element enumeration.')
            for a in range(order):
                for j in range(generators):
                    budget.spend(order)
                    if actions[right[a][j]] != tuple(right[x][j] for x in actions[a]):
                        raise ValueError('Finite Cayley transitions fail the regular-action group relations.')
            self.factors.append({'identity': identity, 'generators': right[identity],
                                 'group': finite, 'words': words, 'right': right,
                                 'actions': tuple(actions), 'classes': tuple(x-1 for x in payload[2])})
        self.identity = tuple(factor['identity'] for factor in self.factors)
        self.generators = []
        for slot, factor in enumerate(self.factors):
            for generator in factor['generators']:
                element = list(self.identity)
                element[slot] = generator
                element = tuple(element)
                if element != self.identity and element not in self.generators:
                    self.generators.append(element)
        self._orders = {}

    def multiply(self, left, right):
        result = []
        for a, b, group, data in zip(left, right, self.groups, self.factors):
            result.append((a+b) % group['order'] if group['kind'] == 'cyclic' else data['actions'][b][a])
        return tuple(result)

    def element_order(self, element, budget=None):
        if element not in self._orders:
            current = self.identity
            for order in range(1, self.order+1):
                if budget is not None:
                    budget.spend()
                current = self.multiply(current, element)
                if current == self.identity:
                    self._orders[element] = order
                    break
            else:
                raise ArithmeticError('Finite element order exceeds the parent order.')
        return self._orders[element]

    def character(self, representations, element):
        value = Fraction(1)
        for group, data, item in zip(self.groups, self.factors, element):
            label = representations[group['id']]
            if group['kind'] == 'cyclic':
                value *= Cyclotomic.root(group['order'], label*item)
            else:
                data['group'].validate_irrep(label)
                value *= data['group'].characters[label-1][data['classes'][item]]
        return value

    def irreps(self):
        labels = [range(group['order']) if group['kind'] == 'cyclic'
                  else range(1, len(data['group'].dimensions)+1)
                  for group, data in zip(self.groups, self.factors)]
        for values in product(*labels):
            representations = {group['id']: label for group, label in zip(self.groups, values)}
            dimension = prod(1 if group['kind'] == 'cyclic' else data['group'].dimensions[label-1]
                             for group, data, label in zip(self.groups, self.factors, values))
            yield representations, dimension


def _role_allowed(parent, target, source, image):
    roles = {group.get('role', 'global') for group, entry, identity in zip(target.groups, source, target.identity)
             if entry != identity}
    return all(entry == identity or group.get('role', 'global') in roles
               for group, entry, identity in zip(parent.groups, image, parent.identity))


def _extend(parent, target, generators, images, budget):
    mapping = {target.identity: parent.identity}
    reverse = {parent.identity: target.identity}
    queue = deque([target.identity])
    while queue:
        source = queue.popleft()
        for generator, image in zip(generators, images):
            budget.spend(2)
            child = target.multiply(source, generator)
            value = parent.multiply(mapping[source], image)
            if child in mapping:
                if mapping[child] != value:
                    return None
            elif value in reverse:
                return None
            else:
                mapping[child], reverse[value] = value, child
                queue.append(child)
    return mapping


def _record(parent, target, mapping, generators):
    return {'parent_factors': [group['id'] for group in parent.groups],
            'target_factors': [group['id'] for group in target.groups],
            'parent_order': parent.order, 'target_order': target.order,
            'target_elements': [list(x) for x in target.elements],
            'element_images': [list(mapping[x]) for x in target.elements],
            'generator_images': [{'target_element': list(x), 'parent_element': list(mapping[x])} for x in generators],
            'verified': True, 'scope': 'Injective homomorphism of the declared finite products; continuous-factor compensation is outside this embedding.'}


def _validate_images(parent, target, images, budget):
    if (not isinstance(images, (list, tuple)) or len(images) != target.order
            or any(not isinstance(row, (list, tuple)) or len(row) != len(parent.groups)
                   or any(type(x) is not int or not 0 <= x < group['order'] for x, group in zip(row, parent.groups))
                   for row in images)):
        raise ValueError('Finite element_images must give one valid parent-product tuple per target-product element.')
    mapping = dict(zip(target.elements, map(tuple, images)))
    if mapping[target.identity] != parent.identity or len(set(mapping.values())) != target.order:
        raise ValueError('The supplied finite map must preserve identity and be injective.')
    for generator in target.generators:
        if not _role_allowed(parent, target, generator, mapping[generator]):
            raise ValueError('Finite embeddings must preserve gauge/global factor roles.')
    # Checking all source elements against a generating set proves all products.
    for source in target.elements:
        for generator in target.generators:
            budget.spend(2)
            if mapping[target.multiply(source, generator)] != parent.multiply(mapping[source], mapping[generator]):
                raise ValueError('Supplied finite element images fail a multiplication relation.')
    return mapping


def finite_embedding_candidates(uv_groups, ir_groups, *, element_images=None,
                                max_elements=4096, max_candidates=32,
                                max_search_nodes=100000, max_operations=2_000_000):
    """Enumerate or verify finite-product embeddings, including diagonal ones."""
    for name, value in [('max_candidates', max_candidates), ('max_search_nodes', max_search_nodes)]:
        if type(value) is not int or value < 1:
            raise ValueError(f'{name} must be a positive integer.')
    budget = _Budget(max_operations)
    parent = FiniteProduct(uv_groups, max_elements=max_elements, max_operations=max_operations)
    target = FiniteProduct(ir_groups, max_elements=max_elements, max_operations=max_operations)
    if element_images is not None:
        mapping = _validate_images(parent, target, element_images, budget)
        return {'status': 'complete', 'search_exhausted': True,
                'candidates': [_record(parent, target, mapping, target.generators)],
                'search_nodes': 0, 'diagnostics': []}
    if parent.order % target.order:
        return {'status': 'complete', 'search_exhausted': True, 'candidates': [], 'search_nodes': 0,
                'diagnostics': ['Target finite order does not divide the parent finite order.']}
    generators, known = [], {target.identity}
    for generator in target.generators:
        if generator not in known:
            generators.append(generator)
            known = set(_extend(target, target, generators, generators, budget))
    choices = []
    try:
        for generator in generators:
            target_order = target.element_order(generator, budget)
            choices.append([element for element in parent.elements
                            if _role_allowed(parent, target, generator, element)
                            and parent.element_order(element, budget) == target_order])
    except ResourceLimit as error:
        return {'status': 'inconclusive', 'search_exhausted': False, 'candidates': [],
                'search_nodes': 0, 'operations': budget.used, 'diagnostics': [str(error)]}
    candidates, nodes, truncated = [], 0, False

    def recurse(images):
        nonlocal nodes, truncated
        if len(images) == len(generators):
            mapping = _extend(parent, target, generators, images, budget)
            if mapping is not None and len(mapping) == target.order:
                if len(candidates) >= max_candidates:
                    truncated = True
                    return
                candidates.append(_record(parent, target, mapping, generators))
            return
        for image in choices[len(images)]:
            nodes += 1
            if nodes > max_search_nodes:
                truncated = True
                return
            selected = images + [image]
            if _extend(parent, target, generators[:len(selected)], selected, budget) is not None:
                recurse(selected)
            if truncated:
                return
    try:
        recurse([])
    except ResourceLimit:
        truncated = True
    return {'status': 'inconclusive' if truncated else 'complete', 'search_exhausted': not truncated,
            'candidates': candidates, 'search_nodes': min(nodes, max_search_nodes),
            'operations': budget.used,
            'diagnostics': ['Finite embedding enumeration reached a resource limit; retained candidates are individually verified.'] if truncated else []}


def _checked_embedding(uv_groups, ir_groups, embedding, max_elements, max_operations):
    parent = FiniteProduct(uv_groups, max_elements=max_elements, max_operations=max_operations)
    target = FiniteProduct(ir_groups, max_elements=max_elements, max_operations=max_operations)
    if (embedding.get('parent_factors') != [g['id'] for g in parent.groups]
            or embedding.get('target_factors') != [g['id'] for g in target.groups]):
        raise ValueError('Finite embedding factor order does not match the supplied models.')
    mapping = _validate_images(parent, target, embedding.get('element_images'), _Budget(max_operations))
    return parent, target, mapping


def finite_restriction(field, uv_groups, ir_groups, embedding, *, max_elements=4096,
                       max_operations=2_000_000):
    """Restrict only the finite factors; continuous dimensions/flavours are external."""
    parent, target, mapping = _checked_embedding(uv_groups, ir_groups, embedding, max_elements, max_operations)
    budget = _Budget(max_operations)
    restricted = [parent.character(field['representations'], mapping[x]) for x in target.elements]
    branches = []
    for labels, dimension in target.irreps():
        value = Fraction(0)
        for element, character in zip(target.elements, restricted):
            budget.spend()
            value += character * target.character(labels, element).conjugate()
        value /= target.order
        multiplicity = value.as_integer() if isinstance(value, Cyclotomic) else value.numerator if value.denominator == 1 else None
        if multiplicity is None or multiplicity < 0:
            raise ArithmeticError('A finite restriction character has a non-integral or negative multiplicity.')
        if multiplicity:
            branches.append({'representations': labels, 'multiplicity': multiplicity, 'dimension': dimension})
    parent_dimension = parent.character(field['representations'], parent.identity)
    if sum(row['multiplicity']*row['dimension'] for row in branches) != parent_dimension:
        raise ArithmeticError('Finite restriction does not preserve the representation dimension.')
    return {'status': 'complete', 'branches': branches}


def _multiply_matrices(left, right, budget):
    result, rows = {}, {}
    for (j, k), value in right.items():
        rows.setdefault(j, []).append((k, value))
    for (i, j), value in left.items():
        for k, other in rows.get(j, []):
            budget.spend()
            result[i, k] = result.get((i, k), 0) + value*other
    return {key: value for key, value in result.items() if value}


def finite_element_action(field, field_basis, groups, element, *, max_entries=2_000_000):
    """Sparse action of a parent finite-product element on every internal slot."""
    finite_groups = _finite_groups(groups)
    if len(element) != len(finite_groups):
        raise ValueError('Finite element has the wrong number of parent factors.')
    positions = {group['id']: entry for group, entry in zip(finite_groups, element)}
    budget = _Budget(max_entries)
    result, total = {(0, 0): Fraction(1)}, 1
    for group, basis in zip(groups, field_basis['internal_factors']):
        dimension = basis['dimension']
        matrix = {(i, i): Fraction(1) for i in range(dimension)}
        if group['kind'] == 'cyclic':
            phase = Cyclotomic.root(group['order'], field['representations'][group['id']]*positions[group['id']])
            matrix = {(i, i): phase for i in range(dimension)}
        elif group['kind'] == 'finite':
            finite = FiniteGroup(group['order'], group['catalog_id'], data_path=group.get('data_file'))
            word = finite.record['Matrices'][3][positions[group['id']]]
            for generator in word:
                source = basis['generators'][generator-1]
                operator = {(i, j): decode_exact(value) for i, row in enumerate(source) for j, value in enumerate(row) if value}
                matrix = _multiply_matrices(matrix, operator, budget)
        budget.spend(len(result)*len(matrix))
        result = {(a*dimension+i, b*dimension+j): value*other
                  for (a, b), value in result.items() for (i, j), other in matrix.items() if value*other}
        total *= dimension
    return result, total


def finite_fixed_spaces(compiled, embedding, *, fields=None, continuous_target=None,
                        max_entries=2_000_000, max_elements=4096,
                        max_rep_dimension=128, max_gauge_generators=128):
    """Return exact real fixed spaces, suitable for bounded VEV sampling.

    Each direction is a sparse component list. Its coefficients may be complex,
    while its linear-combination coefficients are real. Flavour copies share
    the same internal fixed-space basis.
    """
    model = compiled['structured_input']
    groups = model['groups']
    ids = [g['id'] for g in _finite_groups(groups)]
    if embedding.get('parent_factors') != ids:
        raise ValueError('Finite embedding parent factors do not match the UV model.')
    images = embedding.get('generator_images')
    if not isinstance(images, list):
        raise ValueError('Finite fixed spaces need verified generator_images.')
    # Images are checked against the full element list to avoid a malformed
    # certificate claiming a different fixed subgroup.
    elements = embedding.get('element_images', [])
    if any(row.get('parent_element') not in elements for row in images):
        raise ValueError('A finite generator image is absent from its declared embedding.')
    parent = FiniteProduct(groups, max_elements=max_elements, max_operations=max_entries)
    if (not isinstance(elements, list) or any(not isinstance(x, list) or tuple(x) not in parent.positions for x in elements)
            or len({tuple(x) for x in elements}) != len(elements)):
        raise ValueError('A finite embedding must contain distinct valid parent element images.')
    image_generators = [tuple(row['parent_element']) for row in images]
    generated, pending = {parent.identity}, deque([parent.identity])
    budget = _Budget(max_entries)
    while pending:
        source = pending.popleft()
        for generator in image_generators:
            budget.spend()
            target = parent.multiply(source, generator)
            if target not in generated:
                generated.add(target)
                pending.append(target)
    if generated != {tuple(x) for x in elements}:
        raise ValueError('Finite generator images do not generate the declared image subgroup.')
    continuous_parent = continuous_basis = None
    if continuous_target is not None:
        from .stabilizer import ContinuousParent
        from .target_vev import _target_basis
        continuous_parent = ContinuousParent(compiled, max_rep_dimension=max_rep_dimension,
                                             max_gauge_generators=max_gauge_generators)
        if continuous_parent.omitted_factors:
            raise ResourceLimit('Joint finite/continuous fixed spaces need every parent continuous generator.')
        continuous_basis = _target_basis(continuous_parent, continuous_target, max_entries)
    basis_by_field = {row['field']: row for row in compiled['field_basis']}
    selected = [row['id'] for row in model['fields'] if row['lorentz'] == ['0', '0']] if fields is None else fields
    if not isinstance(selected, list) or len(set(selected)) != len(selected):
        raise ValueError('Finite VEV fields must list distinct scalar IDs.')
    field_by_id = {row['id']: row for row in model['fields']}
    output = []
    imaginary = Cyclotomic.root(4, 1)
    for name in selected:
        field = field_by_id.get(name)
        if field is None or field['lorentz'] != ['0', '0'] or field['statistics'] != 'boson':
            raise ValueError(f'Finite VEV field {name} must be a Lorentz scalar.')
        if name not in basis_by_field:
            raise ResourceLimit(f'Finite VEV field {name} lacks a compiled component basis.')
        basis = basis_by_field[name]
        dimensions = tuple(row['dimension'] for row in basis['internal_factors'])
        size = prod(dimensions)
        if 2*size > max_entries:
            raise ResourceLimit('Finite fixed-space coordinate count exceeds the entry budget.')
        equations, entries = [], 0
        # With continuous constraints, first parameterize their exact real
        # fixed subspace (including reality), then impose finite constraints on
        # its real coefficients.  This is an intersection, not two separate
        # candidate lists whose sum could violate either symmetry.
        if continuous_parent is not None:
            from .target_vev import _fixed_vectors
            continuous_vectors, strides = _fixed_vectors(
                continuous_parent, name, continuous_basis, dimensions, basis['reality_factors'], max_entries)
            count = len(continuous_vectors)
            for image in images:
                matrix, _ = finite_element_action(field, basis, groups, image['parent_element'], max_entries=max_entries)
                rows = {}
                for column, vector in enumerate(continuous_vectors):
                    residual = {position: -value for position, value in vector.items()}
                    for (i, j), value in matrix.items():
                        if j in vector:
                            residual[i] = residual.get(i, 0) + value*vector[j]
                    for position, value in residual.items():
                        if value:
                            rows.setdefault(position, {})[column] = value
                for row in rows.values():
                    for real in real_equations(row):
                        entries += len(real)
                        if entries > max_entries:
                            raise ResourceLimit('Joint finite/continuous fixed constraints exceed the entry budget.')
                        equations.append(real)
            kernel = real_nullspace(equations, count, max_entries=max_entries)
            directions = []
            for coefficients in kernel:
                combined = {}
                for column, scale in coefficients.items():
                    for position, value in continuous_vectors[column].items():
                        combined[position] = combined.get(position, 0) + scale*value
                directions.append([{'indices': [(index//stride) % dimension for stride, dimension in zip(strides, dimensions)],
                                    'coefficient': encode_exact(value)} for index, value in sorted(combined.items()) if value])
            output.append({'field': name, 'flavours': field['flavours'], 'dimensions': list(dimensions),
                           'real_dimension_per_flavour': len(directions), 'directions': directions})
            continue
        for image in images:
            matrix, count = finite_element_action(field, basis, groups, image['parent_element'], max_entries=max_entries)
            if count != size:
                raise ArithmeticError('Finite fixed-space action has the wrong dimension.')
            rows = [{i: -Fraction(1), size+i: -imaginary} for i in range(size)]
            for (i, j), value in matrix.items():
                rows[i][j] = rows[i].get(j, 0) + value
                rows[i][size+j] = rows[i].get(size+j, 0) + imaginary*value
            for row in rows:
                for real in real_equations(row):
                    entries += len(real)
                    if entries > max_entries:
                        raise ResourceLimit('Finite fixed-space constraints exceed the entry budget.')
                    equations.append(real)
        reality = basis['reality_factors']
        if reality is not None:
            matrix = {(0, 0): Fraction(1)}
            for factor in reality:
                dimension = len(factor)
                factor = {(i, j): decode_exact(value) for i, row in enumerate(factor) for j, value in enumerate(row) if value}
                if len(matrix)*len(factor)+entries > max_entries:
                    raise ResourceLimit('Finite reality constraint exceeds the entry budget.')
                matrix = {(a*dimension+i, b*dimension+j): value*other
                          for (a, b), value in matrix.items() for (i, j), other in factor.items() if value*other}
            rows = [{i: Fraction(1), size+i: -imaginary} for i in range(size)]
            for (i, j), value in matrix.items():
                rows[i][j] = rows[i].get(j, 0) - value
                rows[i][size+j] = rows[i].get(size+j, 0) - imaginary*value
            for row in rows:
                for real in real_equations(row):
                    entries += len(real)
                    if entries > max_entries:
                        raise ResourceLimit('Finite reality constraints exceed the entry budget.')
                    equations.append(real)
        nullspace = real_nullspace(equations, 2*size, max_entries=max_entries)
        strides = [prod(dimensions[j+1:]) for j in range(len(dimensions))]
        directions = []
        for vector in nullspace:
            combined = {}
            for index, value in vector.items():
                position = index % size
                combined[position] = combined.get(position, 0) + (value if index < size else imaginary*value)
            directions.append([{'indices': [(index//stride) % dimension for stride, dimension in zip(strides, dimensions)],
                                 'coefficient': encode_exact(value)} for index, value in sorted(combined.items()) if value])
        output.append({'field': name, 'flavours': field['flavours'], 'dimensions': list(dimensions),
                       'real_dimension_per_flavour': len(directions), 'directions': directions})
    return {'status': 'complete', 'fixed_spaces': output,
            'scope': ('Joint continuous and finite fixed vectors, with the parent scalar reality constraints.'
                      if continuous_target is not None else
                      'Vectors fixed by finite generator images, with the parent scalar reality constraints. Continuous constraints must be intersected separately.')}
