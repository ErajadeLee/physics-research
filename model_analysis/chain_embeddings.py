# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Verified regular Lie-algebra embeddings for bounded UV-to-IR searches.

Automatic candidates use induced Dynkin subdiagrams. Explicit regular root
systems may use any parent roots. Failure in this family is not a theorem
that no subgroup embedding exists, and global group quotients are not inferred.
"""

from __future__ import annotations

from fractions import Fraction
from itertools import product, islice
from math import gcd, lcm

from .analysis import normalize_model
from physics_core.lie import LieGroup, ResourceLimit
from physics_core.schema import check_keys
from .stabilizer import real_nullspace, _LinearSpan
from physics_core.tensors import decode_rational, encode_exact


def _model(document):
    return normalize_model(document, task='analyze')


def _gcd(values):
    values = [abs(Fraction(value)) for value in values if value]
    if not values:
        return Fraction(0)
    denominator = lcm(*(value.denominator for value in values))
    numerator = gcd(*(value.numerator*(denominator//value.denominator) for value in values))
    return Fraction(numerator, denominator)


def _continuous(model):
    return {group['id']: group for group in model['groups'] if group['kind'] in {'lie', 'u1'}}


def _ambient(model):
    result = []
    for group in model['groups']:
        if group['kind'] == 'lie':
            result.extend((group['id'], f'K{i}') for i in range(group['rank']))
        elif group['kind'] == 'u1':
            result.append((group['id'], 'Q'))
    return result


def _rows(vector, axes):
    return [{'factor': factor, 'generator': generator, 'coefficient': encode_exact(vector[i])}
            for i, (factor, generator) in enumerate(axes) if vector.get(i, 0)]


def _read_cartan(entries, axes, groups, role, *, label):
    if not isinstance(entries, list) or not entries:
        raise ValueError(f'{label} must be a nonempty exact parent Cartan coefficient list.')
    positions = {axis: i for i, axis in enumerate(axes)}
    row = {}
    for item in entries:
        check_keys(item, {'factor', 'generator', 'coefficient'}, label)
        key = item.get('factor'), item.get('generator')
        if key not in positions:
            raise ValueError(f'{label} uses an unknown or non-Cartan generator {key}.')
        if groups[key[0]]['role'] != role:
            raise ValueError(f'{label} cannot mix gauge and global symmetry roles.')
        i = positions[key]
        if i in row:
            raise ValueError(f'{label} contains a duplicate Cartan coefficient.')
        row[i] = decode_rational(item.get('coefficient'))
    row = {i: value for i, value in row.items() if value}
    if not row:
        raise ValueError(f'{label} is zero.')
    return row


def _root_data(group, root):
    algebra = LieGroup(group['family'], group['rank'])
    if (not isinstance(root, (list, tuple)) or len(root) != group['rank']
            or any(type(x) is not int for x in root)):
        raise ValueError('A regular embedding root needs integer parent simple-root coordinates.')
    root = tuple(root)
    positive = set(algebra.positive_roots)
    if root not in positive and tuple(-x for x in root) not in positive:
        raise ValueError(f'{root} is not a root of {group["id"]}.')
    dynkin = tuple(sum(root[k]*algebra.cartan[k][j] for k in range(group['rank']))
                   for j in range(group['rank']))
    half_norm = sum(Fraction(root[i]*root[j]*algebra.cartan[i][j]*algebra.d_scaled[j], 2)
                    for i in range(group['rank']) for j in range(group['rank']))
    coroot = tuple(Fraction(root[i]*algebra.d_scaled[i], half_norm) for i in range(group['rank']))
    return algebra, root, dynkin, coroot


def validate_embedding(uv_document, ir_document, embedding, *, max_entries=2_000_000):
    """Verify and canonicalize the continuous part of a regular embedding.

    Each Lie factor supplies ``simple_roots`` with ``parent_factor`` and
    ``root``. Optional ``simple_coroots`` are checked against the derived ones.
    Each U(1) supplies ``generator`` with rational compact Cartan coefficients.
    Finite-factor rows are retained for the finite embedding verifier.
    """
    uv, ir = _model(uv_document), _model(ir_document)
    if type(max_entries) is not int or max_entries < 1:
        raise ValueError('max_entries must be a positive integer.')
    if not isinstance(embedding, dict) or not isinstance(embedding.get('factor_embeddings'), list):
        raise ValueError('An embedding needs a factor_embeddings list.')
    parents, targets = _continuous(uv), _continuous(ir)
    axes = _ambient(uv)
    positions = {axis: i for i, axis in enumerate(axes)}
    supplied, finite = {}, []
    all_targets = {group['id']: group for group in ir['groups']}
    for row in embedding['factor_embeddings']:
        name = row.get('target_factor') if isinstance(row, dict) else None
        if name not in all_targets or name in supplied:
            raise ValueError('Embedding factor names must be distinct declared IR group IDs.')
        supplied[name] = row
        if name not in targets:
            finite.append(row)
    missing = set(targets) - set(supplied)
    if missing:
        raise ValueError(f'Missing continuous factor embeddings: {sorted(missing)}.')
    factor_rows, cartans, roots_by_parent, root_dynkins = [], [], {}, []
    for name, target in targets.items():
        source = supplied[name]
        if source.get('kind', target['kind']) != target['kind']:
            raise ValueError(f'Embedding kind disagrees with IR factor {name}.')
        if target['kind'] == 'u1':
            continue
        roots = source.get('simple_roots')
        if not isinstance(roots, list) or len(roots) != target['rank']:
            raise ValueError(f'Lie factor {name} needs exactly {target["rank"]} embedded simple roots.')
        items, coroots = [], []
        for entry in roots:
            check_keys(entry, {'parent_factor', 'root'}, f'Embedded simple root of {name}')
            parent = parents.get(entry.get('parent_factor'))
            if parent is None or parent['kind'] != 'lie' or parent['role'] != target['role']:
                raise ValueError(f'Embedded root of {name} needs a parent Lie factor with the same role.')
            algebra, root, dynkin, coroot = _root_data(parent, entry.get('root'))
            items.append((parent['id'], root, dynkin))
            coroots.append({positions[parent['id'], f'K{i}']: value for i, value in enumerate(coroot) if value})
        # A connected simple factor cannot lie in separate direct-product factors.
        parent_names = {item[0] for item in items}
        if len(parent_names) != 1:
            raise ValueError('A regular simple factor must use roots in one parent simple factor; diagonal embeddings are outside this schema.')
        parent_id = next(iter(parent_names))
        target_algebra = LieGroup(target['family'], target['rank'])
        for i, (_, _, dynkin) in enumerate(items):
            for j, coroot in enumerate(coroots):
                pairing = sum(dynkin[k]*coroot.get(positions[parent_id, f'K{k}'], 0)
                              for k in range(len(dynkin)))
                if pairing != target_algebra.cartan[i][j]:
                    raise ValueError(f'Embedded roots of {name} do not reproduce its Cartan matrix.')
        if 'simple_coroots' in source:
            claimed = source['simple_coroots']
            if not isinstance(claimed, list) or len(claimed) != len(coroots):
                raise ValueError('Claimed simple_coroots have the wrong rank.')
            for actual, row in zip(coroots, claimed):
                if _read_cartan(row, axes, parents, target['role'], label='Simple coroot') != actual:
                    raise ValueError('Claimed simple coroot does not equal the exact root coroot.')
        for _, _, dynkin in items:
            for previous in cartans:
                if sum(dynkin[k]*previous.get(positions[parent_id, f'K{k}'], 0) for k in range(len(dynkin))):
                    raise ValueError('Distinct IR semisimple factors do not commute.')
        for old_parent, old_dynkin in root_dynkins:
            for row in coroots:
                if sum(old_dynkin[k]*row.get(positions[old_parent, f'K{k}'], 0) for k in range(len(old_dynkin))):
                    raise ValueError('Distinct IR semisimple factors do not commute.')
        images = set()
        for coefficients in target_algebra.positive_roots:
            mapped = tuple(sum(coefficients[i]*items[i][1][k] for i in range(target['rank']))
                           for k in range(parents[parent_id]['rank']))
            _root_data(parents[parent_id], mapped)
            images.add(mapped)
            images.add(tuple(-x for x in mapped))
        if len(images) != 2*target_algebra.positive_root_count:
            raise ValueError('The root embedding is not injective.')
        existing = roots_by_parent.setdefault(parent_id, set())
        if existing & images:
            raise ValueError('Distinct IR Lie factors overlap in a parent root subspace.')
        existing.update(images)
        factor_rows.append({'target_factor': name, 'kind': 'lie',
                            'simple_roots': [{'parent_factor': factor, 'root': list(root)} for factor, root, _ in items],
                            'simple_coroots': [_rows(row, axes) for row in coroots]})
        cartans.extend(coroots)
        root_dynkins.extend((factor, dynkin) for factor, _, dynkin in items)
    # Require a closed subsystem, not just a coincident Cartan matrix (e.g.
    # two orthogonal short roots can otherwise falsely imitate A1 x A1).
    work = 0
    for parent_id, roots in roots_by_parent.items():
        algebra = LieGroup(parents[parent_id]['family'], parents[parent_id]['rank'])
        parent_roots = set(algebra.positive_roots) | {tuple(-x for x in root) for root in algebra.positive_roots}
        for left in roots:
            for right in roots:
                work += 1
                if work > max_entries:
                    raise ResourceLimit('Root-subsystem closure verification exceeds max_entries.')
                total = tuple(x+y for x, y in zip(left, right))
                if total in parent_roots and total not in roots:
                    raise ValueError('The mapped target root spaces are not closed under the parent Lie bracket.')
    for name, target in targets.items():
        if target['kind'] != 'u1':
            continue
        row = _read_cartan(supplied[name].get('generator'), axes, parents, target['role'], label=f'U(1) embedding {name}')
        for parent_id, dynkin in root_dynkins:
            if sum(dynkin[j]*row.get(positions[parent_id, f'K{j}'], 0) for j in range(len(dynkin))):
                raise ValueError(f'U(1) factor {name} does not commute with the embedded semisimple algebra.')
        cartans.append(row)
        factor_rows.append({'target_factor': name, 'kind': 'u1', 'generator': _rows(row, axes)})
    span = _LinearSpan(max_entries)
    for row in cartans:
        if not span.add(row):
            raise ValueError('The target Cartan embedding is not injective.')
    target_generators = [{'coefficients': _rows(row, axes)} for row in cartans]
    for parent_id, roots in sorted(roots_by_parent.items()):
        algebra = LieGroup(parents[parent_id]['family'], parents[parent_id]['rank'])
        for index, root in enumerate(algebra.positive_roots):
            if root in roots:
                for letter in ('R', 'I'):
                    target_generators.append({'coefficients': [{'factor': parent_id, 'generator': f'{letter}{index}', 'coefficient': 1}]})
    expected_dimension = sum(1 if group['kind'] == 'u1' else group['rank']+2*LieGroup(group['family'], group['rank']).positive_root_count
                             for group in targets.values())
    if len(target_generators) != expected_dimension:
        raise ArithmeticError('The continuous target dimension disagrees with its embedded basis.')
    return {'status': 'verified', 'factor_embeddings': factor_rows+finite,
            'target': {'generators': target_generators, 'preserve_factors': []},
            'target_generators': target_generators, 'continuous_dimension': expected_dimension,
            'verification': {'cartan_relations': True, 'closed_root_subsystem': True,
                             'injective_cartan': True, 'commuting_factors': True,
                             'finite_factors': 'not_checked', 'global_group_topology': 'not_checked'},
            'scope': 'Injective regular compact Lie-algebra embedding; global group forms and finite factors require separate verification.'}


def _source_charge_unit(uv, vector, axes, max_weights, weight_cache):
    """GCD of the actual UV matter charge lattice without tensor products."""
    by_factor = {}
    for i, value in vector.items():
        factor, generator = axes[i]
        by_factor.setdefault(factor, {})[generator] = value
    generators = {group['id']: group for group in uv['groups']}
    charges = []
    for field in uv['fields']:
        first, differences = Fraction(0), []
        for factor, coefficients in by_factor.items():
            group = generators[factor]
            rep = field['representations'][factor]
            if group['kind'] == 'u1':
                first += coefficients['Q']*Fraction(rep)
                continue
            cache_key = factor, tuple(rep)
            if cache_key not in weight_cache:
                weight_cache[cache_key] = tuple(LieGroup(group['family'], group['rank']).weights(tuple(rep), max_weights))
            projected = [sum(coefficients.get(f'K{i}', 0)*value for i, value in enumerate(weight))
                         for weight in weight_cache[cache_key]]
            if projected:
                first += projected[0]
                differences.extend(value-projected[0] for value in projected[1:])
        charges.extend((first, *differences))
    return _gcd(charges) or _gcd(vector.values()) or Fraction(1)


def embedding_candidates(uv_document, ir_document, *, max_embeddings=64, max_search_nodes=20000,
                         u1_bound=2, max_u1_scale=3, max_weights=20000, max_entries=2_000_000):
    """Enumerate a bounded family of verified continuous embeddings.

    ``status=complete`` means this finite candidate family was exhausted, not
    all mathematically possible embeddings. Always inspect ``exhaustive``.
    U(1) directions are integer combinations of a rational centralizer basis,
    normalized to the declared IR charge lattice and sampled at small scales.
    """
    for name, value in [('max_embeddings', max_embeddings), ('max_search_nodes', max_search_nodes),
                        ('u1_bound', u1_bound), ('max_u1_scale', max_u1_scale), ('max_weights', max_weights),
                        ('max_entries', max_entries)]:
        if type(value) is not int or value < 1:
            raise ValueError(f'{name} must be a positive integer.')
    uv, ir = _model(uv_document), _model(ir_document)
    parents, targets = _continuous(uv), _continuous(ir)
    axes = _ambient(uv)
    positions = {axis: i for i, axis in enumerate(axes)}
    uv_nodes = [(group['id'], i) for group in parents.values() if group['kind'] == 'lie' for i in range(group['rank'])]
    ir_nodes = [(group['id'], i) for group in targets.values() if group['kind'] == 'lie' for i in range(group['rank'])]
    algebras = {key: LieGroup(group['family'], group['rank']) for key, group in parents.items() if group['kind'] == 'lie'}
    target_algebras = {key: LieGroup(group['family'], group['rank']) for key, group in targets.items() if group['kind'] == 'lie'}
    if len(ir_nodes)+sum(group['kind'] == 'u1' for group in targets.values()) > len(axes):
        return {'status': 'complete', 'candidates': [], 'exhaustive': False,
                'search_scope': 'Regular compact Lie algebra embeddings',
                'obstruction': 'The target continuous rank exceeds the parent continuous rank.', 'search_nodes': 0}
    count, truncated, candidates, seen, weight_cache = 0, False, [], set(), {}

    def cartan_entry(nodes, i, j, table):
        a, p = nodes[i]
        b, q = nodes[j]
        return table[a].cartan[p][q] if a == b else 0

    def mappings(current):
        nonlocal count, truncated
        if len(current) == len(ir_nodes):
            yield tuple(current)
            return
        index = len(current)
        for candidate, (factor, _) in enumerate(uv_nodes):
            count += 1
            if count > max_search_nodes:
                truncated = True
                return
            if candidate in current or parents[factor]['role'] != targets[ir_nodes[index][0]]['role']:
                continue
            if all(cartan_entry(uv_nodes, candidate, old, algebras) == cartan_entry(ir_nodes, index, j, target_algebras)
                   and cartan_entry(uv_nodes, old, candidate, algebras) == cartan_entry(ir_nodes, j, index, target_algebras)
                   for j, old in enumerate(current)):
                yield from mappings([*current, candidate])
                if truncated:
                    return

    try:
        for mapping in mappings([]):
            rows, constraints = [], []
            for name, group in targets.items():
                if group['kind'] != 'lie':
                    continue
                roots = []
                for target_index, (factor, node) in enumerate(ir_nodes):
                    if factor != name:
                        continue
                    parent_id, parent_node = uv_nodes[mapping[target_index]]
                    roots.append({'parent_factor': parent_id,
                                  'root': [int(i == parent_node) for i in range(parents[parent_id]['rank'])]})
                    constraints.append({positions[parent_id, f'K{i}']: Fraction(value)
                                        for i, value in enumerate(algebras[parent_id].cartan[parent_node]) if value})
                rows.append({'target_factor': name, 'kind': 'lie', 'simple_roots': roots})
            u1_targets = [group for group in targets.values() if group['kind'] == 'u1']
            choices = []
            for group in u1_targets:
                equations = list(constraints)
                equations.extend({i: Fraction(1)} for i, (factor, _) in enumerate(axes) if parents[factor]['role'] != group['role'])
                kernel = real_nullspace(equations, len(axes), max_entries=max_entries)
                target_unit = Fraction(group['charge_unit']) if 'charge_unit' in group else (
                    _gcd(Fraction(field['representations'][group['id']]) for field in ir['fields']) or Fraction(1))
                directions, unique, primitive_seen = [], set(), set()
                # Never materialize an exponentially large Cartesian grid. Try
                # every basis direction first, then a bounded grid prefix.
                # Reserve search work for assembling/validating candidates;
                # exhausting a direction grid must not discard already useful
                # basis directions in a high-rank abelian kernel.
                coefficient_limit = max(0, (max_search_nodes-count)//(len(u1_targets)+1))
                units = [tuple(sign*int(i == j) for i in range(len(kernel)))
                         for j in range(len(kernel)) for sign in (1, -1)]
                grid_size = (2*u1_bound+1)**len(kernel)
                grid = list(islice(product(range(-u1_bound, u1_bound+1), repeat=len(kernel)), coefficient_limit))
                all_coefficients = units + sorted(grid, key=lambda vector: (sum(abs(x) for x in vector), tuple(-x for x in vector)))
                coefficients = all_coefficients[:coefficient_limit]
                grid_truncated = grid_size > coefficient_limit or len(all_coefficients) > coefficient_limit
                for weights in coefficients:
                    count += 1
                    if count > max_search_nodes:
                        truncated = True
                        break
                    if not any(weights):
                        continue
                    vector = {i: sum(weight*entry.get(i, 0) for weight, entry in zip(weights, kernel)) for i in range(len(axes))}
                    vector = {i: value for i, value in vector.items() if value}
                    divisor = _gcd(vector.values())
                    vector = {i: value/divisor for i, value in vector.items()}
                    direction_key = tuple(sorted(vector.items()))
                    if direction_key in primitive_seen:
                        continue
                    primitive_seen.add(direction_key)
                    unit = _source_charge_unit(uv, vector, axes, max_weights, weight_cache)
                    for scale in range(1, max_u1_scale+1):
                        normalized = {i: value*target_unit*scale/unit for i, value in vector.items()}
                        signature = tuple(sorted(normalized.items()))
                        if signature not in unique:
                            unique.add(signature)
                            directions.append({'target_factor': group['id'], 'kind': 'u1', 'generator': _rows(normalized, axes)})
                truncated |= grid_truncated
                choices.append(directions)
            for selected in product(*choices):
                count += 1
                if count > max_search_nodes:
                    truncated = True
                    break
                try:
                    candidate = validate_embedding(uv, ir, {'factor_embeddings': [*rows, *selected]}, max_entries=max_entries)
                except ValueError:
                    # Different U1 target factors may pick dependent directions.
                    continue
                signature = repr(candidate['factor_embeddings'])
                if signature in seen:
                    continue
                seen.add(signature)
                candidate['origin'] = 'automatic_induced_dynkin_subdiagram'
                candidates.append(candidate)
                if len(candidates) >= max_embeddings:
                    truncated = True
                    break
            if truncated:
                break
    except ResourceLimit as error:
        return {'status': 'partial', 'candidates': candidates, 'search_nodes': count, 'exhaustive': False,
                'search_scope': 'Induced Dynkin subdiagrams and bounded rational U(1) centralizer directions.',
                'diagnostics': [str(error)]}
    return {'status': 'partial' if truncated else 'complete', 'candidates': candidates, 'search_nodes': count,
            'exhaustive': False,
            'search_scope': 'Induced Dynkin subdiagrams and bounded rational U(1) centralizer directions.',
            'diagnostics': ['The configured candidate/search budget was reached.'] if truncated else [],
            'normalization': 'U(1) candidates use the declared IR charge_unit or charge gcd, relative to the UV matter charge gcd; full global topology is not inferred.'}
