# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Bounded, certified scalar-VEV chains between independently specified models.

The endpoint certificate concerns the embedded residual symmetry and matter
representations. It is not a Wilson-coefficient or decoupling calculation.
"""

from __future__ import annotations

from itertools import combinations, product
from random import Random

from . import __version__, native
from .analysis import normalize_model, source_digest
from .session import _resolve
from physics_core.model import Model
from .breaking import _read_vevs, _vev_records
from .chain_embeddings import embedding_candidates, validate_embedding
from .chain_branching import match_models
from .chain_finite import finite_embedding_candidates, finite_fixed_spaces
from physics_core.discrete_stabilizer import discrete_stabilizer, torus_stabilizer
from physics_core.lie import ResourceLimit
from physics_core.schema import check_keys
from .stabilizer import (ContinuousParent, _vev_equations, _separate_gauge,
                         _residual_brackets, _embedding, _factor_status, _describe_algebra)
from .target_vev import _target_basis
from physics_core.tensors import TensorResourceLimit, decode_exact, encode_exact


def _symmetry_data(document, *, max_entries, max_rep_dimension, max_gauge_generators):
    """Build scalar representation matrices without enumerating the potential."""
    from physics_core.operator_basis import OperatorBasis
    from .gauge import GaugeSector
    model = normalize_model(document)
    solver = OperatorBasis(model, max_entries=max_entries, max_rep_dimension=max_rep_dimension)
    gauge = GaugeSector(model['groups'], max_rep_dimension=max_rep_dimension,
                        max_generators=max_gauge_generators).report()
    bases, missing = [], []
    for field in model['fields']:
        if field['statistics'] != 'boson' or field['lorentz'] != ['0', '0']:
            continue
        try:
            factors = []
            for group in model['groups']:
                rep = solver.representation(field['id'], group['id'])
                factors.append({'factor': group['id'], 'dimension': rep.dimension, 'metric': rep.metric,
                                'generators': rep.generators, 'generator_names': rep.generator_names})
            reality = solver.reality_factors(field['id']) if field['reality'] == 'real' else None
            bases.append({'field': field['id'], 'group_order': [row['id'] for row in model['groups']],
                          'internal_factors': factors, 'flavours': field['flavours'],
                          'lorentz': field['lorentz'], 'reality_factors': reality})
        except (ResourceLimit, TensorResourceLimit) as error:
            missing.append({'field': field['id'], 'reason': str(error)})
    return encode_exact({'structured_input': model, 'field_basis': bases, 'gauge': gauge,
                         'parameters': gauge['parameters'], 'source_model_sha256': source_digest(document),
                         'status': 'partial' if missing or gauge.get('unresolved') else 'complete',
                         'diagnostics': missing, 'backend': native.backend_status()})


def _configuration(configuration, model):
    config = {} if configuration is None else configuration
    check_keys(config, {'embedding', 'finite_embedding', 'vev_fields', 'vevs', 'integrated_out', 'dynamics'},
               'Breaking-chain configuration')
    if 'finite_embedding' in config:
        check_keys(config['finite_embedding'], {'element_images'}, 'Finite chain embedding')
        if 'element_images' not in config['finite_embedding']:
            raise ValueError('finite_embedding requires element_images.')
    if config.get('dynamics') is not None:
        check_keys(config['dynamics'], {'parameters', 'solve_tadpoles', 'basis', 'tolerance'},
                   'Chain dynamics configuration')
    if 'integrated_out' in config and not isinstance(config['integrated_out'], list):
        raise ValueError('integrated_out must be a list of IR field declarations.')
    scalars = {row['id'] for row in model['fields'] if row['statistics'] == 'boson' and row['lorentz'] == ['0', '0']}
    selected = config.get('vev_fields', sorted(scalars))
    if (not isinstance(selected, list) or any(not isinstance(x, str) or x not in scalars for x in selected)
            or len(selected) != len(set(selected))):
        raise ValueError('vev_fields must list distinct declared UV Lorentz scalars.')
    if 'vevs' in config and (not isinstance(config['vevs'], list) or not config['vevs']):
        raise ValueError('Explicit chain vevs must be a nonempty standard VEV list.')
    if 'vevs' in config and any(row.get('field') not in selected for row in config['vevs'] if isinstance(row, dict)):
        raise ValueError('An explicit chain VEV lies outside vev_fields.')
    return config, selected


def _sample(fixed_spaces, attempt, rng, reserved):
    records = []
    for block in fixed_spaces:
        directions = block['directions']
        if not directions:
            continue
        for flavour in range(block['flavours']):
            if attempt == 0:
                weights = [int(i == flavour % len(directions)) for i in range(len(directions))]
            elif attempt == 1:
                weights = [1]*len(directions)
            else:
                weights = [rng.randint(-3, 3) for _ in directions]
                if not any(weights):
                    weights[0] = 1
            vector = {}
            for weight, direction in zip(weights, directions):
                for row in direction:
                    indices = tuple(row['indices'])
                    vector[indices] = vector.get(indices, 0) + weight*decode_exact(row['coefficient'])
            amplitude = f"v_chain_{block['field']}_{flavour}"
            while amplitude in reserved:
                amplitude += '_vev'
            records.append({'field': block['field'], 'flavour': flavour, 'amplitude': amplitude,
                            'components': [{'indices': list(key), 'coefficient': encode_exact(value)}
                                           for key, value in sorted(vector.items()) if value]})
    return records


def _node(compiled, parent, vevs, *, max_entries, max_discrete_elements, classify=True):
    rows = _vev_equations(parent, vevs, max_entries)
    basis, gauge_dimension = _separate_gauge(rows, parent, max_entries)
    if any(sum(value*vector.get(i, 0) for i, value in row.items()) for row in rows for vector in basis):
        raise ArithmeticError('A chain stabilizer generator does not fix its VEV.')
    finite = discrete_stabilizer(compiled, vevs, max_elements=max_discrete_elements,
                                 continuous_fixes_vevs=len(basis) == len(parent.generators))
    torus = torus_stabilizer(compiled, vevs)
    if classify:
        brackets, center = _residual_brackets(parent, basis, max_entries)
        factors = _factor_status(parent, rows, basis, max_entries)
        algebra = _describe_algebra(parent, factors, len(basis), len(center))
        try:
            from .chain_algebra import identify_regular_stabilizer
            algebra['regular_classification'] = identify_regular_stabilizer(parent, basis, max_entries=max_entries)
        except ImportError:
            pass
    else:
        brackets, center, factors, algebra = [], [], [], {}
    continuous = {'status': 'complete', 'dimension': len(basis), 'gauge_dimension': gauge_dimension,
                  'parent_generators': list(parent.generators),
                  'broken_gauge_dimension': sum(x['role'] == 'gauge' for x in parent.generators)-gauge_dimension,
                  'generators': [{'id': f'R{i}', 'coefficients': _embedding(parent, vector)} for i, vector in enumerate(basis)],
                  'structure_constants': brackets, 'center_dimension': len(center), 'factors': factors, 'algebra': algebra}
    return {'vevs': _vev_records(vevs), 'residual_symmetry': {'continuous': continuous, 'discrete': finite, 'abelian_torus': torus},
            'continuous_dimension': len(basis), 'gauge_dimension': gauge_dimension, 'finite_order': finite['order'],
            'stationarity': 'not_tested', '_basis': basis, '_equations': rows, '_vevs': vevs}


def _endpoint(node, target_basis, finite_embedding, parent, max_entries):
    if len(node['_basis']) != len(target_basis):
        return False, 'larger_continuous_stabilizer'
    if any(sum(value*vector.get(i, 0) for i, value in row.items()) for row in node['_equations'] for vector in target_basis):
        return False, 'target_not_preserved'
    finite = node['residual_symmetry']['discrete']
    if {tuple(x) for x in finite['embedding']['elements']} != {tuple(x) for x in finite_embedding['element_images']}:
        return False, 'finite_stabilizer_mismatch'
    # Pure-U(1) remnants may be extra discrete symmetries, or already belong
    # to a connected mixed target torus (as in electroweak breaking).
    from .chain_torus import check_torus_remnants
    contained, details = check_torus_remnants(parent, target_basis,
                          node['residual_symmetry']['abelian_torus'], max_entries=max_entries)
    node['torus_remnant_check'] = details
    if not contained:
        return False, ('additional_torus_discrete_remnant' if details['status'] == 'additional_remnant'
                       else 'torus_discrete_remnant_unresolved')
    if finite.get('mixed_compensations') == 'not_determined':
        return False, 'continuous_finite_compensation_unresolved'
    return True, 'verified'


def _strict_inclusion(before, after):
    if after['continuous_dimension'] > before['continuous_dimension'] or after['finite_order'] > before['finite_order']:
        return False
    if any(sum(value*vector.get(i, 0) for i, value in row.items()) for row in before['_equations'] for vector in after['_basis']):
        raise ArithmeticError('Cumulative VEV chain violates continuous stabilizer inclusion.')
    left = {tuple(x) for x in before['residual_symmetry']['discrete']['embedding']['elements']}
    right = {tuple(x) for x in after['residual_symmetry']['discrete']['embedding']['elements']}
    if not right <= left:
        raise ArithmeticError('Cumulative VEV chain violates finite subgroup inclusion.')
    return after['continuous_dimension'] < before['continuous_dimension'] or after['finite_order'] < before['finite_order']


def _graph(compiled, parent, vevs, *, max_nodes, max_chains, max_depth, max_entries, max_discrete_elements):
    atoms = sorted({(key[0], key[1]) for key in vevs})
    count = len(atoms)
    if count > 256:
        raise ResourceLimit('Chain has more than 256 independent field/flavour VEV blocks.')
    masks = [frozenset(), frozenset(range(count))] if count else [frozenset()]
    total = 2**count
    for length in range(1, count):
        for indices in combinations(range(count), length):
            if len(masks) >= max_nodes:
                break
            masks.append(frozenset(indices))
        if len(masks) >= max_nodes:
            break
    masks = sorted(set(masks), key=lambda x: (len(x), tuple(sorted(x))))
    if len(masks) > max_nodes:
        raise ResourceLimit('The chain node budget cannot contain its UV and IR endpoints.')
    nodes = []
    for mask in masks:
        active = {atoms[index] for index in mask}
        background = {key: value for key, value in vevs.items() if (key[0], key[1]) in active}
        node = _node(compiled, parent, background, max_entries=max_entries, max_discrete_elements=max_discrete_elements)
        node['id'] = f'N{len(nodes)}'
        node['active_vev_blocks'] = [{'field': name, 'flavour': flavour} for name, flavour in sorted(active)]
        node['_mask'] = mask
        nodes.append(node)
    inclusions = {}
    for i, before in enumerate(nodes):
        for j, after in enumerate(nodes):
            if before['_mask'] < after['_mask'] and _strict_inclusion(before, after):
                inclusions[i, j] = True
    # A Hasse edge skips no verified intermediate subgroup in this candidate graph.
    pairs = [(i, j) for i, j in inclusions if not any((i, k) in inclusions and (k, j) in inclusions for k in range(len(nodes)))]
    edges = [{'from': nodes[i]['id'], 'to': nodes[j]['id'], 'inclusion_verified': True,
              'added_vevs': [{'field': atoms[k][0], 'flavour': atoms[k][1]} for k in sorted(nodes[j]['_mask']-nodes[i]['_mask'])]}
             for i, j in pairs]
    paths, truncated = [], False
    endpoint = len(nodes)-1

    def visit(index, path):
        nonlocal truncated
        if index == endpoint:
            paths.append([nodes[k]['id'] for k in path])
            if len(paths) > max_chains:
                truncated = True
            return
        if len(path)-1 >= max_depth:
            truncated = True
            return
        for left, right in pairs:
            if left == index:
                visit(right, path+[right])
                if len(paths) > max_chains:
                    return
    if count == 0 or (nodes[0]['continuous_dimension'] == nodes[-1]['continuous_dimension'] and
                       nodes[0]['finite_order'] == nodes[-1]['finite_order']):
        paths = [[nodes[-1]['id']]]
    else:
        visit(0, [0])
        # A direct jump is itself verified and can be used when a depth budget
        # excludes the more resolved Hasse paths. Never invent an intermediate.
        if not paths and (0, endpoint) in inclusions and max_depth >= 1:
            paths = [[nodes[0]['id'], nodes[-1]['id']]]
            edges.append({'from': nodes[0]['id'], 'to': nodes[-1]['id'], 'inclusion_verified': True,
                          'added_vevs': nodes[-1]['active_vev_blocks'], 'direct_jump': True})
    return nodes, edges, paths[:max_chains], {'all_vev_subsets_enumerated': len(masks) == total,
                                 'possible_subset_nodes': total, 'generated_nodes': len(masks),
                                 'paths_truncated': truncated, 'scope': 'Cumulative field/flavour VEV subsets of this verified endpoint background.'}


def _break_report(compiled, node, *, max_entries=2_000_000):
    from .vev_shift import shift_action
    records = _vev_records(node['_vevs'])
    # Recheck against the complete action: a symbolic VEV must not alias a
    # potential or Yukawa coupling absent from the symmetry-only compilation.
    vevs = _read_vevs(records, compiled, max_entries) if records else {}
    breaking = {'vevs': records}
    return encode_exact({'version': __version__, 'task': 'break', 'status': compiled['status'],
        'model_id': compiled['model_id'], 'structured_input': compiled['structured_input'],
        'source_model_sha256': compiled['source_model_sha256'],
        'breaking_input_sha256': source_digest(breaking), 'breaking_input': breaking,
        'vevs': records, 'vev_parameters': [{'id': name, 'type': 'real', 'mass_dimension': '1', 'nonzero': True}
                       for name in sorted({row['amplitude'] for row in records if 'amplitude' in row})],
        'parameters': compiled['parameters'], 'backend': compiled['backend'],
        'parent_status': compiled['status'], 'parent_coverage': compiled['coverage'],
        'stationarity': 'not_tested', 'residual_symmetry': node['residual_symmetry'],
        'broken_lagrangian': shift_action(compiled, vevs),
        'broken_model': {'fields': compiled['structured_input']['fields'], 'field_basis': compiled['field_basis']}})


def find_breaking_chains(uv_document, ir_document, configuration=None, *, max_embeddings=32,
                        max_candidates=16, max_nodes=256, max_chains=32, max_depth=8,
                        max_entries=2_000_000, max_rep_dimension=128, max_gauge_generators=128,
                        max_weights=20000, max_discrete_elements=4096, **compile_options):
    """Find verified kinematic witnesses, with honest bounded-search coverage."""
    check_keys(compile_options, {'max_components', 'max_monomials'}, 'Chain compilation options')
    for name, value in compile_options.items():
        if type(value) is not int or value < 1:
            raise ValueError(f'{name} must be a positive integer.')
    limits = locals().copy()
    for name in ('max_embeddings', 'max_candidates', 'max_nodes', 'max_chains', 'max_depth', 'max_entries',
                 'max_rep_dimension', 'max_gauge_generators', 'max_weights', 'max_discrete_elements'):
        if type(limits[name]) is not int or limits[name] < 1:
            raise ValueError(f'{name} must be a positive integer.')
    uv_source, compile_action = _resolve(uv_document)
    ir_source = Model.from_document(ir_document)
    uv, ir = uv_source.to_document(), ir_source.to_document()
    if uv['spacetime'] != ir['spacetime']:
        raise ValueError('UV and IR models must use the same spacetime and Lorentz conventions.')
    config, fields = _configuration(configuration, uv)
    if 'integrated_out' in config:
        # Validate declarations even when no subgroup candidate survives.
        normalize_model({'groups': ir['groups'], 'fields': config['integrated_out'], 'spacetime': ir['spacetime']})
    result = {'version': __version__, 'task': 'chains', 'status': 'inconclusive',
              'uv_model': uv, 'ir_model': ir, 'uv_model_id': uv_source.model_id, 'ir_model_id': ir_source.model_id,
              'source_uv_sha256': uv_source.source_model_sha256,
              'source_ir_sha256': ir_source.source_model_sha256, 'configuration': config,
              'configuration_sha256': source_digest(config), 'solutions': [], 'chains': [], 'candidates': [],
              'endpoint_match': None, 'backend': native.backend_status(),
              'scope': {'continuous': 'Embedded Lie algebra of the identity component; global quotients and other disconnected nonabelian remnants are not classified.',
                        'finite': 'Exact declared finite-product subgroup; mixed continuous-finite compensations must be resolved to certify an endpoint.',
                        'endpoint': 'Residual symmetry and matter representations, including explicit omitted-field assumptions. Not equality of full quantum/effective actions.',
                        'massive_vectors': 'Broken parent gauge bosons remain in the shifted UV action; their elimination and scale separation are not certified.',
                        'dynamics': 'Optional shared-parameter local vacuum checks, not thermal evolution or tunnelling.'}}
    try:
        compiled = _symmetry_data(uv_source, max_entries=max_entries, max_rep_dimension=max_rep_dimension,
                                  max_gauge_generators=max_gauge_generators)
        parent = ContinuousParent(compiled, max_rep_dimension=max_rep_dimension, max_gauge_generators=max_gauge_generators)
        if parent.omitted_factors:
            raise ResourceLimit('All UV continuous generators are required for chain certification.')
        continuous = ({'candidates': [validate_embedding(uv, ir, config['embedding'], max_entries=max_entries)],
                       'status': 'explicit', 'search_exhausted': True} if 'embedding' in config else
                      embedding_candidates(uv, ir, max_embeddings=max_embeddings, max_weights=max_weights,
                                           max_entries=max_entries))
        finite_input = config.get('finite_embedding')
        if finite_input is not None and (not isinstance(finite_input, dict) or 'element_images' not in finite_input):
            raise ValueError('finite_embedding must provide the exact target-product element_images in parent-product coordinates.')
        finite = finite_embedding_candidates(uv['groups'], ir['groups'],
                                             element_images=finite_input['element_images'] if finite_input else None,
                                             max_elements=max_discrete_elements, max_candidates=max_embeddings)
    except (ResourceLimit, TensorResourceLimit) as error:
        result.update(status='partial', diagnostics=[str(error)])
        return encode_exact(result)
    result['search_coverage'] = {'continuous_embeddings': {key: value for key, value in continuous.items() if key != 'candidates'},
                                 'finite_embeddings': {key: value for key, value in finite.items() if key != 'candidates'},
                                 'candidate_pairs_tested': 0, 'limits': {name: limits[name] for name in limits if name.startswith('max_')},
                                 'exhaustive_over_all_embeddings_or_vevs': False}
    limited = continuous.get('status') == 'partial' or finite.get('status') == 'inconclusive'
    explicit = 'embedding' in config and ('finite_embedding' in config or finite.get('search_exhausted', False))
    pairs = product(continuous['candidates'], finite['candidates'])
    action = None
    for embedding, finite_embedding in pairs:
        if result['search_coverage']['candidate_pairs_tested'] >= max_embeddings:
            limited = True
            break
        result['search_coverage']['candidate_pairs_tested'] += 1
        candidate = {'id': f"E{len(result['candidates'])}", 'embedding': embedding, 'finite_embedding': finite_embedding}
        result['candidates'].append(candidate)
        try:
            matching = match_models(uv, ir, embedding, finite_embedding=finite_embedding,
                                     integrated_out=config.get('integrated_out'), max_weights=max_weights,
                                     max_entries=max_entries, max_discrete_elements=max_discrete_elements)
            candidate['endpoint_match'] = matching
            if matching['status'] != 'matched':
                candidate['status'] = 'field_content_mismatch' if matching['status'] == 'mismatch' else 'partial'
                limited |= matching['status'] == 'partial'
                continue
            target = {**embedding['target'], 'fields': fields}
            target_basis = _target_basis(parent, target, max_entries)
            spaces = finite_fixed_spaces(compiled, finite_embedding, fields=fields, continuous_target=target,
                                         max_entries=max_entries, max_elements=max_discrete_elements,
                                         max_rep_dimension=max_rep_dimension, max_gauge_generators=max_gauge_generators)
            candidate['fixed_spaces'] = [{key: value for key, value in row.items() if key != 'directions'}
                                         for row in spaces['fixed_spaces']]
            found = None
            reasons = []
            # The zero background permits zero-step identity connections.
            root = _node(compiled, parent, {}, max_entries=max_entries, max_discrete_elements=max_discrete_elements, classify=False)
            if _endpoint(root, target_basis, finite_embedding, parent, max_entries)[0] and 'vevs' not in config:
                found = {}
            else:
                rng = Random(0)
                attempts = 1 if 'vevs' in config else max_candidates
                seen = set()
                for attempt in range(attempts):
                    records = config['vevs'] if 'vevs' in config else _sample(spaces['fixed_spaces'], attempt, rng,
                                                                          {row['id'] for row in compiled['parameters']})
                    if not records:
                        reasons.append('no_target_fixed_scalar_direction')
                        break
                    vevs = _read_vevs(records, compiled, max_entries)
                    signature = repr(encode_exact(_vev_records(vevs)))
                    if signature in seen:
                        continue
                    seen.add(signature)
                    node = _node(compiled, parent, vevs, max_entries=max_entries,
                                 max_discrete_elements=max_discrete_elements, classify=False)
                    verified, reason = _endpoint(node, target_basis, finite_embedding, parent, max_entries)
                    reasons.append(reason)
                    if verified:
                        found = vevs
                        break
                candidate['vev_candidates_tested'] = len(seen)
            if found is None:
                candidate.update(status='no_fixed_direction' if 'no_target_fixed_scalar_direction' in reasons else 'inconclusive',
                                 candidate_results=reasons)
                limited |= candidate['status'] == 'inconclusive'
                continue
            nodes, edges, paths, coverage = _graph(compiled, parent, found, max_nodes=max_nodes, max_chains=max_chains,
                                                   max_depth=max_depth, max_entries=max_entries,
                                                   max_discrete_elements=max_discrete_elements)
            if not _endpoint(nodes[-1], target_basis, finite_embedding, parent, max_entries)[0]:
                raise ArithmeticError('The endpoint changed while constructing its cumulative VEV graph.')
            identifier = f"S{len(result['solutions'])}"
            solution = {'id': identifier, 'embedding': embedding, 'finite_embedding': finite_embedding,
                        'endpoint_match': matching, 'nodes': [], 'edges': edges, 'chains': paths,
                        'coverage': coverage, 'endpoint_certification': 'verified_in_reported_symmetry_scope',
                        'low_energy_effective_action': 'not_certified'}
            if config.get('dynamics') is not None:
                from .chain_dynamics import evaluate_chain_dynamics
                if action is None:
                    action = compile_action(max_entries=max_entries, max_rep_dimension=max_rep_dimension,
                                            max_gauge_generators=max_gauge_generators, max_weights=max_weights,
                                            **compile_options)
                lookup = {node['id']: node for node in nodes}
                solution['dynamics'] = []
                for path in paths:
                    evaluations = [{'id': name, 'broken_report': _break_report(action, lookup[name], max_entries=max_entries)}
                                   if lookup[name]['_vevs'] or name == path[-1] else
                                   {'id': name, 'reference_only': True} for name in path]
                    solution['dynamics'].append({'chain': path, 'result': evaluate_chain_dynamics(evaluations, config['dynamics'],
                                                                  max_expansion_entries=max_entries)})
            solution['nodes'] = [{key: value for key, value in node.items() if not key.startswith('_')} for node in nodes]
            result['solutions'].append(solution)
            for path in paths:
                result['chains'].append({'solution': identifier, 'nodes': path})
            candidate['status'] = 'found'
            result['endpoint_match'] = matching
            # One verified embedding suffices for existence. Its cumulative
            # graph still returns all retained intermediate chains.
            break
        except (ResourceLimit, TensorResourceLimit) as error:
            candidate.update(status='partial', diagnostics=[str(error)])
            limited = True
    if result['solutions']:
        result['status'] = 'found'
    elif limited:
        result['status'] = 'inconclusive'
    elif explicit:
        result['status'] = 'not_found'
    else:
        result['status'] = 'inconclusive'
    result['search_coverage']['limits_reached'] = limited
    result['conclusion'] = ('A verified scalar-VEV chain connects the specified symmetry and matter contents in the stated scope.'
                            if result['status'] == 'found' else
                            'No chain was certified in the specified bounded search. This is not a general no-go theorem.')
    result['backend'] = native.backend_status()
    return encode_exact(result)
