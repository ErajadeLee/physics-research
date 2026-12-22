# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Classical Abelian symmetries and selection rules of generic 4D renormalizable actions."""

from __future__ import annotations

from . import __version__, native
from physics_core import Model, source_digest
from .anomalies import quantum_backend, unchecked
from physics_core.interactions import enumerate_interactions, validate_monomial
from .lagrangian import _matter_kind
from physics_core.lie import ResourceLimit
from .rephasing_known import known_rephasings
from physics_core.rephasing_lattice import solve_rephasings
from physics_core.schema import check_keys, _identifier
from .symmetry_limits import SelectionRules


def _ids(data, allowed, label):
    if (not isinstance(data, list) or any(not isinstance(name, str) or name not in allowed for name in data)
            or len(set(data)) != len(data)):
        raise ValueError(f'{label} must list distinct valid IDs.')
    return data


def _configuration(config, model):
    check_keys(config, {'couplings', 'vev_fields', 'targets', 'probe', 'search_blocks', 'set_to_zero'},
               'Symmetry configuration')
    ids = [field['id'] for field in model['fields']]
    scalars = {field['id'] for field in model['fields'] if field['lorentz'] == ['0', '0']}
    real = {field['id'] for field in model['fields'] if field['reality'] == 'real'}
    vevs = _ids(config.get('vev_fields', []), scalars, 'vev_fields')

    def product(factors):
        if (not isinstance(factors, list) or not factors
                or any(not isinstance(x, str) or x.removeprefix('~') not in ids for x in factors)):
            raise ValueError('A field product requires known normalized field IDs or their ~conjugates.')
        return [x[1:] if x.startswith('~') and x[1:] in real else x for x in factors]

    aliases = config.get('couplings', {})
    if not isinstance(aliases, dict):
        raise ValueError('couplings must map aliases to field products.')
    names = {}
    for name, values in aliases.items():
        _identifier(name, 'Coupling alias')
        factors = product(values)
        if len(factors) > 4:
            raise ValueError('Coupling aliases must refer to renormalizable interaction blocks.')
        opposite = [x if x in real else x[1:] if x.startswith('~') else '~'+x for x in factors]
        key = min(tuple(sorted(factors)), tuple(sorted(opposite)))
        if key in names:
            raise ValueError('A block and its Hermitian conjugate may only have one alias.')
        names[key] = (name, factors)
    targets = config.get('targets', [])
    if not isinstance(targets, list):
        raise ValueError('targets must be a list of {id, factors} objects.')
    requests = {}
    for target in targets:
        check_keys(target, {'id', 'factors'}, 'Selection-rule target')
        name = _identifier(target.get('id'), 'Target ID')
        if name in requests:
            raise ValueError('Duplicate target ID.')
        requests[name] = product(target.get('factors'))
    return ids, vevs, names, requests


def _row(factors, ids):
    return [factors.count(name)-factors.count('~'+name) for name in ids]


def _blocks(inventory, ids, names):
    blocks, seen = [], set()
    for operator in inventory['operators']:
        key = min(tuple(operator['factors']), tuple(operator['hermitian_conjugate']))
        if key in seen:
            continue
        seen.add(key)
        name, factors = names.get(key, (operator['id'], list(key)))
        blocks.append({'id': name, 'operator_id': operator['id'], 'factors': factors,
                       'dimension': operator['dimension'], 'invariant_count': operator['invariant_count'],
                       'self_conjugate': operator['self_conjugate'], 'row': _row(factors, ids)})
    if names.keys()-seen:
        missing = sorted(names[key][0] for key in names.keys()-seen)
        raise ValueError(f'Unknown or forbidden renormalizable coupling products: {missing}.')
    if len({b['id'] for b in blocks}) != len(blocks):
        raise ValueError('An alias collides with another automatically numbered interaction block.')
    return blocks


def _background(model, vevs, constraints, engine):
    known = known_rephasings(model, vevs, max_operations=engine.limit)
    total = engine.group((), bool(vevs))[0]
    additional = solve_rephasings(constraints, len(engine.fields), known_continuous=known['continuous'],
                                   known_finite=known['finite'], max_operations=engine.limit)
    mixed = [engine.current(tuple(v)) for v in additional['continuous']]
    return {'total': total, 'known': known, 'additional': additional,
            'additional_current_checks': mixed, 'vev_fields': vevs, 'constraints': constraints}


def analyze_symmetries(document, configuration=None, *, max_monomials=20000, max_weights=20000,
                       max_operations=2_000_000, max_removed=2, max_trials=4096, quantum="auto"):
    """Find Abelian protection with one phase per multiplet, common to all flavours.

    Every allowed monomial and its h.c. are one removable block including all
    independent contractions. A target is a field product, not a calculation
    of a nonzero amplitude. Completeness refers only to the reported domain.
    """
    limits = dict(max_monomials=max_monomials, max_weights=max_weights, max_operations=max_operations,
                  max_removed=max_removed, max_trials=max_trials)
    for name, value in limits.items():
        if type(value) is not int or value < (0 if name == 'max_removed' else 1):
            raise ValueError(f'Invalid integer budget for {name}.')
    provider = quantum_backend(quantum)
    snapshot = Model.from_document(document)
    model = snapshot.to_document()
    for field in model['fields']:
        _matter_kind(field)
    config = {} if configuration is None else configuration
    ids, vevs, aliases, targets = _configuration(config, model)
    report = {'version': __version__, 'task': 'symmetries', 'status': 'partial',
              'model_id': snapshot.model_id, 'quantum_mode': quantum,
              'source_model_sha256': snapshot.source_model_sha256, 'configuration_sha256': source_digest(config),
              'structured_input': model, 'config': config, 'limits': limits, 'field_order': ids,
              'vev_fields': vevs, 'gauge_anomalies': (
                  provider.analyze_anomalies(snapshot, max_weights=max_weights)
                  if provider is not None else unchecked(quantum)),
              'diagnostics': [], 'protection': [], 'naturalness': [], 'blocks': [],
              'scope': {'action': 'All derivative-free renormalizable scalar and Weyl interactions at generic coefficients with canonical kinetic terms. Input interactions are not a whitelist.',
                        'phase': 'One common diagonal phase per field multiplet. Real scalars permit signs. No flavour rotations, component-dependent phases or generalized CP.',
                        'quotient': 'Remove represented scalar actions of declared factors and fermion parity. Character witnesses use the total group.',
                        'background': 'Specified nonzero field phases fixed separately. No vacuum minimization or compensation by nonscalar group actions.',
                        'minimum': 'Fewest additional interaction blocks in the specified pool. Each block includes all invariant contractions and its conjugate.',
                        'protection': 'A classical rephasing selection rule is sufficient within this action and background. Its absence does not establish a nonzero amplitude. No all-orders, discrete-anomaly or nonperturbative guarantee.',
                        'naturalness': 'Single-block symmetry enhancement, not a computed beta function or a tuning measure.'}}
    try:
        inventory = enumerate_interactions(model, max_monomials=max_monomials, max_weights=max_weights)
        report['coverage'] = inventory['coverage']
        if not inventory['coverage']['complete']:
            report['diagnostics'].append('Incomplete interaction inventory. Symmetry and protection claims withheld.')
            return report
        blocks = _blocks(inventory, ids, aliases)
        report['blocks'] = blocks
        off = _ids(config.get('set_to_zero', []), {b['id'] for b in blocks}, 'set_to_zero')
        active = {b['id']: b for b in blocks if b['id'] not in off}
        for block in blocks:
            block['active'] = block['id'] in active
        report['set_to_zero'] = off
        probes = _ids(config.get('probe', list(active)), active, 'probe')
        pool = _ids(config.get('search_blocks', list(active)), active, 'search_blocks')
        # Zero rows can never occur in any minimum removal set.
        def relevant(block):
            # Signs of real fields cannot detect an even multiplicity. Phases
            # of fields required to fix a nonzero background are also trivial.
            return any(q % 2 if f['reality'] == 'real' else q
                       for q, f in zip(block['row'], model['fields']) if f['id'] not in vevs)
        pool = [name for name in pool if relevant(active[name])]
        reality = [[2*int(x == f['id']) for x in ids] for f in model['fields'] if f['reality'] == 'real']
        background = [[int(x == field) for x in ids] for field in vevs]
        rows = reality + [b['row'] for b in active.values()]
        engine = SelectionRules(model, list(active.values()), reality, background, max_weights, max_operations,
                                provider=provider, quantum=quantum, snapshot=snapshot)
        report['action'] = _background(model, [], rows, engine)
        report['vacuum'] = _background(model, vevs, background+rows, engine) if vevs else report['action']
        report['naturalness'] = [engine.probe(active[name]) for name in probes]
        for name, factors in targets.items():
            # Phases apply to any product. Record independent Lorentz and
            # representation tests, including when the operator is already forbidden.
            data = {'id': name, 'factors': factors, 'row': _row(factors, ids)}
            if len(factors) <= 8:
                try:
                    check = validate_monomial(model, factors, max_weights=max_weights)
                    data['declared_invariant_count'] = check['invariant_count']
                except (ResourceLimit, NotImplementedError) as error:
                    # The phase character is independent of the optional target
                    # contraction count. Never treat an unknown count as zero.
                    data['declared_invariant_count'] = None
                    data['invariant_scope'] = 'Phase test only. ' + str(error)
            else:
                data['declared_invariant_count'] = None
                data['invariant_scope'] = 'Phase test only for more than eight external fields.'
            # Separate an already imposed charge from an accidental constraint.
            known = report['vacuum']['known']
            data['charged_under_known_phases'] = (
                any(sum(a*b for a, b in zip(data['row'], v)) for v in known['continuous']) or
                any(sum(a*b for a, b in zip(data['row'], v)) % d for d, v in known['finite']))
            found = engine.search(data, pool, max_removed, max_trials)
            report['protection'].append(found)
            if found['trial_limit_reached']:
                report['diagnostics'].append(f'{name}: max_trials reached during the minimum search.')
        if not report['diagnostics']:
            report['status'] = 'complete'
    except ResourceLimit as error:
        report['diagnostics'].append(str(error))
    finally:
        report['backend'] = native.backend_status()
    return report
