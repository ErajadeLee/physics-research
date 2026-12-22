# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Classical Abelian spurion power counting for a generic local action."""

from __future__ import annotations

from physics_core import ResourceLimit, source_digest
from physics_core.integer_minimum import minimum_degree
from physics_core.schema import check_keys

from .symmetries import _ids, analyze_symmetries


def _axes(group):
    # The total group acts on the fields. In particular, a finite lift must
    # use its phase denominator, not the order in a symmetry quotient.
    return ([{'modulus': 0, 'charges': v} for v in group['continuous']]
            + [{'modulus': g['denominator'], 'charges': g['charges']} for g in group['finite']])


def _character(row, axes, sign=1):
    numbers = []
    for axis in axes:
        q = sign * sum(a*b for a, b in zip(row, axis['charges']))
        numbers.append(q % axis['modulus'] if axis['modulus'] else q)
    return numbers


def _witness(character, axes, fields):
    for i, charge in enumerate(character):
        if charge:
            axis = axes[i]
            modulus = axis['modulus']
            return {'axis': i, 'type': 'finite' if modulus else 'continuous',
                    'charges': dict(zip(fields, axis['charges'])), 'denominator': modulus or 1,
                    'character': charge}
    return None


def _configuration(config):
    check_keys(config, {'couplings', 'targets', 'vev_fields', 'set_to_zero', 'spurions'},
               'Spurion configuration')
    aliases = config.get('couplings')
    if not isinstance(aliases, dict):
        raise ValueError('couplings must specify the products multiplying the named spurions.')
    names = _ids(config.get('spurions'), aliases, 'spurions')
    if not names or not config.get('targets'):
        raise ValueError('Specify at least one spurion and one target.')
    off = config.get('set_to_zero', [])
    if not isinstance(off, list) or any(name in off for name in names):
        raise ValueError('set_to_zero must be a list disjoint from spurions.')
    # Reuse the original inventory, statistics, field normalization, VEV
    # conditions and target validation. Disable the old removal search and
    # all quantum checking: only the specified symmetric limit is required.
    limit = {k: v for k, v in config.items() if k != 'spurions'}
    limit.update(set_to_zero=off + names, probe=[], search_blocks=[])
    return names, limit


def _basis(blocks, axes):
    columns = {}
    for block in blocks:
        # c P + c* P† has q(c) = -q(P). Use the user's product, even if the
        # canonical ordering of the interaction inventory picked its h.c.
        name = block['id']
        char = _character(block['row'], axes, sign=-1)
        columns[name] = char
        if not block['self_conjugate']:
            columns['~'+name] = _character(block['row'], axes)
    return {'axes': axes, 'column_order': list(columns), 'columns': columns,
            'moduli': [axis['modulus'] for axis in axes]}


def _solve(target, basis, fields, limits):
    count = target['declared_invariant_count']
    if not count:
        return {'status': 'invalid_target' if count == 0 else 'undetermined',
                'reason': ('No invariant contraction in the declared model.' if count == 0 else
                           target.get('invariant_scope', 'Target contraction count unknown.')),
                'minimum_degree': None, 'monomials': [], 'solutions_complete': False,
                'protected_at_zero': None, 'witness': None}
    axes = basis['axes']
    char = _character(target['row'], axes)
    names = basis['column_order']
    solution = minimum_degree(char, [basis['columns'][s] for s in names], basis['moduli'], **limits)
    terms = [{name: power for name, power in zip(names, powers) if power}
             for powers in solution['solutions']]
    return {**solution, 'character': char, 'protected_at_zero': any(char),
            'witness': _witness(char, axes, fields), 'monomials': terms}


def analyze_spurions(model, config, *, max_degree=12, max_solutions=256,
                     max_operations=2_000_000, max_weights=20000, max_monomials=20000):
    """Find the lowest rephasing-allowed total degree in selected coefficients.

    Each coefficient label denotes a whole product block. Conjugation uses
    '~'. A minimum is a symmetry lower bound in an analytic expansion,
    independent of loop counting, nonzero amplitudes or radiative stability.
    """
    search = dict(max_degree=max_degree, max_solutions=max_solutions, max_operations=max_operations)
    for name, value in search.items():
        if type(value) is not int or value < (0 if name == 'max_degree' else 1) or value.bit_length() > 512:
            raise ValueError(f'Invalid budget for {name}.')
    names, limit = _configuration(config)
    symmetry = analyze_symmetries(model, limit, quantum='off', max_monomials=max_monomials,
                                  max_weights=max_weights, max_operations=max_operations)
    report = {k: symmetry[k] for k in ('version', 'model_id', 'source_model_sha256', 'structured_input',
                                      'field_order', 'vev_fields', 'backend', 'diagnostics')}
    report.update(task='spurions', status='partial', configuration_sha256=source_digest(config),
                  config=config, limits={**search, 'max_weights': max_weights, 'max_monomials': max_monomials},
                  coverage=symmetry.get('coverage'), targets=[], spurions=[],
                  scope={**{k: symmetry['scope'][k] for k in ('action', 'phase', 'background')},
                         'zero_limit': 'All spurion blocks vanish together. The set_to_zero blocks remain absent.',
                         'degree': 'Minimum total insertions compatible with all diagonal rephasings in an analytic expansion. One label includes every contraction and flavour of its product.',
                         'conjugation': 'A coefficient multiplies the listed factors. ~ denotes its conjugate. Self-conjugate blocks use one counting variable.',
                         'protection': 'Classical only. No nonzero amplitude, loop order, anomaly or RG conclusion.'})
    if symmetry['status'] != 'complete':
        return report
    fields = symmetry['field_order']
    blocks = {b['id']: b for b in symmetry['blocks']}
    selected = [{k: v for k, v in blocks[name].items() if k != 'active'} for name in names]
    report['spurions'] = selected
    stages = ('action', 'vacuum') if symmetry['vev_fields'] else ('action',)
    try:
        for stage in stages:
            axes = _axes(symmetry[stage]['total'])
            basis = _basis(selected, axes)
            report[stage] = basis
            for block in selected:
                char = basis['columns'][block['id']]
                block[stage] = {'character': char, 'charged_at_zero': any(char),
                                'witness': _witness(char, axes, fields)}
        if 'vacuum' not in report:
            report['vacuum'] = report['action']
            for block in selected:
                block['vacuum'] = block['action']
        for target in symmetry['protection']:
            row = {k: target[k] for k in ('id', 'factors', 'row', 'declared_invariant_count')}
            for stage in stages:
                result = _solve(target, report[stage], fields, search)
                row[stage] = result
                if result['status'] in ('invalid_target', 'undetermined'):
                    reason = result.get('reason') or result['status']
                    report['diagnostics'].append(f"{row['id']} ({stage}): {reason}")
                elif result['status'] == 'found' and not result['solutions_complete']:
                    report['diagnostics'].append(f"{row['id']} ({stage}): minimum known, truncated solution list.")
            if 'vacuum' not in row:
                row['vacuum'] = row['action']
            report['targets'].append(row)
        if not report['diagnostics']:
            report['status'] = 'complete'
    except ResourceLimit as error:
        report['diagnostics'].append(str(error))
    return report
