# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""English Markdown summaries of anomaly checks and exact rephasing witnesses."""

from __future__ import annotations

from html import escape
from itertools import islice
from pathlib import Path


_STATUS = {
    'not_requested': 'Quantum checks were not requested', 'not_available': 'Checks skipped because Quantum Analysis is unavailable',
    'passed': 'All tested channels passed', 'failed': 'Nonzero coefficient found', 'partial': 'Checks incomplete',
    'complete': 'Calculation complete', 'minimal_found': 'Minimal set of blocks to disable found',
    'already_forbidden': 'Already forbidden by the original symmetry', 'not_established': 'No evidence of protection found',
    'inconclusive': 'Inconclusive', 'enhanced': 'Symmetry enhanced',
    'no_enhancement': 'No rephasing enhancement found', 'not_tested': 'Untested',
}


def _text(value):
    text = escape(' '.join(str(value).splitlines()), quote=False)
    for token in ('\\', '|', chr(96), '*', '_', '~', '$', '[', ']', '#'):
        text = text.replace(token, '\\' + token)
    return text


def _table(lines, headings, rows, limit=80):
    items = list(islice(rows, limit+1))
    if not items:
        return
    lines.extend(['| ' + ' | '.join(headings) + ' |', '| ' + ' | '.join(['---']*len(headings)) + ' |'])
    lines.extend('| ' + ' | '.join(_text(cell) for cell in row) + ' |' for row in items[:limit])
    lines.append('')
    if len(items) > limit:
        lines.extend([f'The table shows the first {limit} rows. The JSON file contains all results.', ''])


def _status(value):
    return _STATUS.get(value, value or 'Unreported')


def _diagnostics(lines, diagnostics):
    if diagnostics:
        lines.extend(['- ' + _text(x) for x in diagnostics])
        lines.append('')


def _anomalies(lines, report):
    if report.get("status") in ("not_available", "not_requested"):
        lines.extend(["## Gauge anomalies", "", _status(report["status"]) + ". This report covers classical selection rules only.", ""])
        return
    checks = report.get('checks', [])
    lines.extend(['## Gauge anomalies', '', '**' + _text(_status(report.get('status'))) + '**. '
                  'Local anomalies use a positive sign for left-handed Weyl fields and a negative sign for right-handed ones. The sums include generation multiplicities and representation dimensions under spectator groups.', ''])
    for global_test, heading in [(False, 'Local gauge and mixed gravitational anomalies'), (True, 'Witten parity test for global anomalies')]:
        selected = [r for r in checks if r['kind'].endswith('_Witten') == global_test]
        if not selected:
            continue
        lines.extend(['### ' + heading, ''])
        def contributions(row):
            return ', '.join(f"{term['field']}={term['value'] if term['value'] is not None else '?'}"
                             for term in row.get('contributions', []) if term['value'] not in ('0', 0)) or '—'
        _table(lines, ['Type', 'Group factors', 'Modulo 2' if global_test else 'Total coefficient', 'Result', 'Nonzero or unknown contributions by field'],
               ((r['kind'], ' × '.join(r['factors']), r['value'] if r['value'] is not None else '?',
                 _status(r.get('status')), contributions(r)) for r in selected))
    if not checks:
        lines.extend(['No continuous gauge anomaly channels were available for testing.', ''])
    lines.extend(['The Witten test covers ordinary SU(2) and Sp on spin manifolds. It does not certify general global quotients, '
                  'discrete gauge anomalies or anomalies on non-spin manifolds.', ''])
    _diagnostics(lines, report.get('diagnostics'))


def _charges(mapping):
    return ', '.join(f'{field}={value}' for field, value in mapping.items() if value) or '0'


def _mixed_summary(mixed):
    """Preserve the distinction between the gauge and gravitational channels."""
    if not mixed:
        return 'Unreported'
    flags = []
    for row in mixed.get('checks', []):
        if row.get('status') == 'passed':
            continue
        factors = ' × '.join(row.get('factors', []))
        kind = 'Mixed gravitational' if row['kind'] == 'gravity2_X' else f"Mixed gauge {row['kind']}({factors})"
        value = row.get('value')
        flags.append(f"{kind}={value if value is not None else '?'}")
    if flags and mixed.get('status') == 'partial':
        flags.append('Checks incomplete')
    return ', '.join(flags) if flags else _status(mixed.get('status'))


def _generators(report):
    order = report.get('field_order', [])
    for key, label in [('action', 'Action'), ('vacuum', 'Specified background')]:
        if key == 'vacuum' and not report.get('vev_fields'):
            continue
        phase = report.get(key) or {}
        for group, name in [('total', 'Total'), ('additional', 'Additional')]:
            data = phase.get(group)
            if not data:
                continue
            currents = phase.get('additional_current_checks', []) if group == 'additional' else []
            for index, charges in enumerate(data.get('continuous', []), start=1):
                mixed = _mixed_summary(currents[index-1]) if index <= len(currents) else '—'
                yield label, name, f'U(1) #{index}', '—', _charges(dict(zip(order, charges))), mixed
            for gen in data.get('finite', []):
                yield label, name, f"Z{gen['order']}", gen['denominator'], _charges(dict(zip(order, gen['charges']))), 'Untested'
            if not data.get('finite') and not data.get('continuous'):
                yield label, name, 'Trivial group', '—', '—', '—'


def _witness(w):
    if not w:
        return '—'
    q = _charges(w.get('charges', {}))
    weight = w.get('target_charge', '?')
    if w['type'] == 'finite':
        return f"Finite phase q/{w['denominator']} turns, q = {q}, target charge {weight} (mod {w['denominator']})"
    detail = _mixed_summary(w.get('mixed_anomalies'))
    return f"U(1) charges {q}, target charge {weight}, current anomaly result {detail}"


def _solutions(targets):
    for target in targets:
        for solution in target.get('solutions') or [None]:
            removed = (', '.join(solution['set_to_zero']) or 'None required') if solution else '—'
            count = target.get('declared_invariant_count')
            yield (target['id'], ' '.join(target.get('factors', [])), count if count is not None else 'Untested',
                   _status(target.get('status')),
                   target['minimum_size'] if target.get('minimum_size') is not None else '—',
                   removed, _witness(solution.get('witness')) if solution else '—')


def _symmetries(lines, report):
    lines.extend(['## Rephasing symmetries', '', 'Field order is ' + _text(', '.join(report.get('field_order', [])) or 'none') + '.', ''])
    vevs = report.get('vev_fields', [])
    lines.extend(['Fields with VEVs whose phases must stay fixed include ' + _text(', '.join(vevs)) + '.' if vevs else
                  'No nonzero VEV was specified, so the background adds no constraints.', ''])
    lines.extend(['Each field multiplet shares one phase. Additional symmetries are defined modulo known phase transformations. '
                  'A finite generator acts by q/d turns. The denominator d of the original field phase may differ from the generator order in the quotient. The table omits zero charges.', ''])
    _table(lines, ['Scope', 'Type', 'Generator', 'Denominator d', 'Charges q', 'Mixed anomalies of the current'], _generators(report))
    if report.get('set_to_zero'):
        lines.extend(['Initially disabled interaction blocks include ' + _text(', '.join(report['set_to_zero'])) + '.', ''])
    if report.get('protection'):
        lines.extend(['## Target selection rules', '', 'The minimum counts interaction blocks that must be disabled together within the search range. '
                      'Each block contains independent contractions and their Hermitian conjugates.', ''])
        _table(lines, ['Target', 'Field product', 'Original invariant count', 'Phase test', 'Minimum blocks', 'Additional blocks to disable', 'Evidence'],
               _solutions(report['protection']))
        for target in report['protection']:
            if target.get('declared_invariant_count') == 0:
                lines.extend([f"Target {_text(target['id'])} has no derivative-free invariant under the declared symmetries, Lorentz and statistics constraints. "
                              'The table tests only the phase of this field product. The listed blocks do not establish necessary conditions for generating the operator.', ''])
            elif target.get('declared_invariant_count') is None:
                lines.extend([f"Target {_text(target['id'])} was tested only for rephasing. The existence of an invariant remains unverified.", ''])
            if target.get('trial_limit_reached'):
                lines.extend([f"Target {_text(target['id'])} reached the trial limit. Further solutions may exist.", ''])
            elif target.get('size_limit_reached'):
                lines.extend([f"Target {_text(target['id'])} reached the limit on disabled blocks. Larger sets remain untested.", ''])
    if report.get('naturalness'):
        lines.extend(['## Symmetry protection of small couplings', '', 'Each block is disabled in turn to check whether it carries a restored rephasing charge.', ''])
        _table(lines, ['Disabled block', 'Action result', 'Action evidence', 'Background evidence'],
               ((row['id'], _status(row['status']), _witness(row.get('witness')), _witness(row.get('vacuum_witness')))
                for row in report['naturalness']))
    if report.get('blocks'):
        lines.extend(['## Interaction blocks', '', 'A tilde before a field name denotes conjugation. Constraint columns follow the field order above.', ''])
        _table(lines, ['ID', 'Initial status', 'Field product', 'Independent contractions', 'Phase constraint row'],
               ((row['id'], 'Active' if row.get('active', True) else 'Disabled', ' '.join(row['factors']),
                 row['invariant_count'], ', '.join(map(str, row['row'])))
                for row in report['blocks']))
    lines.extend(['Classical selection rules give sufficient conditions for symmetry protection. The absence of evidence does not imply a nonzero amplitude. '
                  'Mixed anomalies of continuous global currents can affect quantum conservation and require separate assessment from gauge anomalies. '
                  'The analysis omits full renormalization, vacuum stability and nonperturbative effects.', ''])


def write_symmetry_markdown(report, path):
    """Write a bounded summary without modifying the authoritative JSON report."""
    task = report.get('task')
    if task not in ('anomalies', 'symmetries'):
        raise ValueError('Expected an anomalies or symmetries report.')
    title = 'Gauge anomaly checks' if task == 'anomalies' else 'Symmetries and selection rules'
    lines = ['# Model Analysis ' + _text(report.get('version', '')) + ' · ' + title, '']
    name = report.get('structured_input', {}).get('name')
    if name:
        lines.extend(['Model · ' + _text(name) + '.', ''])
    if task == 'symmetries':
        lines.extend(['Symmetry analysis · **' + _text(_status(report.get('status'))) + '**', ''])
        _diagnostics(lines, report.get('diagnostics'))
        if report.get('gauge_anomalies'):
            _anomalies(lines, report['gauge_anomalies'])
        _symmetries(lines, report)
    else:
        _anomalies(lines, report)
    path = Path(path).resolve()
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('\n'.join(lines).rstrip() + '\n', encoding='utf-8')
    return path
