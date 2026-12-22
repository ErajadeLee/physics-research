# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Human-readable exact breaking-chain certificates; JSON remains authoritative."""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path

from physics_core.finite import Cyclotomic
from physics_core.tensors import decode_exact


def _text(value):
    """Escape prose/table text, including user-supplied model names."""
    result = str(value).replace('\r', ' ').replace('\n', ' ')
    for before, after in [('\\', '\\\\'), ('<', '&lt;'), ('>', '&gt;'), ('|', '\\|'),
                          ('`', '\\`'), ('*', '\\*'), ('_', '\\_'), ('[', '\\['), (']', '\\]'),
                          ('#', '\\#')]:
        result = result.replace(before, after)
    return result


def _table(lines, headings, rows):
    lines.append('| ' + ' | '.join(_text(x) for x in headings) + ' |')
    lines.append('| ' + ' | '.join('---' for _ in headings) + ' |')
    lines.extend('| ' + ' | '.join(_text(x) for x in row) + ' |' for row in rows)
    lines.append('')


def _limited(rows, maximum):
    return rows[:maximum], max(0, len(rows)-maximum)


def _coefficient(value):
    number = decode_exact(value)
    if isinstance(number, Fraction):
        return str(number)
    if isinstance(number, Cyclotomic):
        pieces = []
        for power, coefficient in enumerate(number.coefficients):
            if not coefficient:
                continue
            if power == 0:
                pieces.append(str(coefficient))
            else:
                root = f'ζ_{number.order}' + (f'^{power}' if power != 1 else '')
                pieces.append(root if coefficient == 1 else '-'+root if coefficient == -1 else f'{coefficient}*{root}')
        return ' + '.join(pieces).replace('+ -', '- ') if pieces else '0'
    raise ValueError('Unexpected exact chain coefficient.')


def _representations(row):
    return ', '.join(f'{name}: {value}' for name, value in row.get('representations', {}).items()) or 'trivial'


def _lie_label(group):
    family, rank = group.get('family'), group.get('rank')
    if family == 'A': return f'su({rank+1})'
    if family == 'B': return f'so({2*rank+1})'
    if family == 'C': return f'sp({2*rank})'
    if family == 'D': return f'so({2*rank})'
    return f'{family}{rank}'


def _group_label(group):
    kind = group.get('kind')
    if kind == 'lie':
        return _lie_label(group) + ' (Lie algebra)'
    if kind == 'u1':
        return 'u(1), charge unit '+str(group.get('charge_unit', 'inferred'))
    if kind == 'cyclic':
        return f"Z_{group['order']}"
    if kind == 'finite':
        return f"FiniteGroup({group['order']},{group['catalog_id']})"
    return str(kind)


def _node_label(node):
    continuous = node.get('residual_symmetry', {}).get('continuous', {})
    classified = continuous.get('algebra', {}).get('regular_classification', {})
    if classified.get('status') == 'complete' and classified.get('label'):
        label = classified['label']
    elif node.get('continuous_dimension') == 0:
        label = 'trivial Lie algebra'
    else:
        label = f"Lie algebra dim={node.get('continuous_dimension', '?')}"
    order = node.get('finite_order', '?')
    return label + (f'; finite order={order}' if order != 1 else '')


def _mermaid_label(value):
    value = str(value).replace('\r', ' ').replace('\n', ' ')
    return value.replace('&', '&amp;').replace('"', '&quot;').replace('<', '&lt;').replace('>', '&gt;').replace('`', '&#96;')


def _graph(lines, solution, max_graph_nodes):
    nodes = solution.get('nodes', [])
    if len(nodes) < 3:
        return
    if len(nodes) > max_graph_nodes:
        lines.extend([f'The graph has {len(nodes)} nodes and exceeds the display limit of {max_graph_nodes}. The JSON file contains all nodes and edges.', ''])
        return
    names = {node['id']: f'n{index}' for index, node in enumerate(nodes)}
    lines.extend(['```mermaid', 'flowchart TD'])
    for node in nodes:
        label = _mermaid_label(str(node['id'])+': '+_node_label(node))
        lines.append(f'    {names[node["id"]]}["{label}"]')
    for edge in solution.get('edges', []):
        if edge.get('from') in names and edge.get('to') in names:
            lines.append(f'    {names[edge["from"]]} --> {names[edge["to"]]}')
    lines.extend(['```', ''])


def _model(lines, heading, model, limit):
    lines.extend([f'## {heading}', '', '**Name** '+_text(model.get('name', '(unnamed)')), ''])
    groups = model.get('groups', [])
    _table(lines, ['Factor', 'Group or algebra', 'Role'],
           [(row.get('id', ''), _group_label(row), row.get('role', '')) for row in groups])
    fields, omitted = _limited(model.get('fields', []), limit)
    _table(lines, ['Field', 'Statistics', 'Lorentz', 'Reality', 'Flavours', 'Representation'],
           [(row.get('id', ''), row.get('statistics', ''), row.get('lorentz', []), row.get('reality', ''),
             row.get('flavours', 1), _representations(row)) for row in fields])
    if omitted:
        lines.extend([f'The table omits {omitted} fields. See the JSON file for the complete input.', ''])


def _inventory(lines, heading, inventory, limit):
    lines.extend([f'### {heading}', ''])
    if not inventory:
        lines.extend(['None.', ''])
        return
    shown, omitted = _limited(inventory, limit)
    _table(lines, ['Statistics', 'Lorentz', 'Representation', 'Dimension per copy', 'Multiplicity'],
           [(row.get('statistics', ''), row.get('lorentz', []), _representations(row),
             row.get('dimension', '?'), row.get('multiplicity', '?')) for row in shown])
    if omitted:
        lines.extend([f'See the JSON file for the remaining {omitted} rows.', ''])


def _matching(lines, matching, limit):
    if not matching:
        lines.extend(['Endpoint spectrum matching results are unavailable.', ''])
        return
    lines.extend(['**Endpoint spectrum matching** '+_text(matching.get('status', 'unavailable')), ''])
    branches = matching.get('branching', {}).get('branches', [])
    if branches:
        shown, omitted = _limited(branches, limit)
        lines.extend(['### Branching of UV fields under the IR group', ''])
        _table(lines, ['Source field', 'IR representation', 'Dimension per copy', 'Multiplicity including flavour', 'Reality'],
               [(row.get('source_field', ''), _representations(row), row.get('dimension', '?'),
                 row.get('multiplicity', '?'), row.get('reality', '')) for row in shown])
        if omitted:
            lines.extend([f'See the JSON file for the remaining {omitted} branches.', ''])
    _inventory(lines, 'Required IR spectrum', matching.get('ir_inventory', []), limit)
    _inventory(lines, 'Missing field components', matching.get('missing', []), limit)
    _inventory(lines, 'Unexplained extra field components', matching.get('excess', []), limit)
    decoupling = matching.get('decoupling', {})
    if decoupling.get('status') == 'assumed':
        _inventory(lines, 'Fields explicitly omitted from the low-energy spectrum', matching.get('declared_omitted_inventory', []), limit)
        lines.extend(['These omissions are input assumptions. The matching does not establish that these fields are heavy enough or that the scales separate. It does not compute Wilson coefficients.', ''])
    else:
        lines.extend(['The input omits no matter fields. The comparison includes every UV matter component restricted to the IR group.', ''])
    lines.extend(['Gauge bosons of broken UV generators remain in the shifted action. Matching the matter spectrum alone cannot justify integrating them out.', ''])


def _vevs(lines, node, limit):
    lines.extend(['### Exact VEVs at '+_text(node['id']), ''])
    records = node.get('vevs', [])
    if not records:
        lines.extend(['Zero background.', ''])
        return
    rows = []
    for record in records:
        for component in record.get('components', []):
            rows.append((record['field'], record.get('flavour', 0), record.get('amplitude', '1'),
                         component['indices'], _coefficient(component['coefficient'])))
    shown, omitted = _limited(rows, limit)
    _table(lines, ['Field', 'Flavour index', 'Real amplitude', 'Internal indices', 'Exact coefficient'], shown)
    lines.extend(['Each component equals its real amplitude times its exact coefficient, with ζ_n = exp(2πi/n). The indices follow the order of group factors in the UV input.', ''])
    if omitted:
        lines.extend([f'The remaining {omitted} nonzero VEV components exceed the display limit. See the JSON file for the full directions.', ''])


def _dynamics(lines, solution, limit):
    entries = solution.get('dynamics', [])
    lines.extend(['### Dynamical checks', ''])
    if not entries:
        lines.extend(['No stationarity or local curvature checks were requested. The chains above establish feasibility only at the level of symmetries and field representations.', ''])
        return
    for entry in entries:
        result = entry.get('result', {})
        lines.extend(['**Chain** '+_text(' → '.join(map(str, entry.get('chain', [])))), '',
                      '**Status** '+_text(result.get('status', 'unavailable'))+' · **Assessment** '+_text(result.get('assessment', 'not_tested')), '',
                      '**Consistency of shared UV couplings** '+_text(result.get('shared_parameter_consistency', 'not_checked')), ''])
        _table(lines, ['Node', 'Stationarity', 'Scalar curvature', 'Local assessment', 'Goldstone rank'],
               [(row.get('id', ''), row.get('stationarity', {}).get('status', 'not_tested'),
                 row.get('scalar_curvature', 'undetermined'), row.get('vacuum_assessment', {}).get('status', 'undetermined'),
                 row.get('goldstones', {}).get('rank', '?')) for row in result.get('stages', [])])
        references = result.get('untested_reference_nodes', [])
        if references:
            lines.extend(['**Untested reference nodes** '+_text(', '.join(row['id'] for row in references)), ''])
        values = list(result.get('common_parameter_point', {}).items())
        if values:
            shown, omitted = _limited(values, limit)
            _table(lines, ['Shared parameter', 'Value'], shown)
            if omitted:
                lines.extend([f'See the JSON file for the remaining {omitted} parameters.', ''])
    lines.extend(['Stationarity and nonnegative quadratic curvature alone cannot establish a physical transition, thermal history, tunnelling, global stability or decoupling of heavy fields.', ''])


def write_chains_markdown(report, path, *, max_rows=80, max_vev_components=80, max_graph_nodes=32):
    """Write a bounded display of a complete machine-readable chain report."""
    for name, value in [('max_rows', max_rows), ('max_vev_components', max_vev_components), ('max_graph_nodes', max_graph_nodes)]:
        if type(value) is not int or value < 1:
            raise ValueError(f'{name} must be a positive integer.')
    if report.get('task') != 'chains':
        raise ValueError('The chains renderer needs a chains report.')
    path = Path(path)
    lines = ['# Model Analysis '+_text(report.get('version', ''))+' · UV → IR symmetry-breaking chains', '',
             '**Search status** '+_text(report.get('status', 'inconclusive')), '',
             _text(report.get('conclusion', 'Interpret this result within the search coverage.')), '',
             'The accompanying JSON contains all inputs, embedding coefficients, node stabilizers, branching rules and calculation conditions. Display limits do not affect the calculation.', '',
             '## Scope of the conclusions', '']
    for key, value in report.get('scope', {}).items():
        lines.append('- **'+_text(key)+'** '+_text(value))
    lines.extend(['', 'The continuous symmetry results concern the Lie algebra of the identity component. Global quotients and disconnected components require separate matching checks.', ''])
    _model(lines, 'UV model', report.get('uv_model', {}), max_rows)
    _model(lines, 'IR model', report.get('ir_model', {}), max_rows)
    solutions = report.get('solutions', [])
    for solution in solutions:
        lines.extend(['## Solution '+_text(solution.get('id', '')), '',
                      '**Endpoint certificate** '+_text(solution.get('endpoint_certification', 'unavailable')), '',
                      '**Full low-energy effective action** '+_text(solution.get('low_energy_effective_action', 'not_certified')), ''])
        paths = solution.get('chains', [])
        for index, nodes in enumerate(paths, 1):
            lines.append(str(index)+'. '+_text(' → '.join(map(str, nodes))))
        lines.append('')
        _graph(lines, solution, max_graph_nodes)
        nodes, omitted = _limited(solution.get('nodes', []), max_rows)
        _table(lines, ['Node', 'Lie algebra and finite factors', 'Gauge dimension', 'Active VEV fields and flavours', 'Stationarity check'],
               [(node['id'], _node_label(node), node.get('gauge_dimension', '?'),
                 ', '.join(f"{row['field']}[{row['flavour']}]" for row in node.get('active_vev_blocks', [])) or 'none',
                 node.get('stationarity', 'not_tested')) for node in nodes])
        if omitted:
            lines.extend([f'See the JSON file for the remaining {omitted} nodes and their exact directions.', ''])
        for node in nodes:
            _vevs(lines, node, max_vev_components)
        _matching(lines, solution.get('endpoint_match'), max_rows)
        _dynamics(lines, solution, max_rows)
        coverage = solution.get('coverage', {})
        lines.extend(['### Chain coverage for this solution', '',
                      '**All VEV subsets of this background enumerated** '+_text(coverage.get('all_vev_subsets_enumerated', False)), '',
                      '**Path search or display truncated** '+_text(coverage.get('paths_truncated', False)), '',
                      _text(coverage.get('scope', '')), ''])
    if not solutions:
        lines.extend(['## No chain certificate found', '',
                      'The lack of a certificate does not rule out a symmetry-breaking chain. Check the embedding search range, spectrum mismatches and VEV search budget.', ''])
        for candidate in report.get('candidates', [])[:max_rows]:
            lines.extend(['### Candidate '+_text(candidate.get('id', '')), '',
                          '**Status** '+_text(candidate.get('status', 'unknown')), ''])
            _matching(lines, candidate.get('endpoint_match'), max_rows)
            for message in candidate.get('diagnostics', []) + candidate.get('candidate_results', []):
                lines.append('- '+_text(message))
            lines.append('')
    lines.extend(['## Search coverage and diagnostics', ''])
    coverage = report.get('search_coverage', {})
    _table(lines, ['Item', 'Value'], [(key, value) for key, value in coverage.items()
                                 if key not in ('continuous_embeddings', 'finite_embeddings', 'limits')])
    for name in ('continuous_embeddings', 'finite_embeddings'):
        if name in coverage:
            lines.extend(['**'+_text(name)+'**', ''])
            _table(lines, ['Item', 'Value'], list(coverage[name].items()))
    if coverage.get('limits'):
        _table(lines, ['Search budget', 'Value'], list(coverage['limits'].items()))
    for message in report.get('diagnostics', []):
        lines.append('- '+_text(message))
    lines.append('')
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('\n'.join(lines), encoding='utf-8')
    return path
