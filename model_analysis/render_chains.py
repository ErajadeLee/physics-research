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
        lines.extend([f'图含 {len(nodes)} 个节点，超过显示上限 {max_graph_nodes}；完整节点和边保存在 JSON。', ''])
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
    lines.extend([f'## {heading}', '', '**名称：** '+_text(model.get('name', '(unnamed)')), ''])
    groups = model.get('groups', [])
    _table(lines, ['因子', '群或代数', '角色'],
           [(row.get('id', ''), _group_label(row), row.get('role', '')) for row in groups])
    fields, omitted = _limited(model.get('fields', []), limit)
    _table(lines, ['场', '统计', 'Lorentz', '实性', '味数', '表示'],
           [(row.get('id', ''), row.get('statistics', ''), row.get('lorentz', []), row.get('reality', ''),
             row.get('flavours', 1), _representations(row)) for row in fields])
    if omitted:
        lines.extend([f'其余 {omitted} 个场未在本文显示；完整输入见 JSON。', ''])


def _inventory(lines, heading, inventory, limit):
    lines.extend([f'### {heading}', ''])
    if not inventory:
        lines.extend(['无。', ''])
        return
    shown, omitted = _limited(inventory, limit)
    _table(lines, ['统计', 'Lorentz', '表示', '单份维数', '重数'],
           [(row.get('statistics', ''), row.get('lorentz', []), _representations(row),
             row.get('dimension', '?'), row.get('multiplicity', '?')) for row in shown])
    if omitted:
        lines.extend([f'其余 {omitted} 行见 JSON。', ''])


def _matching(lines, matching, limit):
    if not matching:
        lines.extend(['尚无可用的端点场谱匹配结果。', ''])
        return
    lines.extend(['**端点场谱匹配：** '+_text(matching.get('status', 'unavailable')), ''])
    branches = matching.get('branching', {}).get('branches', [])
    if branches:
        shown, omitted = _limited(branches, limit)
        lines.extend(['### UV 场在 IR 群下的分支', ''])
        _table(lines, ['来源场', 'IR 表示', '单份维数', '含味重数', '实性'],
               [(row.get('source_field', ''), _representations(row), row.get('dimension', '?'),
                 row.get('multiplicity', '?'), row.get('reality', '')) for row in shown])
        if omitted:
            lines.extend([f'其余 {omitted} 条分支保存在 JSON。', ''])
    _inventory(lines, 'IR 所需的场谱', matching.get('ir_inventory', []), limit)
    _inventory(lines, '缺少的场分量', matching.get('missing', []), limit)
    _inventory(lines, '未解释的额外场分量', matching.get('excess', []), limit)
    decoupling = matching.get('decoupling', {})
    if decoupling.get('status') == 'assumed':
        _inventory(lines, '显式声明从低能谱中省略的场', matching.get('declared_omitted_inventory', []), limit)
        lines.extend(['这些省略是输入假设；本匹配没有证明其质量足够重、尺度分离成立，或计算 Wilson 系数。', ''])
    else:
        lines.extend(['未声明省略物质场；比较包含全部受限 UV 物质分量。', ''])
    lines.extend(['破缺的 UV 规范玻色子仍存在于移位后的作用量；其低能消去不由物质场谱匹配证明。', ''])


def _vevs(lines, node, limit):
    lines.extend(['### '+_text(node['id'])+' 的精确 VEV', ''])
    records = node.get('vevs', [])
    if not records:
        lines.extend(['零背景。', ''])
        return
    rows = []
    for record in records:
        for component in record.get('components', []):
            rows.append((record['field'], record.get('flavour', 0), record.get('amplitude', '1'),
                         component['indices'], _coefficient(component['coefficient'])))
    shown, omitted = _limited(rows, limit)
    _table(lines, ['场', '味指标', '实幅度', '内部指标', '精确系数'], shown)
    lines.extend(['每个分量等于“实幅度 × 精确系数”；ζ_n 表示 exp(2πi/n)。指标与 UV 输入的群因子顺序一致。', ''])
    if omitted:
        lines.extend([f'另有 {omitted} 个非零 VEV 分量超过显示上限；完整方向见 JSON。', ''])


def _dynamics(lines, solution, limit):
    entries = solution.get('dynamics', [])
    lines.extend(['### 动力学检查', ''])
    if not entries:
        lines.extend(['未请求驻点与局部曲率检查。以上链是对称性及场表示层面的可行见证。', ''])
        return
    for entry in entries:
        result = entry.get('result', {})
        lines.extend(['链：'+_text(' → '.join(map(str, entry.get('chain', [])))), '',
                      '状态：'+_text(result.get('status', 'unavailable'))+'；判断：'+_text(result.get('assessment', 'not_tested')), '',
                      '同一组 UV 耦合：'+_text(result.get('shared_parameter_consistency', 'not_checked')), ''])
        _table(lines, ['节点', '驻点条件', '标量二次曲率', '局部判断', 'Goldstone 秩'],
               [(row.get('id', ''), row.get('stationarity', {}).get('status', 'not_tested'),
                 row.get('scalar_curvature', 'undetermined'), row.get('vacuum_assessment', {}).get('status', 'undetermined'),
                 row.get('goldstones', {}).get('rank', '?')) for row in result.get('stages', [])])
        references = result.get('untested_reference_nodes', [])
        if references:
            lines.extend(['未检验的参考节点：'+_text(', '.join(row['id'] for row in references)), ''])
        values = list(result.get('common_parameter_point', {}).items())
        if values:
            shown, omitted = _limited(values, limit)
            _table(lines, ['共用参数', '值'], shown)
            if omitted:
                lines.extend([f'其余 {omitted} 个参数见 JSON。', ''])
    lines.extend(['局部驻点与非负二次曲率不能单独证明物理转变、热历史、隧穿、全局稳定性或重场可消去。', ''])


def write_chains_markdown(report, path, *, max_rows=80, max_vev_components=80, max_graph_nodes=32):
    """Write a bounded display of a complete machine-readable chain report."""
    for name, value in [('max_rows', max_rows), ('max_vev_components', max_vev_components), ('max_graph_nodes', max_graph_nodes)]:
        if type(value) is not int or value < 1:
            raise ValueError(f'{name} must be a positive integer.')
    if report.get('task') != 'chains':
        raise ValueError('The chains renderer needs a chains report.')
    path = Path(path)
    lines = ['# Model Analysis '+_text(report.get('version', ''))+'：UV → IR 破缺链', '',
             '**搜索状态：** '+_text(report.get('status', 'inconclusive')), '',
             _text(report.get('conclusion', '请结合搜索覆盖范围解释结果。')), '',
             '完整输入、嵌入系数、节点稳定子、分支及计算条件保存在伴随 JSON 文件；本文件的显示预算不改变计算结果。', '',
             '## 结论适用范围', '']
    for key, value in report.get('scope', {}).items():
        lines.append('- **'+_text(key)+'：** '+_text(value))
    lines.extend(['', '连续对称性结论针对单位连通分支的李代数；不能据此自动认定全局商群或其他非连通部分已匹配。', ''])
    _model(lines, 'UV 模型', report.get('uv_model', {}), max_rows)
    _model(lines, 'IR 模型', report.get('ir_model', {}), max_rows)
    solutions = report.get('solutions', [])
    for solution in solutions:
        lines.extend(['## 解 '+_text(solution.get('id', '')), '',
                      '**端点证书：** '+_text(solution.get('endpoint_certification', 'unavailable')), '',
                      '**完整低能有效作用量：** '+_text(solution.get('low_energy_effective_action', 'not_certified')), ''])
        paths = solution.get('chains', [])
        for index, nodes in enumerate(paths, 1):
            lines.append(str(index)+'. '+_text(' → '.join(map(str, nodes))))
        lines.append('')
        _graph(lines, solution, max_graph_nodes)
        nodes, omitted = _limited(solution.get('nodes', []), max_rows)
        _table(lines, ['节点', '连续代数及有限部分', '规范维数', '活动 VEV 场/味', '驻点检查'],
               [(node['id'], _node_label(node), node.get('gauge_dimension', '?'),
                 ', '.join(f"{row['field']}[{row['flavour']}]" for row in node.get('active_vev_blocks', [])) or 'none',
                 node.get('stationarity', 'not_tested')) for node in nodes])
        if omitted:
            lines.extend([f'其余 {omitted} 个节点及其精确方向见 JSON。', ''])
        for node in nodes:
            _vevs(lines, node, max_vev_components)
        _matching(lines, solution.get('endpoint_match'), max_rows)
        _dynamics(lines, solution, max_rows)
        coverage = solution.get('coverage', {})
        lines.extend(['### 此解的链覆盖范围', '',
                      '枚举全部该背景 VEV 子集：'+_text(coverage.get('all_vev_subsets_enumerated', False)), '',
                      '路径显示/搜索截断：'+_text(coverage.get('paths_truncated', False)), '',
                      _text(coverage.get('scope', '')), ''])
    if not solutions:
        lines.extend(['## 尚未获得链证书', '',
                      '未找到证书不等同于证明不存在破缺链；应检查群嵌入搜索范围、场谱差异和 VEV 搜索预算。', ''])
        for candidate in report.get('candidates', [])[:max_rows]:
            lines.extend(['### 候选 '+_text(candidate.get('id', '')), '',
                          '状态：'+_text(candidate.get('status', 'unknown')), ''])
            _matching(lines, candidate.get('endpoint_match'), max_rows)
            for message in candidate.get('diagnostics', []) + candidate.get('candidate_results', []):
                lines.append('- '+_text(message))
            lines.append('')
    lines.extend(['## 搜索覆盖与诊断', ''])
    coverage = report.get('search_coverage', {})
    _table(lines, ['项目', '值'], [(key, value) for key, value in coverage.items()
                                 if key not in ('continuous_embeddings', 'finite_embeddings', 'limits')])
    for name in ('continuous_embeddings', 'finite_embeddings'):
        if name in coverage:
            lines.extend(['**'+_text(name)+'**', ''])
            _table(lines, ['项目', '值'], list(coverage[name].items()))
    if coverage.get('limits'):
        _table(lines, ['搜索预算', '值'], list(coverage['limits'].items()))
    for message in report.get('diagnostics', []):
        lines.append('- '+_text(message))
    lines.append('')
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('\n'.join(lines), encoding='utf-8')
    return path
