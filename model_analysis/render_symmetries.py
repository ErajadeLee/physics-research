"""Chinese Markdown summaries of anomaly checks and exact rephasing witnesses."""

from __future__ import annotations

from html import escape
from itertools import islice
from pathlib import Path


_STATUS = {
    'not_requested': '未请求量子检验', 'not_available': '未安装 Quantum Analysis，未检验',
    'passed': '已检项通过', 'failed': '存在非零系数', 'partial': '未完整检查',
    'complete': '计算完成', 'minimal_found': '找到最小关闭集合',
    'already_forbidden': '原有对称性已禁止', 'not_established': '未找到保护证据',
    'inconclusive': '未确定', 'enhanced': '对称性增强',
    'no_enhancement': '未发现重相位增强', 'not_tested': '未检查',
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
        lines.extend([f'本表只显示前 {limit} 行，其余结果见完整 JSON。', ''])


def _status(value):
    return _STATUS.get(value, value or '未报告')


def _diagnostics(lines, diagnostics):
    if diagnostics:
        lines.extend(['- ' + _text(x) for x in diagnostics])
        lines.append('')


def _anomalies(lines, report):
    if report.get("status") in ("not_available", "not_requested"):
        lines.extend(["## 规范反常", "", _status(report["status"]) + "。本报告仅给出经典选择定则。", ""])
        return
    checks = report.get('checks', [])
    lines.extend(['## 规范反常', '', '检查结果为 **' + _text(_status(report.get('status'))) + '**。'
                  '局域反常采用左手 Weyl 正号、右手 Weyl 负号，已计入代数和其他群的表示维数。', ''])
    for global_test, heading in [(False, '局域规范与引力混合反常'), (True, '整体反常的 Witten 奇偶检验')]:
        selected = [r for r in checks if r['kind'].endswith('_Witten') == global_test]
        if not selected:
            continue
        lines.extend(['### ' + heading, ''])
        def contributions(row):
            return '，'.join(f"{term['field']}={term['value'] if term['value'] is not None else '?'}"
                             for term in row.get('contributions', []) if term['value'] not in ('0', 0)) or '—'
        _table(lines, ['类别', '群因子', '模 2' if global_test else '总系数', '结论', '非零或未知的逐场贡献'],
               ((r['kind'], ' × '.join(r['factors']), r['value'] if r['value'] is not None else '?',
                 _status(r.get('status')), contributions(r)) for r in selected))
    if not checks:
        lines.extend(['未列出可检查的连续规范反常通道。', ''])
    lines.extend(['Witten 检验限定于自旋流形上的普通 SU(2) 和 Sp 情形。没有认证一般整体商群、'
                  '离散规范反常或非自旋流形上的反常。', ''])
    _diagnostics(lines, report.get('diagnostics'))


def _charges(mapping):
    return '，'.join(f'{field}={value}' for field, value in mapping.items() if value) or '0'


def _mixed_summary(mixed):
    """Preserve the distinction between the gauge and gravitational channels."""
    if not mixed:
        return '未报告'
    flags = []
    for row in mixed.get('checks', []):
        if row.get('status') == 'passed':
            continue
        factors = ' × '.join(row.get('factors', []))
        kind = '引力混合' if row['kind'] == 'gravity2_X' else f"规范混合 {row['kind']}({factors})"
        value = row.get('value')
        flags.append(f"{kind}={value if value is not None else '?'}")
    if flags and mixed.get('status') == 'partial':
        flags.append('检查不完整')
    return '，'.join(flags) if flags else _status(mixed.get('status'))


def _generators(report):
    order = report.get('field_order', [])
    for key, label in [('action', '作用量'), ('vacuum', '指定背景')]:
        if key == 'vacuum' and not report.get('vev_fields'):
            continue
        phase = report.get(key) or {}
        for group, name in [('total', '全部'), ('additional', '额外')]:
            data = phase.get(group)
            if not data:
                continue
            currents = phase.get('additional_current_checks', []) if group == 'additional' else []
            for index, charges in enumerate(data.get('continuous', []), start=1):
                mixed = _mixed_summary(currents[index-1]) if index <= len(currents) else '—'
                yield label, name, f'U(1) #{index}', '—', _charges(dict(zip(order, charges))), mixed
            for gen in data.get('finite', []):
                yield label, name, f"Z{gen['order']}", gen['denominator'], _charges(dict(zip(order, gen['charges']))), '未检查'
            if not data.get('finite') and not data.get('continuous'):
                yield label, name, '平凡群', '—', '—', '—'


def _witness(w):
    if not w:
        return '—'
    q = _charges(w.get('charges', {}))
    weight = w.get('target_charge', '?')
    if w['type'] == 'finite':
        return f"有限相位 q/{w['denominator']} 圈，q 为 {q}，目标电荷 {weight}（模 {w['denominator']}）"
    detail = _mixed_summary(w.get('mixed_anomalies'))
    return f"U(1) 电荷 {q}，目标电荷 {weight}，流的反常检验结果为 {detail}"


def _solutions(targets):
    for target in targets:
        for solution in target.get('solutions') or [None]:
            removed = ('、'.join(solution['set_to_zero']) or '无需关闭') if solution else '—'
            count = target.get('declared_invariant_count')
            yield (target['id'], ' '.join(target.get('factors', [])), count if count is not None else '未检验',
                   _status(target.get('status')),
                   target['minimum_size'] if target.get('minimum_size') is not None else '—',
                   removed, _witness(solution.get('witness')) if solution else '—')


def _symmetries(lines, report):
    lines.extend(['## 重相位对称性', '', '场顺序为 ' + _text('、'.join(report.get('field_order', [])) or '空') + '。', ''])
    vevs = report.get('vev_fields', [])
    lines.extend(['要求整体相位固定的 VEV 场为 ' + _text('、'.join(vevs)) + '。' if vevs else
                  '未指定非零 VEV，不增加背景约束。', ''])
    lines.extend(['每个场多重态共用一个相位。额外对称性已按已知相位变换取商。'
                  '有限生成元按 q/d 圈作用，d 是原场相位的分母，可以与商群中生成元的阶不同。表中省略零电荷。', ''])
    _table(lines, ['范围', '类别', '生成元', '分母 d', '电荷 q', '流的混合反常'], _generators(report))
    if report.get('set_to_zero'):
        lines.extend(['初始已关闭的相互作用块为 ' + _text('、'.join(report['set_to_zero'])) + '。', ''])
    if report.get('protection'):
        lines.extend(['## 目标选择定则', '', '最小性按搜索范围内需要同时关闭的相互作用块数计算。'
                      '同一块包括独立收缩及其 Hermitian 共轭。', ''])
        _table(lines, ['目标', '场乘积', '原有不变量数', '相位检验', '最少块数', '额外关闭集合', '证据'],
               _solutions(report['protection']))
        for target in report['protection']:
            if target.get('declared_invariant_count') == 0:
                lines.extend([f"目标 {_text(target['id'])} 在已声明的对称性、Lorentz 和统计约束下没有无导数不变量。"
                              '表中仅检验该场乘积的重相位，关闭集合不代表生成该算符所必需的条件。', ''])
            elif target.get('declared_invariant_count') is None:
                lines.extend([f"目标 {_text(target['id'])} 仅检验了相位，未核实是否存在不变量。", ''])
            if target.get('trial_limit_reached'):
                lines.extend([f"目标 {_text(target['id'])} 已达到尝试次数上限，可能还有未列出的解。", ''])
            elif target.get('size_limit_reached'):
                lines.extend([f"目标 {_text(target['id'])} 已达到关闭块数上限，更大的集合尚未检查。", ''])
    if report.get('naturalness'):
        lines.extend(['## 小耦合的对称性保护', '', '逐块关闭后检验该块本身是否带恢复的重相位电荷。', ''])
        _table(lines, ['关闭的块', '作用量结论', '作用量证据', '指定背景证据'],
               ((row['id'], _status(row['status']), _witness(row.get('witness')), _witness(row.get('vacuum_witness')))
                for row in report['naturalness']))
    if report.get('blocks'):
        lines.extend(['## 相互作用块', '', '场名前的波浪号表示共轭。约束行的列按前述场顺序排列。', ''])
        _table(lines, ['编号', '初始状态', '场乘积', '独立收缩数', '相位约束行'],
               ((row['id'], '启用' if row.get('active', True) else '关闭', ' '.join(row['factors']),
                 row['invariant_count'], ', '.join(map(str, row['row'])))
                for row in report['blocks']))
    lines.extend(['经典选择定则只给出对称性保护的充分条件。未找到证据不能推出振幅非零。'
                  '连续全局流的混合反常可能影响量子守恒，需与规范反常分开判断。'
                  '本分析未计算完整重整化、真空稳定性或非微扰效应。', ''])


def write_symmetry_markdown(report, path):
    """Write a bounded summary without modifying the authoritative JSON report."""
    task = report.get('task')
    if task not in ('anomalies', 'symmetries'):
        raise ValueError('Expected an anomalies or symmetries report.')
    title = '规范反常检验' if task == 'anomalies' else '对称性与选择定则'
    lines = ['# Model Analysis ' + _text(report.get('version', '')) + ' · ' + title, '']
    name = report.get('structured_input', {}).get('name')
    if name:
        lines.extend(['模型为 ' + _text(name) + '。', ''])
    if task == 'symmetries':
        lines.extend(['对称性分析状态为 **' + _text(_status(report.get('status'))) + '**。', ''])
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
