# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Standalone TeX view of the tree-level spectrum and rotated action.

Large matrices/actions are explicitly abbreviated in the human-readable
document; the companion JSON always retains the complete expression graph.
No expression string is evaluated as Python when rendering.
"""

from __future__ import annotations

import ast
from pathlib import Path

import sympy as sp

from .mass_common import parameter_symbols, parse_expression


def _escape(value):
    escaped = {'\\': r'\textbackslash{}', '&': r'\&', '%': r'\%', '$': r'\$',
               '#': r'\#', '_': r'\_', '{': r'\{', '}': r'\}',
               '~': r'\textasciitilde{}', '^': r'\textasciicircum{}'}
    text = str(value).encode('ascii', 'backslashreplace').decode('ascii')
    return ''.join(escaped.get(letter, letter) for letter in text)


def _identifier(value):
    return r'\mathrm{' + _escape(value) + '}'


def _math(value, symbols):
    if value is None:
        return r'\text{undefined}'
    if isinstance(value, dict) and set(value) == {'re', 'im'}:
        value = sp.Float(value['re'], 8) + sp.I*sp.Float(value['im'], 8)
    if isinstance(value, float):
        value = sp.Float(value, 8)
    try:
        context = dict(symbols)
        if isinstance(value, str):
            # Generated rotation and coordinate names need not be parameters.
            nodes = ast.walk(ast.parse(value, mode='eval'))
            functions = {'I', 'pi', 'sqrt', 'conjugate', 're', 'im'}
            for node in nodes:
                if isinstance(node, ast.Name) and node.id not in functions:
                    context.setdefault(node.id, sp.Symbol(node.id))
        expression = parse_expression(value, context)
        names = {symbol: _identifier(str(symbol)) for symbol in expression.free_symbols}
        return sp.latex(expression, symbol_names=names)
    except (ValueError, TypeError, SyntaxError, RecursionError):
        # Unusual algebraic functions remain exact, legible text; never sympify
        # untrusted strings merely to improve the typography.
        return r'\text{\ttfamily ' + _escape(value) + '}'


def _display(lines, equation):
    lines.append(r'\[\fitmath{' + equation + r'}\]')


def _sum(lines, lhs, terms, width=180):
    chunks, current = [], ''
    for term in terms:
        term = str(term)
        signed = term if term.startswith('-') else '+' + term
        if current and len(current) + len(signed) > width:
            chunks.append(current)
            current = ''
        current += signed
    if current:
        chunks.append(current)
    if not chunks:
        _display(lines, lhs + '=0')
        return
    for index, chunk in enumerate(chunks):
        _display(lines, (lhs + '=' if index == 0 else r'\phantom{' + lhs + '=}')
                 + (chunk.lstrip('+') if index == 0 else chunk))


def _matrix(lines, label, matrix, symbols, max_entries):
    if matrix is None:
        lines.append(_escape(label) + ': unavailable.')
        return
    rows = len(matrix)
    cols = len(matrix[0]) if rows else 0
    if not rows or not cols:
        _display(lines, label + r'=\varnothing')
        return
    if rows <= 6 and cols <= 6 and rows*cols <= max_entries:
        contents = r'\\'.join(' & '.join(_math(x, symbols) for x in row) for row in matrix)
        _display(lines, label + r'=\begin{pmatrix}' + contents + r'\end{pmatrix}')
        return
    entries = [(i, j, value) for i, row in enumerate(matrix) for j, value in enumerate(row)
               if value not in ('0', '0.0', 0, None)]
    lines.append(f'The ${label}$ matrix has size ${rows}\\times {cols}$; '
                 'indices below are zero-based and unlisted entries are zero unless this display is abbreviated.')
    if not entries:
        _display(lines, label + rf'=0_{{{rows}\times {cols}}}')
    for i, j, value in entries[:max_entries]:
        _display(lines, rf'({label})_{{{i},{j}}}=' + _math(value, symbols))
    if len(entries) > max_entries:
        lines.append(r'\textbf{Matrix display abbreviated:} ' +
                     f'{len(entries)-max_entries} additional nonzero entries are in the complete JSON matrix.')


def _messages(lines, items):
    for message in items:
        lines.append(r'\par ' + _escape(message))


def _basis_section(lines, report, symbols, max_matrix_entries):
    lines += [r'\section*{Quadratic forms and mass bases}',
              r'The ordering in every displayed matrix is the ordering listed for that sector. '
              r'Columns of a rotation express the original fields in terms of mass coordinates.',
              r'\[s=R_s h,\qquad A_\mu=R_v V_\mu,\qquad \chi_L=U_f n_L.\]',
              r'\[R_s^T K_sR_s=I,\quad R_s^T H R_s=\operatorname{diag}(m_{s,i}^2),\]',
              r'\[R_v^T K_vR_v=I,\quad R_v^T M_v^2R_v=\operatorname{diag}(m_{v,i}^2),\]',
              r'\[U_f^\dagger K_fU_f=I,\qquad U_f^T M_fU_f=\operatorname{diag}(m_{f,i}),\quad m_{f,i}\geq0.\]',
              r'The gauge kinetic metric is retained. Gauge couplings are in the parent trace-metric '
              r'normalization, which can differ from textbook canonical conventions.']
    for name, title, metric, mass, rotation in [
        ('scalar', 'Real scalar coordinates', 'K_s', 'H', 'R_s'),
        ('gauge', 'Real gauge connections', 'K_v', 'M_v^2', 'R_v'),
        ('fermion', 'Left Weyl coordinates', 'K_f', 'M_f', 'U_f'),
    ]:
        sector = report.get(name, {})
        lines.append(r'\subsection*{' + title + '}')
        lines.append('Sector status: ' + _escape(sector.get('status', 'unavailable')) + '.')
        coordinates = sector.get('coordinates', sector.get('basis', []))
        if coordinates:
            lines += [r'\begin{longtable}{r p{0.85\linewidth}}', r'Index & Original coordinate \\ \hline']
            for i, row in enumerate(coordinates):
                description = (str(row.get('id', '')) or
                               ':'.join(str(row.get(key, '')) for key in ('connection', 'generator')))
                if not description.strip(':'):
                    description = str(row)
                lines.append(str(i) + ' & ' + _escape(description) + r'\\')
            lines.append(r'\end{longtable}')
        mass_key = 'mass_matrix' if name == 'fermion' else 'mass_squared_matrix'
        symbolic = sector.get('symbolic', {})
        for key, label in [('kinetic_matrix', metric), (mass_key, mass)]:
            if key in symbolic and symbolic[key] != sector.get(key):
                lines.append('Original symbolic quadratic form, before parameter values and tadpole elimination:')
                _matrix(lines, r'\left.' + label + r'\right|_{\rm original}', symbolic[key], symbols, max_matrix_entries)
        _matrix(lines, metric, sector.get('kinetic_matrix'), symbols, max_matrix_entries)
        _matrix(lines, mass, sector.get(mass_key),
                symbols, max_matrix_entries)
        data = report.get('mass_basis', {}).get(name, {})
        lines.append('Basis status: ' + _escape(data.get('status', 'unavailable')) + '.')
        if data.get('representation') == 'implicit_symbolic_basis':
            lines.append(r'\textbf{Conditional symbolic basis:} rotation entries have not been solved. '
                         r'They are defined by the canonical congruences above, subject to positive kinetic metric.')
        _messages(lines, ['Method: ' + data['method']] if 'method' in data else [])
        if data.get('missing_parameters'):
            lines.append('Parameters required for a numerical basis: ' +
                         ', '.join(_escape(x) for x in data['missing_parameters']) + '.')
        if 'rotation' in data:
            if data.get('representation') == 'implicit_symbolic_basis':
                lines.append('The JSON report contains the full indexed symbolic rotation matrix.')
            else:
                _matrix(lines, rotation, data['rotation'], symbols, max_matrix_entries)
        for key, label in [('mass_squared', r'm_i^2'), ('masses', 'm_i')]:
            values = data.get(key)
            if values is not None:
                for i, value in enumerate(values):
                    indexed = rf'm_{{{i}}}' + ('^2' if key == 'mass_squared' else '')
                    _display(lines, indexed + '=' + _math(value, symbols))
        _messages(lines, data.get('nonnegative_conditions', []) + data.get('domain_conditions', []) +
                  data.get('conditions', []) + sector.get('diagnostics', []) + data.get('diagnostics', []))
        if 'verification' in data:
            lines.append(r'\par Independent congruence checks:')
            _messages(lines, [key.replace('_', ' ') + ': ' + str(value)
                              for key, value in data['verification'].items()])


def _node(identifier, kind='linear', lorentz=None):
    index = str(identifier).rsplit('_', 1)[-1]
    symbol = {'linear': r'\ell', 'derivative': r'\mathcal D', 'curvature': r'\mathcal F'}[kind]
    return symbol + '_{' + _escape(index) + (',' + str(lorentz) if lorentz is not None else '') + '}'


def _field(term, gauge=False):
    value = _identifier(term['field'])
    spin = term.get('spin')
    if spin is not None:
        value += '_{' + str(spin) + '}'
    if gauge:
        value += r'_{\mu}'
    if term.get('conjugated'):
        value = r'\overline{' + value + '}'
    return value


def _product(coefficient, factors, symbols):
    coefficient = _math(coefficient, symbols)
    if not factors:
        return coefficient
    joined = r'\,'.join(factors)
    if coefficient == '1':
        return joined
    if coefficient == '-1':
        return '-' + joined
    return r'\left(' + coefficient + r'\right)\,' + joined


def _limited(lines, rows, limit, description):
    if len(rows) > limit:
        lines.append(r'\textbf{Display abbreviated:} showing the first ' + str(limit) +
                     ' of ' + str(len(rows)) + ' ' + description + '. All records remain in the complete JSON action.')
    return rows[:limit]


def _action_section(lines, report, symbols, max_action_rows):
    action = report.get('mass_lagrangian', {})
    lines += [r'\section*{Lagrangian in mass coordinates}',
              'Action status: ' + _escape(action.get('status', 'unavailable')) + '. '
              'Basis status: ' + _escape(action.get('basis_status', 'unspecified')) + '.',
              r'This is a factorized classical action: every $\ell$ below is an explicit linear form in '
              r'$h_i$, left Weyl fields $n_i$, or real gauge fields $V_{i\mu}$. Products of fermionic '
              r'linear forms retain the displayed order. Hermitian-conjugate contributions are already included.',
              r'\[\mathcal L=\mathcal L_{\rm gauge}+\mathcal L_{\rm kin}+\mathcal L_{\rm local}+C_{\rm vac}.\]']
    if action.get('basis_status') == 'implicit_conditional':
        lines.append(r'\textbf{The action depends on unsolved rotation entries.} It becomes an explicit '
                     r'mass-eigenstate action after those canonical congruences are solved or numerical parameters are supplied.')
    if 'linear_forms' not in action:
        _messages(lines, action.get('diagnostics', ['The rotated action is unavailable.']))
        return
    _display(lines, 'C_{\rm vac}=' + _math(action.get('vacuum_energy', 0), symbols))
    lines.append(r'\subsection*{Component linear forms}')
    form_budget = max_action_rows
    shown_forms = 0
    for row in action['linear_forms']:
        if form_budget <= 0:
            break
        gauge = len(row['source']) == 2
        source = ', '.join(map(str, row['source']))
        lines.append(r'\noindent Source: \texttt{' + _escape(source) + '}.')
        selected = row['terms'][:form_budget]
        terms = [_product(term['coefficient'], [_field(term, gauge)], symbols) for term in selected]
        lhs = _node(row['id'], lorentz=r'\mu' if gauge else None)
        if len(selected) < len(row['terms']):
            lhs = r'\left.' + lhs + r'\right|_{\rm displayed}'
            lines.append(r'\textbf{Linear-form display abbreviated:} further summands are in the JSON.')
        _sum(lines, lhs, terms)
        form_budget -= max(1, len(selected))
        shown_forms += 1
    if shown_forms < len(action['linear_forms']):
        lines.append(r'\textbf{Linear-form display abbreviated:} ' +
                     str(len(action['linear_forms'])-shown_forms) +
                     ' additional linear forms are defined in the complete JSON action.')
    lines.append(r'\subsection*{Local scalar, mass and Yukawa interactions}')
    all_local = sum(len(term['summands']) for term in action.get('local_terms', []))
    shown = 0
    _display(lines, r'\mathcal L_{\rm local}=\sum_r J_r')
    for i, operator in enumerate(action.get('local_terms', [])):
        if shown >= max_action_rows:
            break
        selected = operator['summands'][:max_action_rows-shown]
        lines.append('Source coefficient: ' + _escape(operator['source_parameter']) +
                     '; sector: ' + _escape(operator['kind']) + '.')
        lhs = f'J_{{{i}}}'
        if len(selected) < len(operator['summands']):
            lhs = r'\left.' + lhs + r'\right|_{\rm displayed}'
        _sum(lines, lhs, [_product(term['coefficient'],
                                         [_node(ref) for ref in term['ordered_factors']], symbols)
                                 for term in selected])
        shown += len(selected)
    if shown < all_local:
        lines.append(r'\textbf{Local-action display abbreviated:} ' + str(all_local-shown) +
                     ' additional ordered monomials are in the complete JSON action.')
    lines.append(r'\subsection*{Covariant derivatives and matter kinetic terms}')
    for row in _limited(lines, action.get('covariant_derivatives', []), max_action_rows, 'covariant derivatives'):
        terms = [r'\partial_\mu ' + _node(row['partial_derivative_of'])]
        terms += [_product(term['coefficient'], [_node(term['gauge_linear_form'], lorentz=r'\mu'),
                                                 _node(term['matter_linear_form'])], symbols)
                  for term in row['connection_terms']]
        terms += [_product(term['coefficient'], [_node(term['gauge_linear_form'], lorentz=r'\mu')], symbols)
                  for term in row['background_terms']]
        _sum(lines, _node(row['id'], 'derivative', r'\mu'), terms)
    kinetic = _limited(lines, action.get('matter_kinetic', []), max_action_rows, 'kinetic contractions')
    terms = []
    for row in kinetic:
        if row['kind'] == 'scalar':
            factors = [_node(row['left_covariant_derivative'], 'derivative', r'\mu') + '^*',
                       _node(row['right_covariant_derivative'], 'derivative', r'\nu'), r'\eta^{\mu\nu}']
        else:
            factors = [_node(row['left_linear_form']),
                       _node(row['right_covariant_derivative'], 'derivative', row['derivative_lorentz_index'])]
        terms.append(_product(row['coefficient'], factors, symbols))
    lhs = r'\mathcal L_{\rm kin}'
    if len(kinetic) < len(action.get('matter_kinetic', [])):
        lhs = r'\left.' + lhs + r'\right|_{\rm displayed}'
    _sum(lines, lhs, terms)
    lines += [r'\subsection*{Nonlinear gauge curvatures}',
              r'Connections are rotated inside the nonlinear curvature; the $AA$ vertices are retained.']
    for row in _limited(lines, action.get('curvatures', []), max_action_rows, 'curvatures'):
        ref = row['antisymmetrized_derivative_of']
        terms = [r'\partial_\mu ' + _node(ref, lorentz=r'\nu'),
                 r'-\partial_\nu ' + _node(ref, lorentz=r'\mu')]
        terms += [_product(term['coefficient'], [_node(term['mu_linear_form'], lorentz=r'\mu'),
                                                 _node(term['nu_linear_form'], lorentz=r'\nu')], symbols)
                  for term in row['nonlinear_terms']]
        _sum(lines, _node(row['id'], 'curvature', r'\mu\nu'), terms)
    gauge = _limited(lines, action.get('gauge_kinetic', []), max_action_rows, 'gauge contractions')
    terms = []
    for row in gauge:
        right = _node(row['right_curvature'], 'curvature')
        if row.get('right_dual'):
            right = r'\widetilde{' + right + '}'
        terms.append(_product(row['coefficient'], [_node(row['left_curvature'], 'curvature'),
                                                  r'\mathbin{\cdot}', right], symbols))
    lhs = r'\mathcal L_{\rm gauge}'
    if len(gauge) < len(action.get('gauge_kinetic', [])):
        lhs = r'\left.' + lhs + r'\right|_{\rm displayed}'
    _sum(lines, lhs, terms)
    lines.append(r'The curvature dot contracts both Lorentz indices. All unshown records, source maps, '
                 r'coefficients and conjugation conventions are retained in the companion JSON.')
    _messages(lines, action.get('diagnostics', []))


def write_spectrum_latex(report, destination, *, max_matrix_entries=96, max_action_rows=160):
    """Write a standalone report including the actual factorized rotated action.

    Every tadpole is shown. Large matrices and expression-graph sections have
    explicit display limits only; these never alter the machine report.
    """
    if report.get('task') != 'spectrum':
        raise ValueError('Spectrum rendering requires a spectrum report.')
    for name, value in [('max_matrix_entries', max_matrix_entries), ('max_action_rows', max_action_rows)]:
        if type(value) is not int or value < 1:
            raise ValueError(f'{name} must be a positive integer.')
    symbols = parameter_symbols(report)
    for row in report.get('mass_lagrangian', {}).get('symbols', []):
        symbols.setdefault(row['id'], sp.Symbol(row['id'], real=True) if row.get('type') == 'real' else sp.Symbol(row['id']))
    lines = [r'\documentclass[10pt]{article}', r'\usepackage[T1]{fontenc}',
             r'\usepackage{amsmath,amssymb,longtable,graphicx}', r'\usepackage[margin=21mm]{geometry}',
             r'\allowdisplaybreaks', r'\setlength{\parindent}{0pt}',
             r'\newsavebox{\equationbox}',
             r'\newcommand{\fitmath}[1]{\sbox{\equationbox}{$\displaystyle #1$}'
             r'\ifdim\wd\equationbox>\linewidth\resizebox{\linewidth}{!}{\usebox{\equationbox}}'
             r'\else\usebox{\equationbox}\fi}',
             r'\begin{document}', r'\section*{Tree-level spectrum and mass-basis Lagrangian}',
             'Model Analysis ' + _escape(report.get('version', '')) + '. '
             'Calculation status: ' + _escape(report.get('status', 'unavailable')) + '.',
             'Parent action status: ' + _escape(report.get('parent_action_status', 'unavailable')) + '.',
             _escape(report.get('conventions', {}).get('scope', '')),
             r'Numerical entries are displayed to finite precision; the JSON companion retains the reported values. '
             r'Zero scalar curvatures alone do not establish stability in flat directions.',
             r'\section*{Background potential and stationarity}']
    _display(lines, 'V_0=' + _math(report.get('scalar', {}).get('background_potential'), symbols))
    stationarity = report.get('stationarity', {})
    lines.append('Stationarity status: ' + _escape(stationarity.get('status', 'unavailable')) + '.')
    lines.append(r'Each equation is a derivative in an independent real direction, including fields with zero VEV: '
                 r'$t_i=\left.\partial V/\partial s_i\right|_{s=0}=0$.')
    original = stationarity.get('original_equations', stationarity.get('equations', []))
    evaluated = {row['coordinate']: row for row in stationarity.get('equations', [])}
    for row in original:
        lhs = r't_{' + _identifier(row['coordinate']) + '}'
        _display(lines, lhs + '=' + _math(row['expression'], symbols) + r'\overset{!}{=}0')
        residual = evaluated.get(row['coordinate'], row)
        if residual['expression'] != row['expression']:
            _display(lines, r'\left.' + lhs + r'\right|_{\rm applied\ relations}='
                     + _math(residual['expression'], symbols))
        lines.append('Evaluated equation status: ' + _escape(residual.get('status', 'unavailable')) + '.')
    solved = report.get('tadpole_solution', {})
    lines.append('Parameter elimination: ' + _escape(solved.get('status', 'unavailable')) + '.')
    for name, value in solved.get('solutions', {}).items():
        _display(lines, _identifier(name) + '=' + _math(value, symbols))
    _messages(lines, solved.get('conditions', []) + solved.get('diagnostics', []))
    if report.get('parameter_values'):
        lines.append(r'\subsection*{Applied parameter values and relations}')
        for name, value in report['parameter_values'].items():
            _display(lines, _identifier(name) + '=' + _math(value, symbols))
    _basis_section(lines, report, symbols, max_matrix_entries)
    lines.append(r'\section*{Gauge directions and vacuum assessment}')
    goldstones = report.get('goldstones', {})
    for key in ('rank', 'ward_identity', 'removed_from_lagrangian'):
        if key in goldstones:
            lines.append(_escape(key) + ': ' + _escape(goldstones[key]) + r'.\par')
    lines.append('Local assessment: ' + _escape(report.get('vacuum_assessment', {}).get('status', 'undetermined')) + '.')
    _messages(lines, [report.get('vacuum_assessment', {}).get('scope', ''),
                      report.get('vacuum_assessment', {}).get('flat_directions', '')])
    _action_section(lines, report, symbols, max_action_rows)
    lines.append(r'\end{document}')
    destination = Path(destination)
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    return destination
