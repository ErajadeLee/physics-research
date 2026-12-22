# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Render the compiled action in LaTeX, using JSON for exact basis metadata."""

from fractions import Fraction
from pathlib import Path


def _name(identifier):
    return r'\mathrm{' + identifier.replace('_', r'\_') + '}'


def _number(value):
    if isinstance(value, dict):
        order = value['cyclotomic_order']
        terms = [f'{_number(coefficient)}\\zeta_{{{order}}}^{{{power}}}' if power else _number(coefficient)
                 for power, coefficient in enumerate(value['coefficients']) if Fraction(coefficient)]
        return r'\left(' + '+'.join(terms).replace('+-', '-') + r'\right)'
    rational = Fraction(value)
    if rational.denominator == 1:
        return str(rational.numerator)
    sign = '-' if rational < 0 else ''
    return sign + rf'\frac{{{abs(rational.numerator)}}}{{{rational.denominator}}}'


def _component(labels):
    species, *indices = labels
    conjugated = species.startswith('~')
    name = _name(species.lstrip('~'))
    if conjugated:
        name = rf'\overline{{{name}}}'
    return name + '_{' + ','.join(map(str, indices)) + '}'


def _polynomial_lines(polynomial):
    lines, current = [], ''
    for term in polynomial:
        coefficient = term['coefficient']
        magnitude = '' if coefficient == 1 else '-' if coefficient == -1 else _number(coefficient)
        mono = magnitude + r'\,'.join(map(_component, term['components']))
        mono = mono if mono.startswith('-') else '+' + mono
        if current and len(current) + len(mono) > 145:
            lines.append(current)
            current = ''
        current += mono
    if current:
        lines.append(current)
    return lines or ['0']


def write_latex(report, destination):
    destination = Path(destination)
    lines = [r'\documentclass[11pt]{article}', r'\usepackage{amsmath,amssymb}', r'\usepackage[margin=22mm]{geometry}',
             r'\allowdisplaybreaks', r'\begin{document}', r'\section*{Compiled Lagrangian}',
             'Classical four-dimensional action. Status: ' + report['status'] + '.',
             r'\[\mathcal L=\mathcal L_{\mathrm{gauge}}+\mathcal L_{\mathrm{kin}}'
             r'-c_{\mathrm{vacuum}}+\mathcal L_{\mathrm{local}}.\]',
             r'\begin{align*}',
             r'D_\mu&=\partial_\mu+\sum_{f,a}g_f A^a_{f\mu}T^f_a,\\',
             r'F^a_{f\mu\nu}&=\partial_\mu A^a_{f\nu}-\partial_\nu A^a_{f\mu}'
             r'+g_f f^a_{f,bc}A^b_{f\mu}A^c_{f\nu}.', r'\end{align*}']
    gauge = report['gauge']
    gauge_rows = []
    for term in gauge['gauge_kinetic_terms'] + gauge['abelian_mixing'] + gauge['topological_terms']:
        left, right = _name(term['left']), _name(term['right'])
        if term.get('right_dual'):
            right = rf'\widetilde{{{right}}}'
        metric = ''
        if 'metric_from' in term:
            metric = r'h^{(' + _name(term['factor']) + r')}_{ab}\,'
            left, right = left + '^a', right + '^b'
        parameter = _name(term['coupling']) if 'coupling' in term else ''
        sign = '-' if Fraction(term['prefactor']) < 0 else '+'
        gauge_rows.append(sign + _number(abs(Fraction(term['prefactor']))) + parameter + ' ' + metric + left + r'\cdot ' + right)
    for sector, rows in [('gauge', gauge_rows), ('kin', [
        _kinetic_row(term) for term in report['matter_kinetic']
    ]), ('local', [
        '-' + _name(term['coefficient']) + f'I_{{{index}}}' +
        (r'-' + _name(term['coefficient']) + rf'^* I_{{{index}}}^\dagger' if term['add_hermitian_conjugate'] else '')
        for index, term in enumerate(report['local_terms'], 1)
    ])]:
        lines.append(r'\begin{align*}')
        lines.append(r'\mathcal L_{\mathrm{' + sector + '}} &=' + (rows[0].lstrip('+') if rows else '0'))
        lines.extend(r'\\ &\quad ' + row for row in rows[1:])
        lines.append(r'\end{align*}')
    if any('sigma_dual' in term.get('form', '') for term in report['matter_kinetic']):
        lines.append(r'Explicit right Weyl fields use lower dotted components, with '
                     r'$\sigma_{\mathrm{dual}}^\mu=(\bar\sigma^\mu)^T=(I,-\sigma_i^T)$.')
    lines.extend([r'\section*{Component contractions}',
                  r'Indices are zero-based. The JSON companion provides the generator, metric, reality, '
                  r'and component conventions. $\zeta_n=\exp(2\pi i/n)$.'])
    for index, term in enumerate(report['local_terms'], 1):
        chunks = _polynomial_lines(term['polynomial'])
        lines.extend([r'\begin{align*}', f'I_{{{index}}} &=' + chunks[0].lstrip('+')])
        lines.extend(r'\\ &\quad ' + chunk for chunk in chunks[1:])
        lines.append(r'\end{align*}')
    if report['status'] == 'partial':
        lines.append('The calculation reached a resource limit. See the JSON coverage records for unresolved terms.')
    lines.append(r'\end{document}')
    destination.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    return destination


def _kinetic_row(term):
    field = _name(term['field'])
    form = term['kind']
    metric = rf'G_{{{field}}}'
    if form == 'scalar':
        prefactor = '' if term['prefactor'] == '1' else _number(term['prefactor'])
        return rf'+{prefactor}(D_\mu {field})^\dagger {metric}(D^\mu {field})'
    sigma = (r'\bar\sigma' if form == 'left_weyl' else
             r'\sigma_{\mathrm{dual}}' if 'sigma_dual' in term.get('form', '') else r'\sigma')
    return rf'+i {field}^\dagger {metric} {sigma}^\mu D_\mu {field}'
