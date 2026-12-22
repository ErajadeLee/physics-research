# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Render the affine field expansion in the parent component basis."""

from fractions import Fraction
from pathlib import Path

from .render_lagrangian import _name, _number


def _monomial(coefficient, factors):
    factors = r'\,'.join(factors)
    if not factors:
        return _number(coefficient)
    if coefficient == 1:
        return factors
    if coefficient == -1:
        return '-' + factors
    return _number(coefficient) + r'\,' + factors


def _sum_lines(terms, width=150):
    lines, current = [], ''
    for term in terms:
        term = term if term.startswith('-') else '+' + term
        if current and len(current) + len(term) > width:
            lines.append(current)
            current = ''
        current += term
    if current:
        lines.append(current)
    return lines or ['0']


def _equation(lines, lhs, terms):
    chunks = _sum_lines(terms)
    lines.extend([r'\begin{align*}', lhs + ' &= ' + chunks[0].lstrip('+')])
    lines.extend(r'\\ &\quad ' + chunk for chunk in chunks[1:])
    lines.append(r'\end{align*}')


def _field_symbol(field, shifted):
    if field in shifted:
        return rf'\eta_{{{_name(field)}}}'
    return _name(field)


def _fluctuation(labels, shifted):
    species, *indices = labels
    symbol = _field_symbol(species.removeprefix('~'), shifted)
    indexed = r'{' + symbol + r'}_{[' + ','.join(map(str, indices)) + ']} '
    return rf'\overline{{{indexed}}}' if species.startswith('~') else indexed


def _vev_powers(term):
    return [_name(name) + (f'^{{{power}}}' if power != 1 else '')
            for name, power in sorted(term.get('vev_powers', {}).items())]


def _gauge_terms(gauge):
    terms = (record for key in ('gauge_kinetic_terms', 'abelian_mixing', 'topological_terms')
             for record in gauge.get(key, []))
    for term in terms:
        left, right = _name(term['left']), _name(term['right'])
        if term.get('right_dual'):
            right = rf'\widetilde{{{right}}}'
        factors = [_name(term['coupling'])] if 'coupling' in term else []
        if 'metric_from' in term:
            factors.append(r'h^{(' + _name(term['factor']) + r')}_{ab}')
            left, right = left + '^a', right + '^b'
        factors.append(left + r'\cdot ' + right)
        yield _monomial(Fraction(term['prefactor']), factors)


def _matter_terms(kinetic, shifted):
    for term in kinetic:
        field_id = term['field']
        field = _field_symbol(field_id, shifted)
        metric = rf'G_{{{_name(field_id)}}}'
        if term['kind'] == 'scalar':
            if term.get('background'):
                background = _name(field_id)
                derivative = rf'(D_\mu {field}+B_{{{background},\mu}})'
                raised_derivative = rf'(D^\mu {field}+B_{{{background}}}^{{\ \mu}})'
            else:
                derivative, raised_derivative = rf'(D_\mu {field})', rf'(D^\mu {field})'
            yield _monomial(Fraction(term['prefactor']), [derivative + r'^\dagger', metric, raised_derivative])
        else:
            sigma = (r'\bar\sigma' if term['kind'] == 'left_weyl' else
                     r'\sigma_{\mathrm{dual}}' if 'sigma_dual' in term.get('form', '') else r'\sigma')
            yield rf'i {field}^\dagger {metric} {sigma}^\mu D_\mu {field}'


def _background_terms(lines, kinetic):
    operator_rows = {}
    for term in kinetic:
        for row in term.get('background', []):
            component = tuple(row['component'])
            generator = _name(str(row['generator']))
            field = _name(row['connection'])
            factors = [_name(row['coupling']), *_vev_powers(row), rf'{field}_\mu^{{{generator}}}']
            operator_rows.setdefault(component, []).append(_monomial(row['coefficient'], factors))
    if operator_rows:
        lines += [r'\subsection*{Background terms in scalar kinetic operators}',
                  r'These terms are $B_{\Phi,\mu}=\sum_{f,a}g_f A_{f,\mu}^aT_a^{(f)}\langle\Phi\rangle$.']
    for component, terms in operator_rows.items():
        field, *indices = component
        label = _name(field) + r',\mu;[' + ','.join(map(str, indices)) + ']'
        _equation(lines, 'B_{' + label + '}', terms)


def _local_action_terms(local_terms):
    for index, term in enumerate(local_terms, 1):
        coupling, operator = _name(term['coefficient']), f'I_{{{index}}}'
        sign = term.get('lagrangian_sign', -1)
        yield _monomial(sign, [coupling, operator])
        if term.get('add_hermitian_conjugate'):
            yield _monomial(sign, [coupling + '^*', operator + r'^\dagger'])


def _vev_section(lines, records):
    lines += [r'\section*{Specified background}',
              r'For each shifted field, $\Phi=\langle\Phi\rangle+\eta_\Phi$ in the original representation basis. '
              r'All indices are zero-based. $\zeta_n=\exp(2\pi i/n)$.']
    for record in records:
        field = _name(record['field'])
        trailing = [rf'\mathbf e_{{[{",".join(map(str, entry["indices"]))}]}}' for entry in record['components']]
        amplitude = [_name(record['amplitude'])] if record.get('amplitude') else []
        terms = [_monomial(entry['coefficient'], [*amplitude, basis])
                 for entry, basis in zip(record['components'], trailing)]
        _equation(lines, rf'\langle {field}\rangle_{{\text{{flavour }}{record.get("flavour", 0)}}}', terms)


def _residual_section(lines, residual):
    continuous = residual.get('continuous') or {}
    discrete = residual.get('discrete') or {}
    lines.append(r'\section*{Residual symmetry}')
    if continuous.get('dimension') is not None:
        qualifier = 'at least ' if continuous.get('dimension_is_lower_bound') else ''
        lines.append(f'The continuous stabilizer has Lie dimension {qualifier}{continuous["dimension"]}.')
    if continuous.get('gauge_dimension') is not None:
        qualifier = 'at least ' if continuous.get('dimension_is_lower_bound') else ''
        lines.append(f'Its gauge subalgebra has dimension {qualifier}{continuous["gauge_dimension"]}.')
    if continuous.get('broken_gauge_dimension') is not None:
        lines.append(f'The number of broken gauge directions is {continuous["broken_gauge_dimension"]}.')
    for generator in continuous.get('generators', []):
        terms = []
        for parent in generator['coefficients']:
            direction = _name(parent['factor'] + ':' + str(parent['generator']))
            terms.append(_monomial(parent['coefficient'], [direction]))
        _equation(lines, _name(generator['id']), terms)
    if discrete.get('order') is not None:
        lines.append(f'The stabilizer inside the pure discrete factors has order {discrete["order"]}.')
    if discrete.get('mixed_compensations') == 'not_determined':
        lines.append('Possible combined continuous and discrete stabilizers remain undetermined.')
    charges = continuous.get('diagonal_center_charges', {})
    if any(actions for actions in charges.values()):
        lines += [r'\subsection*{Diagonal central charges}',
                  'For each component, add the charge at its index in each factor. '
                  'Unlisted factors have zero charge. Rows are shown only for central generators that act diagonally.']
        for center in continuous.get('center', []):
            _equation(lines, _name(center['id']),
                      (_monomial(item['coefficient'], [_name(item['factor'] + ':' + str(item['generator']))])
                       for item in center['coefficients']))
        for species, actions in charges.items():
            for center, factors in actions.items():
                lhs = rf'q_{{{_name(center)}}}({_name(species)})'
                terms = [_name(factor) + r'\colon \left(' + ','.join(map(_number, values)) + r'\right)'
                         for factor, values in factors.items()]
                lines.append(r'\[' + lhs + r'\quad ' + (r',\qquad '.join(terms) if terms else '0') + r'.\]')
    lines.append('See the JSON report for precise embeddings and actions on the field components.')


def write_breaking_latex(report, destination):
    """Write a standalone LaTeX view of an exact broken-phase JSON report."""
    destination = Path(destination)
    lines = [r'\documentclass[11pt]{article}', r'\usepackage{amsmath,amssymb}',
             r'\usepackage[margin=22mm]{geometry}', r'\allowdisplaybreaks',
             r'\begin{document}', r'\section*{Model expanded about a scalar background}',
             'This classical action uses the chosen constant background. '
             'The report does not assess stationarity or vacuum stability.']
    if report['status'] != 'complete':
        lines.append(r'\textbf{The JSON report records unresolved steps or limits.}')
    records = report.get('vevs', [])
    _vev_section(lines, records)
    _residual_section(lines, report.get('residual_symmetry') or {})
    action = report.get('broken_lagrangian')
    if action and 'local_terms' in action:
        shifted = {record['field'] for record in records}
        lines += [r'\section*{Shifted Lagrangian}',
                  r'Gauge connections and fluctuation fields use the original component basis. '
                  r'The JSON report provides the gauge curvature, coupling, metric and generator conventions.']
        vacuum = action.get('vacuum_energy') or {}
        vacuum_terms = [_monomial(vacuum['lagrangian_sign'], [_name(vacuum['parameter'])])] if vacuum else []
        _equation(lines, r'\mathcal L', [r'\mathcal L_{\mathrm{gauge}}', r'\mathcal L_{\mathrm{kin}}',
                                        r'\mathcal L_{\mathrm{local}}', *vacuum_terms])
        _equation(lines, r'\mathcal L_{\mathrm{gauge}}', _gauge_terms(action.get('gauge', {})))
        kinetic = action.get('matter_kinetic', [])
        _equation(lines, r'\mathcal L_{\mathrm{kin}}', _matter_terms(kinetic, shifted))
        if any('sigma_dual' in term.get('form', '') for term in kinetic):
            lines.append(r'Explicit right Weyl fields use lower dotted components, with '
                         r'$\sigma_{\mathrm{dual}}^\mu=(\bar\sigma^\mu)^T=(I,-\sigma_i^T)$.')
        local_terms = action.get('local_terms', [])
        _equation(lines, r'\mathcal L_{\mathrm{local}}', _local_action_terms(local_terms))
        _background_terms(lines, kinetic)
        lines.append(r'\subsection*{Local component polynomials}')
        for index, term in enumerate(local_terms, 1):
            terms = [_monomial(row['coefficient'], [*_vev_powers(row),
                                                  *(_fluctuation(component, shifted) for component in row['components'])])
                     for row in term['polynomial']]
            _equation(lines, f'I_{{{index}}}', terms)
    lines.append(r'\end{document}')
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text('\n'.join(lines) + '\n', encoding='utf-8')
    return destination
