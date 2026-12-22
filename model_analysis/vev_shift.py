# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact scalar translations of the compiled classical action."""

from collections import Counter
from fractions import Fraction
from itertools import product
from math import prod

from physics_core.lie import ResourceLimit
from physics_core.tensors import decode_exact, encode_exact


class _ExpansionBudget:
    def __init__(self, maximum):
        if type(maximum) is not int or maximum < 1:
            raise ValueError("The VEV expansion limit must be a positive integer.")
        self.remaining = maximum
        self.maximum = maximum

    def charge(self, entries):
        self.remaining -= entries
        if self.remaining < 0:
            raise ResourceLimit(f"The VEV shift exceeds max_entries={self.maximum} expanded summands.")


def _add(summands, key, value):
    previous = summands.get(key, 0) + value
    if previous:
        summands[key] = previous
    else:
        summands.pop(key, None)


def _component_choices(vevs):
    choices = {}
    for component, polynomial in vevs.items():
        replacements = tuple(((), symbols, value) for symbols, value in polynomial.items() if value)
        choices[component] = (((component,), (), Fraction(1)), *replacements)
        conjugate = ('~' + component[0], component[1], component[3], component[2], *component[4:])
        choices[conjugate] = (
            ((conjugate,), (), Fraction(1)),
            *(((), symbols, value.conjugate()) for _, symbols, value in replacements),
        )
    return choices


def _shift_polynomial(polynomial, choices, dimensions, budget):
    result = {}
    for source in polynomial:
        coefficient = decode_exact(source['coefficient'])
        factors = []
        for entries in source['components']:
            component = tuple(entries)
            factors.append(choices.get(component, (((component,), (), Fraction(1)),)))
        budget.charge(prod(map(len, factors)))
        for selection in product(*factors):
            # Only scalar slots are deleted. Surviving fermions retain their original order.
            components = tuple(component for remaining, _, _ in selection for component in remaining)
            symbols = tuple(sorted(symbol for _, powers, _ in selection for symbol in powers))
            value = coefficient * prod(value for _, _, value in selection)
            _add(result, (components, symbols), value)
    return [
        {'coefficient': encode_exact(coefficient), 'components': [list(label) for label in components],
         'vev_powers': dict(Counter(symbols)), 'fluctuation_degree': len(components),
         'fluctuation_mass_dimension': str(sum(dimensions[label[0].removeprefix('~')] for label in components))}
        for (components, symbols), coefficient in sorted(result.items())
    ]


def _shift_kinetic(record, field_vevs, budget):
    if not field_vevs:
        return dict(record)
    if record['kind'] != 'scalar':
        raise ValueError(f"A background was supplied for non-scalar field {record['field']!r}.")

    # A gauge generator acts in one representation slot with identities on the others.
    backgrounds = {}
    for connection in record['covariant_derivative']:
        slot = 4 + connection['internal_slot']
        for generator, matrix in connection['actions'].items():
            for component, polynomial in field_vevs.items():
                for target, row in enumerate(matrix):
                    matrix_element = decode_exact(row[component[slot]])
                    if not matrix_element:
                        continue
                    budget.charge(len(polynomial))
                    output = component[:slot] + (target,) + component[slot + 1:]
                    for symbols, vev_coefficient in polynomial.items():
                        key = (connection['connection'], connection['coupling'], generator, output, symbols)
                        _add(backgrounds, key, matrix_element * vev_coefficient)

    shifted = dict(record)
    shifted['background'] = [
        {'component': list(component), 'connection': name, 'coupling': coupling,
         'generator': generator, 'coefficient': encode_exact(coefficient),
         'vev_powers': dict(Counter(symbols))}
        for (name, coupling, generator, component, symbols), coefficient in sorted(backgrounds.items())
    ]
    if backgrounds:
        shifted['form'] = '(D_mu eta + B_mu)^dagger G (D^mu eta + B^mu)'
    return shifted


def shift_action(compiled, vevs, *, max_entries=2_000_000):
    """Substitute phi = eta + v in the compiled action, using real VEV amplitudes.

    The validated sparse background maps component labels to exact polynomials.
    A component label is a tuple containing the original species, flavour,
    Lorentz indices, and internal indices. A polynomial maps a tuple of amplitude
    names (empty for a numeric value) to an exact rational or cyclotomic coefficient.
    Output component labels retain the original species names and represent fluctuations.
    """
    budget = _ExpansionBudget(max_entries)
    dimensions = {field['id']: Fraction(field['canonical_dimension'])
                  for field in compiled['structured_input']['fields']}
    vevs_by_field = {}
    for component, polynomial in vevs.items():
        vevs_by_field.setdefault(component[0], {})[component] = polynomial
    choices = _component_choices(vevs)
    counts = Counter()
    local = []
    for term in compiled['local_terms']:
        shifted = dict(term)
        for key in ('polynomial', 'conjugate_polynomial'):
            if key in term:
                shifted[key] = _shift_polynomial(term[key], choices, dimensions, budget)
                counts.update(row['fluctuation_degree'] for row in shifted[key])
        local.append(shifted)
    return {
        'parameters': compiled['parameters'],
        'field_basis': compiled['field_basis'],
        'gauge': compiled['gauge'],
        'local_terms': local,
        'matter_kinetic': [_shift_kinetic(row, vevs_by_field.get(row['field'], {}), budget)
                           for row in compiled['matter_kinetic']],
        'vacuum_energy': compiled['vacuum_energy'],
        'fluctuation_degrees': {str(degree): counts[degree] for degree in sorted(counts)},
        'conventions': {
            **compiled['conventions'],
            'fluctuations': 'The original component labels now denote the fluctuations eta in phi = eta + v.',
            'shifted_local_terms': 'Multiply each monomial by its encoded coefficient, the product of real VEV amplitudes in vev_powers, the original coupling (conjugated in conjugate_polynomial), and lagrangian_sign.',
            'shifted_kinetic': 'A background row contributes coefficient times the VEV amplitude monomial times coupling times A_mu[connection,generator] to its component of B_mu. This gives D_mu(v + eta) = D_mu eta + B_mu. The original kinetic prefactor and metric contract both terms.',
            'gauge_basis': 'Gauge fields and field strengths use the original connection basis. Scalar kinetic background terms include gauge-boson bilinears in this basis.',
            'fluctuation_degrees': 'These counts include represented local monomials in each source operator and its displayed conjugate. Kinetic and vacuum-energy records are stored separately.',
        },
    }
