# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Compile a symmetry-defined field table to a classical renormalizable action."""

from __future__ import annotations

from fractions import Fraction
from pathlib import Path
import json

from . import __version__, native
from physics_core.model import Model
from physics_core.interactions import enumerate_interactions, validate_monomial
from physics_core.lie import ResourceLimit
from physics_core.tensors import TensorResourceLimit, encode_exact


def _matter_kind(field):
    spin = tuple(map(Fraction, field['lorentz']))
    kinds = {(0, 0): ('scalar', 1),
             (Fraction(1, 2), 0): ('left_weyl', Fraction(3, 2)),
             (0, Fraction(1, 2)): ('right_weyl', Fraction(3, 2))}
    if spin not in kinds:
        raise ValueError(f"Field {field['id']} needs a scalar or Weyl kinetic operator. "
                         "Yang–Mills connections are generated from gauge factors.")
    kind, dimension = kinds[spin]
    if Fraction(field['canonical_dimension']) != dimension:
        raise ValueError(f"Field {field['id']} must have canonical dimension {dimension} in this action.")
    return kind


def _interaction_kind(factors, fields):
    number_of_fermions = sum(fields[name.lstrip('~')]['statistics'] == 'fermion' for name in factors)
    if number_of_fermions == 0:
        return 'scalar_potential'
    if number_of_fermions == 2 and len(factors) == 2:
        return 'fermion_mass'
    if number_of_fermions == 2 and len(factors) == 3:
        return 'yukawa'
    raise ArithmeticError(f"Unexpected renormalizable invariant: {factors}.")


def _local_terms(model, operators, solver, parameters, max_weights):
    fields = {field['id']: field for field in model['fields']}
    terms, unresolved = [], []
    counts = {'scalar_potential': 0, 'fermion_mass': 0, 'yukawa': 0}
    prefix = {'scalar_potential': 'V', 'fermion_mass': 'M', 'yukawa': 'Y'}
    visited = set()
    for operator in operators:
        factors = tuple(operator['factors'])
        partner = tuple(operator['hermitian_conjugate'])
        pair = min(factors, partner)
        if pair in visited:
            continue
        visited.add(pair)
        kind = _interaction_kind(factors, fields)
        dimension = Fraction(operator['dimension'])
        expected = operator['invariant_count']
        try:
            basis = solver.basis(factors, expected, max_weights=max_weights)
            if operator['self_conjugate']:
                basis = solver.hermitian_basis(basis)
            if len(basis) != expected:
                raise ArithmeticError(f"Contraction basis for {factors} has dimension {len(basis)}, expected {expected}.")
            conjugates = []
            if not operator['self_conjugate']:
                for polynomial in basis:
                    conjugate = solver.conjugate(polynomial)
                    if solver.conjugate(conjugate) != polynomial:
                        raise ArithmeticError(f"Conjugation is not involutive for {factors}.")
                    conjugates.append(conjugate)
        except (ResourceLimit, TensorResourceLimit) as error:
            unresolved.append({'factors': factors, 'invariant_count': expected, 'reason': str(error)})
            continue
        for index, polynomial in enumerate(basis):
            counts[kind] += 1
            coupling = f"c_{prefix[kind]}_{counts[kind]}"
            hermitian = operator['self_conjugate']
            parameters.append({'id': coupling, 'type': 'real' if hermitian else 'complex',
                               'mass_dimension': str(4-dimension), 'sector': kind})
            term = {'kind': kind, 'coefficient': coupling, 'lagrangian_sign': -1,
                    'operator_dimension': str(dimension), 'factors': factors,
                    'normalization': 'as displayed in the component polynomial',
                    'add_hermitian_conjugate': not hermitian, 'polynomial': solver.serialize(polynomial)}
            if not hermitian:
                term['conjugate_polynomial'] = solver.serialize(conjugates[index])
            terms.append(term)
    return terms, unresolved


def compile_lagrangian(document, *, max_weights=20000, max_monomials=5000,
                       max_components=4096, max_entries=2_000_000, max_rep_dimension=128,
                       max_gauge_generators=128):
    """Return exact local polynomials and covariant kinetic terms as structured JSON.

    A partial report records every resource-limited sector. Inconsistent bases
    and unsupported physical inputs are errors, not partial successes.
    """
    from .gauge import GaugeSector
    from physics_core.operator_basis import OperatorBasis

    for name, value in (('max_components', max_components), ('max_entries', max_entries),
                        ('max_rep_dimension', max_rep_dimension), ('max_weights', max_weights),
                        ('max_monomials', max_monomials), ('max_gauge_generators', max_gauge_generators)):
        if type(value) is not int or value < 1:
            raise ValueError(f'{name} must be a positive integer.')
    source = Model.from_document(document)
    model = source.to_document()
    if model['spacetime']['signature'] != [1, 3]:
        raise ValueError("Lagrangian compilation uses signature [1,3] (+---).")
    kinds = {field['id']: _matter_kind(field) for field in model['fields']}
    solver = OperatorBasis(model, max_components=max_components, max_entries=max_entries,
                           max_rep_dimension=max_rep_dimension)
    gauge = GaugeSector(model['groups'], max_rep_dimension=max_rep_dimension,
                        max_generators=max_gauge_generators)
    gauge_result = gauge.report()
    parameters = list(gauge_result['parameters'])
    parameters.append({'id': 'c_vacuum', 'type': 'real', 'mass_dimension': '4', 'sector': 'vacuum_energy'})

    matter_kinetic, field_basis, kinetic_unresolved = [], [], []
    for field in model['fields']:
        name = field['id']
        try:
            factors = []
            for group in model['groups']:
                rep = solver.representation(name, group['id'])
                factors.append({'factor': group['id'], 'dimension': rep.dimension,
                                'metric': rep.metric, 'generators': rep.generators,
                                'generator_names': rep.generator_names})
            reality = solver.reality_factors(name) if field['reality'] == 'real' else None
            connections = gauge.matter_connections(field, solver)
        except (ResourceLimit, TensorResourceLimit) as error:
            kinetic_unresolved.append({'field': name, 'reason': str(error)})
            continue
        field_basis.append({'field': name, 'group_order': [g['id'] for g in model['groups']],
                            'internal_factors': factors, 'flavours': field['flavours'],
                            'lorentz': field['lorentz'], 'reality_factors': reality})
        kind = kinds[name]
        matter_kinetic.append({
            'field': name, 'kind': kind,
            'prefactor': '1/2' if field['reality'] == 'real' else '1',
            'form': {'scalar': '(D_mu phi)^dagger G (D^mu phi)',
                     'left_weyl': 'i psi^dagger G bar_sigma^mu D_mu psi',
                     'right_weyl': 'i psi^dagger G sigma_dual^mu D_mu psi'}[kind],
            'covariant_derivative': connections,
            'metric': 'identity in flavour and tensor product of the listed internal metrics',
        })

    inventory = enumerate_interactions(model, max_dimension=4, max_factors=4,
                                       max_weights=max_weights, max_monomials=max_monomials)
    local, unresolved = _local_terms(model, inventory['operators'], solver, parameters, max_weights)
    declared = []
    for entry in model.get('interactions', []):
        factors = entry['factors'] if isinstance(entry, dict) else entry
        try:
            declared.append(validate_monomial(model, factors, max_weights=max_weights))
        except ResourceLimit as error:
            declared.append({'factors': factors, 'status': 'unresolved', 'reason': str(error)})
    coverage = {'interaction_count': inventory['coverage'], 'unresolved_tensors': unresolved,
                'unresolved_matter_kinetic': kinetic_unresolved,
                'unresolved_specified_interactions': [row for row in declared if row.get('status') == 'unresolved'],
                'unresolved_gauge': gauge_result.get('unresolved', [])}
    complete = inventory['coverage']['complete'] and not any(value for key, value in coverage.items()
                                                             if key != 'interaction_count')
    return encode_exact({
        'version': __version__, 'task': 'lagrangian', 'status': 'complete' if complete else 'partial',
        'structured_input': model, 'model_id': source.model_id, 'source_model_sha256': source.source_model_sha256,
        'scope': 'Four-dimensional classical gauge-invariant renormalizable scalar, Weyl/Dirac and Yang–Mills action.',
        'parameters': parameters, 'field_basis': field_basis, 'gauge': gauge_result,
        'matter_kinetic': matter_kinetic, 'local_terms': local,
        'vacuum_energy': {'parameter': 'c_vacuum', 'lagrangian_sign': -1},
        'specified_interactions': declared, 'coverage': coverage, 'backend': native.backend_status(),
        'conventions': {
            'action': 'L = L_gauge + L_matter_kinetic - c_vacuum + sum(local_terms), with the recorded signs and conjugates.',
            'spacetime_metric': 'Minkowski (+---); bar_sigma is (I,-sigma) and sigma is (I,+sigma).',
            'right_weyl_index_basis': 'lower_dotted_dual',
            'right_weyl_kinetic': 'Explicit right Weyl components carry lower dotted indices, consistent with entrywise conjugation and epsilon operator contractions. Their sigma_dual^mu=(I,-sigma_i.T)=bar_sigma^mu.T. A conventional upper-dotted spinor is related by the antisymmetric epsilon map.',
            'kinetic': 'Canonical flavour kinetic terms. Positive invariant representation metrics in the specified component bases.',
            'component_indices': '[species, flavour, left Lorentz, right Lorentz, internal factors in input order]; zero-based.',
            'conjugation': 'The species ~X is entrywise conjugate to X, with left and right spinor indices exchanged. A real scalar uses its listed reality map.',
            'couplings': 'Each listed local polynomial gets an independent coefficient. Complex coefficients use the displayed conjugate polynomial with the conjugated coefficient.',
            'gauge_role': 'Continuous gauge factors introduce connections. Global and finite factors constrain matter terms. Discrete gauge bundle data are outside this local action.',
            'quantization': 'Classical gauge-invariant action, before gauge fixing and ghosts.',
        },
    })


def save_lagrangian(report, destination):
    destination = Path(destination).resolve()
    destination.parent.mkdir(parents=True, exist_ok=True)
    with destination.open('w', encoding='utf-8') as output:
        json.dump(report, output, indent=2, ensure_ascii=False)
        output.write('\n')
    return destination
