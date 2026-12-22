# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact representation branching and field-content matching of independent models.

Continuous restrictions use certified Cartan embeddings. The characters of
independent real scalar degrees of freedom are compared, so a real UV irrep
restricting to R + conjugate(R) matches one complex IR scalar, not two. This
module never infers that an unmatched representation is heavy.
"""

from __future__ import annotations

from collections import Counter, defaultdict
from fractions import Fraction
from itertools import product
from math import prod

from .analysis import normalize_model
from physics_core.finite import Cyclotomic
from physics_core.lie import LieGroup, ResourceLimit, _inverse
from physics_core.schema import _finite_group
from physics_core.tensors import decode_exact


def _limits(max_weights, max_branches):
    for name, value in [('max_weights', max_weights), ('max_branches', max_branches)]:
        if type(value) is not int or value < 1:
            raise ValueError(f'{name} must be a positive integer.')


def _fraction(value):
    result = decode_exact(value)
    if isinstance(result, Cyclotomic):
        result = result.as_rational()
    return Fraction(result)


def _dimension(group, representation):
    if group['kind'] == 'lie':
        return LieGroup(group['family'], group['rank']).dimension(representation)
    if group['kind'] == 'finite':
        finite = _finite_group(group['order'], group['catalog_id'], group.get('data_file'))
        return finite.dimensions[finite.validate_irrep(representation)-1]
    return 1


def _conjugate(groups, representations):
    result = {}
    for group in groups:
        identifier = group['id']
        representation = representations[identifier]
        if group['kind'] == 'lie':
            result[identifier] = list(LieGroup(group['family'], group['rank']).conjugate(representation))
        elif group['kind'] == 'u1':
            result[identifier] = str(-Fraction(representation))
        elif group['kind'] == 'cyclic':
            result[identifier] = (-representation) % group['order']
        else:
            finite = _finite_group(group['order'], group['catalog_id'], group.get('data_file'))
            result[identifier] = finite.conjugates[representation-1]
    return result


def _embedding_rows(uv_groups, ir_groups, embedding):
    if embedding.get('status') != 'verified':
        raise ValueError('Representation restriction requires a verified Lie-algebra embedding.')
    entries = embedding.get('factor_embeddings', [])
    if not isinstance(entries, list):
        raise ValueError('factor_embeddings must be a list.')
    target = {}
    parent = {group['id']: group for group in uv_groups}
    for row in entries:
        identifier = row.get('target_factor')
        if identifier in target:
            raise ValueError('Duplicate target factor in the branching embedding.')
        target[identifier] = row

    def normalized(coefficients):
        if not isinstance(coefficients, list):
            raise ValueError('Cartan embedding coefficients must be a list.')
        result = []
        for term in coefficients:
            factor, generator = term.get('factor'), term.get('generator')
            if factor not in parent:
                raise ValueError(f'Unknown parent factor {factor!r} in a Cartan embedding.')
            group = parent[factor]
            if group['kind'] == 'u1' and generator == 'Q':
                slot = None
            elif (group['kind'] == 'lie' and isinstance(generator, str)
                  and generator.startswith('K') and generator[1:].isdigit()
                  and int(generator[1:]) < group['rank']):
                slot = int(generator[1:])
            else:
                raise ValueError('Exact weight branching requires a Cartan-aligned embedding (Kj or Q).')
            result.append((factor, slot, _fraction(term['coefficient'])))
        return tuple(result)

    result = []
    for group in ir_groups:
        if group['kind'] not in ('lie', 'u1'):
            continue
        row = target.get(group['id'])
        if row is None or row.get('kind') != group['kind']:
            raise ValueError(f"Missing Cartan embedding for target factor {group['id']}.")
        if group['kind'] == 'lie':
            coroots = row.get('simple_coroots')
            if not isinstance(coroots, list) or len(coroots) != group['rank']:
                raise ValueError('The number of embedded simple coroots must equal the target rank.')
            result.append((group, tuple(normalized(coroot) for coroot in coroots)))
        else:
            result.append((group, (normalized(row.get('generator')),)))
    return tuple(result)


def _continuous_restriction(field, uv_groups, ir_groups, rows, max_weights, max_branches):
    lie_sources = [group for group in uv_groups if group['kind'] == 'lie']
    pools = [LieGroup(group['family'], group['rank']).weights(field['representations'][group['id']], max_weights)
             for group in lie_sources]
    if prod(len(pool) for pool in pools) > max_weights:
        raise ResourceLimit(f'The joint parent character exceeds max_weights={max_weights}.')
    characters = defaultdict(Counter)
    lie_targets = [group for group in ir_groups if group['kind'] == 'lie']
    u1_targets = [group for group in ir_groups if group['kind'] == 'u1']
    for choice in product(*(tuple(pool.items()) for pool in pools)):
        source_weights = {group['id']: weight for group, (weight, _) in zip(lie_sources, choice)}
        multiplicity = prod(count for _, count in choice)
        projected, charges = [], []
        for group, coroots in rows:
            restricted = tuple(sum(coefficient * (Fraction(field['representations'][factor]) if slot is None else
                                                 source_weights[factor][slot])
                                   for factor, slot, coefficient in coroot) for coroot in coroots)
            if group['kind'] == 'lie':
                if any(value.denominator != 1 for value in restricted):
                    raise ValueError('The proposed coroot embedding gives nonintegral target Dynkin weights.')
                projected.extend(int(value) for value in restricted)
            else:
                charge, = restricted
                if 'charge_unit' in group and (charge/Fraction(group['charge_unit'])).denominator != 1:
                    raise ValueError(f"Restricted charge {charge} violates target U(1) lattice {group['id']}.")
                charges.append(charge)
        characters[tuple(charges)][tuple(projected)] += multiplicity

    algebras = [LieGroup(group['family'], group['rank']) for group in lie_targets]
    heights = tuple(sum(row) for algebra in algebras for row in _inverse(algebra.cartan))
    slices, start = [], 0
    for group in lie_targets:
        slices.append(slice(start, start+group['rank']))
        start += group['rank']
    result = []
    for charges, source in sorted(characters.items()):
        remaining = dict(source)
        while remaining:
            highest = max(remaining, key=lambda weight: (sum(a*b for a, b in zip(weight, heights)), weight))
            if any(value < 0 for value in highest):
                raise ArithmeticError('Restricted character has a nondominant highest weight: the embedding is inconsistent.')
            multiplicity = remaining[highest]
            labels = [highest[section] for section in slices]
            factors = [algebra.weights(label, max_weights) for algebra, label in zip(algebras, labels)]
            if prod(len(factor) for factor in factors) > max_weights:
                raise ResourceLimit('A target product character exceeds the branching weight budget.')
            for selection in product(*(tuple(factor.items()) for factor in factors)):
                weight = tuple(value for values, _ in selection for value in values)
                count = multiplicity*prod(count for _, count in selection)
                value = remaining.get(weight, 0)-count
                if value < 0:
                    raise ArithmeticError('The projected character is not a nonnegative sum of target irreducible characters.')
                if value:
                    remaining[weight] = value
                else:
                    remaining.pop(weight, None)
            representations = {group['id']: list(label) for group, label in zip(lie_targets, labels)}
            representations.update({group['id']: str(charge) for group, charge in zip(u1_targets, charges)})
            dimension = prod(algebra.dimension(label) for algebra, label in zip(algebras, labels))
            result.append({'representations': representations, 'multiplicity': multiplicity, 'dimension': dimension})
            if len(result) > max_branches:
                raise ResourceLimit(f'Irreducible restrictions exceed max_branches={max_branches}.')
    expected = prod(_dimension(group, field['representations'][group['id']]) for group in lie_sources)
    if sum(row['multiplicity']*row['dimension'] for row in result) != expected:
        raise ArithmeticError('Continuous branching failed exact dimension conservation.')
    return result


def _finite_restriction(field, uv_groups, ir_groups, embedding, max_branches, max_discrete_elements, max_entries):
    sources = [group for group in uv_groups if group['kind'] in ('cyclic', 'finite')]
    targets = [group for group in ir_groups if group['kind'] in ('cyclic', 'finite')]
    if embedding is not None:
        from .chain_finite import finite_restriction
        result = finite_restriction(field, uv_groups, ir_groups, embedding,
                                     max_elements=max_discrete_elements, max_operations=max_entries)
        if result.get('status') != 'complete':
            raise ValueError('Finite representation restriction was not certified complete.')
        rows = result['branches']
        if len(rows) > max_branches:
            raise ResourceLimit('Finite branching exceeds max_branches.')
        return rows
    if not targets:
        dimension = prod(_dimension(group, field['representations'][group['id']]) for group in sources)
        return [{'representations': {}, 'multiplicity': dimension, 'dimension': 1}]
    by_id = {group['id']: group for group in sources}
    if all(group['id'] in by_id and {k: v for k, v in group.items() if k != 'role'} ==
           {k: v for k, v in by_id[group['id']].items() if k != 'role'} for group in targets):
        selected = {group['id'] for group in targets}
        spectator = prod(_dimension(group, field['representations'][group['id']])
                         for group in sources if group['id'] not in selected)
        return [{'representations': {group['id']: field['representations'][group['id']] for group in targets},
                 'multiplicity': spectator, 'dimension': prod(_dimension(group, field['representations'][group['id']]) for group in targets)}]
    raise ValueError('Nontrivial finite endpoint branching requires a verified finite embedding.')


def branch_fields(uv_document, ir_document, embedding, *, finite_embedding=None,
                  max_weights=20000, max_branches=5000, max_entries=2_000_000, max_discrete_elements=4096):
    """Restrict every UV matter field to the declared IR factors, exactly.

    Input field names need not agree. Branch multiplicities include all parent
    spectator representation dimensions; ``multiplicity`` additionally includes
    source flavour copies. Real scalar rows remain complexified restrictions;
    matching below correctly compares independent real degrees of freedom.
    """
    _limits(max_weights, max_branches)
    if type(max_discrete_elements) is not int or max_discrete_elements < 1:
        raise ValueError('max_discrete_elements must be a positive integer.')
    uv, ir = normalize_model(uv_document), normalize_model(ir_document)
    # A caller-supplied status string is not an embedding certificate. Check
    # root/coroot consistency, bracket closure and injectivity independently.
    from .chain_embeddings import validate_embedding
    embedding = validate_embedding(uv, ir, embedding, max_entries=max_entries)
    rows = _embedding_rows(uv['groups'], ir['groups'], embedding)
    branches, checks, diagnostics = [], [], []
    for field in uv['fields']:
        try:
            continuous = _continuous_restriction(field, uv['groups'], ir['groups'], rows, max_weights, max_branches)
            finite = _finite_restriction(field, uv['groups'], ir['groups'], finite_embedding, max_branches,
                                         max_discrete_elements, max_entries)
            if len(branches)+len(continuous)*len(finite) > max_branches:
                raise ResourceLimit(f'Total branching records exceed max_branches={max_branches}.')
            total = 0
            for index, (left, right) in enumerate(product(continuous, finite)):
                dimension = left['dimension']*right['dimension']
                multiplicity = left['multiplicity']*right['multiplicity']
                total += dimension*multiplicity
                branches.append({'id': f"{field['id']}__branch_{index}", 'source_field': field['id'],
                                 'representations': dict(left['representations'], **right['representations']),
                                 'branch_multiplicity': multiplicity,
                                 'multiplicity': multiplicity*field['flavours'], 'dimension': dimension,
                                 'statistics': field['statistics'], 'lorentz': field['lorentz'],
                                 'reality': field['reality'], 'canonical_dimension': field['canonical_dimension']})
            expected = prod(_dimension(group, field['representations'][group['id']]) for group in uv['groups'])
            if total != expected:
                raise ArithmeticError(f"Field {field['id']} branching dimension {total} differs from parent {expected}.")
            checks.append({'field': field['id'], 'parent_dimension': expected,
                           'restricted_dimension': total, 'flavours': field['flavours'], 'verified': True})
        except ResourceLimit as error:
            diagnostics.append({'field': field['id'], 'reason': str(error)})
    return {'status': 'partial' if diagnostics else 'complete', 'branches': branches,
            'target_groups': ir['groups'], 'dimension_checks': checks, 'diagnostics': diagnostics,
            'embedding_verification': embedding['verification'],
            'scope': 'Exact restrictions of parent matter representations. Parent gauge connections, including the broken massive vectors, remain in the broken action and are not part of this matter inventory. No fields have been integrated out.',
            'global_group_topology': embedding.get('verification', {}).get('global_group_topology', 'not_checked')}


def _inventory(fields, groups, *, branched=False):
    result = Counter()
    for field in fields:
        representations = field['representations']
        lorentz = tuple(map(Fraction, field['lorentz']))
        statistics = field['statistics']
        copies = field['multiplicity'] if branched else field['flavours']
        if statistics == 'fermion' and lorentz[1] > lorentz[0]:
            lorentz = lorentz[::-1]
            representations = _conjugate(groups, representations)

        def add(reps, spins):
            signature = tuple(tuple(reps[group['id']]) if group['kind'] == 'lie' else
                              Fraction(reps[group['id']]) if group['kind'] == 'u1' else reps[group['id']]
                              for group in groups)
            key = statistics, spins, Fraction(field['canonical_dimension']), signature
            result[key] += copies
        add(representations, lorentz)
        if statistics == 'boson' and field['reality'] == 'complex':
            add(_conjugate(groups, representations), lorentz[::-1])
    return result


def _inventory_rows(inventory, groups):
    rows = []
    for (statistics, lorentz, canonical_dimension, signature), copies in sorted(inventory.items()):
        if not copies:
            continue
        representations = {group['id']: list(value) if group['kind'] == 'lie' else
                           str(value) if group['kind'] == 'u1' else value
                           for group, value in zip(groups, signature)}
        rows.append({'statistics': statistics, 'lorentz': list(map(str, lorentz)),
                     'canonical_dimension': str(canonical_dimension), 'representations': representations,
                     'multiplicity': copies,
                     'dimension': prod(_dimension(group, representations[group['id']]) for group in groups)})
    return rows


def match_branching(branching, ir_document, *, integrated_out=None):
    """Compare restricted UV matter with IR matter plus explicitly omitted fields.

    ``integrated_out`` consists of standard IR-format field declarations. Their
    absence from the desired low-energy table is a user assumption here, never
    an inferred heavy-mass or EFT-matching certificate.
    """
    ir = normalize_model(ir_document)
    if integrated_out is None:
        integrated_out = []
    if not isinstance(integrated_out, list):
        raise ValueError('integrated_out must list explicit IR-format field declarations.')
    omitted = normalize_model({'groups': ir['groups'], 'fields': integrated_out})
    if branching.get('target_groups') != ir['groups']:
        raise ValueError('The branching report and IR model use different target factors or conventions.')
    available = _inventory(branching.get('branches', []), ir['groups'], branched=True)
    requested = _inventory(ir['fields'], ir['groups'])
    removed = _inventory(omitted['fields'], ir['groups'])
    expected = requested+removed
    missing, excess = expected-available, available-expected
    complete = branching.get('status') == 'complete'
    matched = complete and not missing and not excess
    return {'status': 'matched' if matched else 'mismatch' if complete else 'partial',
            'field_content_match': matched, 'matter_content_match': matched,
            'restricted_uv_inventory': _inventory_rows(available, ir['groups']),
            'ir_inventory': _inventory_rows(requested, ir['groups']),
            'declared_omitted_inventory': _inventory_rows(removed, ir['groups']),
            'missing': _inventory_rows(missing, ir['groups']), 'excess': _inventory_rows(excess, ir['groups']),
            'decoupling': {'status': 'assumed' if integrated_out else 'not_requested',
                           'fields': omitted['fields'], 'mass_hierarchy_verified': False,
                           'effective_coupling_matching': 'not_performed'},
            'conventions': {'scalars': 'Compare complexifications of independent real bosonic degrees of freedom: a complex scalar contributes R plus its conjugate, a real scalar contributes R.',
                            'fermions': 'Chiral fermions with larger right Lorentz spin are conjugated into the corresponding left convention; independent antiparticles are not double-counted.',
                            'flavours': 'All flavour and restriction multiplicities are included.',
                            'gauge_vectors': 'The residual gauge algebra is checked separately. Broken parent gauge connections are retained in the broken action; their low-energy decoupling is not certified by matter matching.',
                            'scope': 'Field representation content only. Couplings, Wilson coefficients, anomalies, masses and vacuum dynamics require separate checks.'}}


def match_models(uv_document, ir_document, embedding, *, finite_embedding=None,
                 integrated_out=None, max_weights=20000, max_branches=5000, max_entries=2_000_000,
                 max_discrete_elements=4096):
    branching = branch_fields(uv_document, ir_document, embedding, finite_embedding=finite_embedding,
                              max_weights=max_weights, max_branches=max_branches, max_entries=max_entries,
                              max_discrete_elements=max_discrete_elements)
    return {**match_branching(branching, ir_document, integrated_out=integrated_out), 'branching': branching}
