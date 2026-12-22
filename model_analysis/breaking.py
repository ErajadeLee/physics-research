# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Expand a classical model around specified Lorentz-scalar backgrounds."""

from __future__ import annotations

from collections import defaultdict
from fractions import Fraction
from itertools import product
from math import prod
import re

from . import __version__
from .analysis import source_digest
from .session import _resolve
from physics_core.lie import ResourceLimit
from physics_core.schema import check_keys
from physics_core.tensors import TensorResourceLimit, decode_exact, encode_exact


def _exact_direction(value):
    if isinstance(value, dict):
        order = value.get('cyclotomic_order')
        if 'root_of_unity' in value:
            pair = value['root_of_unity']
            order = pair[0] if isinstance(pair, list) and pair else None
        if type(order) is not int or not 1 <= order <= 512:
            raise ValueError('VEV cyclotomic coefficients require a conductor in 1..512.')
    return decode_exact(value)


def _scalar_slot(field, basis, flavour):
    if field['lorentz'] != ['0', '0'] or field['statistics'] != 'boson':
        raise ValueError(f"VEV field {field['id']} must be a Lorentz scalar.")
    if type(flavour) is not int or not 0 <= flavour < field['flavours']:
        raise ValueError(f"VEV flavour index outside the range for {field['id']}.")
    if basis is None:
        raise ResourceLimit(f"The component basis of VEV field {field['id']} was not compiled.")
    return tuple(item['dimension'] for item in basis['internal_factors'])


def _check_real_direction(vector, basis, max_entries):
    """Check (v_i)* = C_ij v_j in the same tensor basis as the action."""
    reality = basis['reality_factors']
    if reality is None:
        return
    related = defaultdict(Fraction)
    work = 0
    for incoming, value in vector.items():
        columns = [tuple((i, entry) for i, row in enumerate(matrix)
                         if (entry := decode_exact(row[j])) != 0)
                   for matrix, j in zip(reality, incoming)]
        work += prod(map(len, columns))
        if work > max_entries:
            raise ResourceLimit('VEV reality validation exceeds the exact expansion budget.')
        for entries in product(*columns):
            outgoing = tuple(i for i, _ in entries)
            related[outgoing] += value * prod(coefficient for _, coefficient in entries)
    if {indices: value for indices, value in related.items() if value} != {
        indices: value.conjugate() for indices, value in vector.items()
    }:
        raise ValueError(f"VEV direction violates the reality constraint of {basis['field']}.")


def _amplitude(name, reserved):
    if name is None:
        return ()
    if not isinstance(name, str) or re.fullmatch(r'[A-Za-z_][A-Za-z_0-9]*', name) is None:
        raise ValueError('VEV amplitude must be an identifier for a real nonzero parameter.')
    if name in reserved:
        raise ValueError(f'VEV amplitude {name} collides with a Lagrangian parameter.')
    return (name,)


def _read_vevs(items, report, max_entries):
    if not isinstance(items, list) or not items:
        raise ValueError('Specify a nonempty vevs list of scalar backgrounds.')
    fields = {field['id']: field for field in report['structured_input']['fields']}
    bases = {basis['field']: basis for basis in report['field_basis']}
    reserved = {item['id'] for item in report['parameters']}
    used = set()
    result = {}
    for row in items:
        check_keys(row, {'field', 'flavour', 'amplitude', 'components'}, 'VEV')
        field_id = row.get('field')
        if not isinstance(field_id, str) or field_id not in fields:
            raise ValueError(f'Unknown VEV field {field_id!r}.')
        flavour = row.get('flavour', 0)
        basis = bases.get(field_id)
        dimensions = _scalar_slot(fields[field_id], basis, flavour)
        if (field_id, flavour) in used:
            raise ValueError(f'Duplicate VEV for {field_id}, flavour {flavour}.')
        used.add((field_id, flavour))
        scale = _amplitude(row.get('amplitude'), reserved)
        entries = row.get('components')
        if not isinstance(entries, list) or not entries:
            raise ValueError(f'VEV {field_id} needs a nonempty list of components.')
        vector = {}
        for entry in entries:
            check_keys(entry, {'indices', 'coefficient'}, f'VEV component of {field_id}')
            indices = entry.get('indices')
            if (not isinstance(indices, list) or len(indices) != len(dimensions) or
                any(type(index) is not int or not 0 <= index < dim
                    for index, dim in zip(indices, dimensions))):
                raise ValueError(f'Invalid VEV component for {field_id}; internal dimensions are {dimensions}.')
            key = tuple(indices)
            if key in vector:
                raise ValueError(f'Duplicate VEV component {key} of {field_id}.')
            if 'coefficient' not in entry:
                raise ValueError(f'VEV component {key} of {field_id} needs an exact coefficient.')
            vector[key] = _exact_direction(entry['coefficient'])
        vector = {key: value for key, value in vector.items() if value}
        if not vector:
            raise ValueError(f'VEV direction of {field_id} is zero.')
        _check_real_direction(vector, basis, max_entries)
        result.update({(field_id, flavour, 0, 0, *key): {scale: value} for key, value in vector.items()})
    return result


def _vev_records(vevs):
    records = {}
    for (field, flavour, _, _, *indices), polynomial in sorted(vevs.items()):
        (scale, value), = polynomial.items()
        key = (field, flavour)
        if key not in records:
            records[key] = {'field': field, 'flavour': flavour, 'components': []}
            if scale:
                records[key]['amplitude'] = scale[0]
        elif records[key].get('amplitude') != (scale[0] if scale else None):
            raise ArithmeticError('A candidate VEV uses multiple amplitudes in one field flavour.')
        records[key]['components'].append({'indices': indices, 'coefficient': encode_exact(value)})
    return list(records.values())


def _given_target(value, fields):
    check_keys(value, {'generators', 'preserve_factors', 'fields'}, 'Target embedding')
    generators = value.get('generators', [])
    if not isinstance(generators, list):
        raise ValueError('Target generators must be a list of embedded generators.')
    for generator in generators:
        check_keys(generator, {'coefficients'}, 'Target generator')
        terms = generator.get('coefficients')
        if not isinstance(terms, list) or not terms:
            raise ValueError('Each target generator needs a nonempty coefficient list.')
        for term in terms:
            check_keys(term, {'factor', 'generator', 'coefficient'}, 'Target coefficient')
            if not all(isinstance(term.get(key), str) for key in ('factor', 'generator')):
                raise ValueError('Target coefficients need a factor ID and a generator name.')
            exact = _exact_direction(term.get('coefficient'))
            if not exact or exact != exact.conjugate():
                raise ValueError('Target embedding coefficients must be nonzero real numbers.')
    selected = value.get('fields', [field['id'] for field in fields if field['lorentz'] == ['0', '0']])
    scalar_names = {field['id'] for field in fields if field['lorentz'] == ['0', '0']}
    if (not isinstance(selected, list) or not selected or
        any(not isinstance(name, str) or name not in scalar_names for name in selected) or
        len(selected) != len(set(selected))):
        raise ValueError('Target fields must name distinct Lorentz scalars.')
    preserved = value.get('preserve_factors', [])
    if (not isinstance(preserved, list) or any(not isinstance(name, str) for name in preserved) or
        len(preserved) != len(set(preserved))):
        raise ValueError('Target preserve_factors must be a list of distinct continuous factor IDs.')
    return {'generators': generators, 'preserve_factors': preserved, 'fields': selected}


def _partial(call, *args, **kwargs):
    try:
        return call(*args, **kwargs)
    except (ResourceLimit, TensorResourceLimit) as error:
        return {'status': 'partial', 'diagnostics': [str(error)]}


def break_model(document, breaking, *, max_discrete_elements=4096, max_expansion_entries=2_000_000,
                max_candidates=32, **compile_options):
    """Derive the shifted model and exact residual actions at a specified background."""
    from physics_core.discrete_stabilizer import discrete_stabilizer, torus_stabilizer
    from .stabilizer import continuous_stabilizer
    from .vev_shift import shift_action

    check_keys(breaking, {'vevs', 'target'}, 'Breaking input')
    if len(breaking) != 1:
        raise ValueError('Specify either vevs or a target embedding in the breaking input.')
    for name, value in (('max_discrete_elements', max_discrete_elements),
                        ('max_expansion_entries', max_expansion_entries), ('max_candidates', max_candidates)):
        if type(value) is not int or value < 1:
            raise ValueError(f'{name} must be a positive integer.')
    source, compile_action = _resolve(document)
    compiled = compile_action(**compile_options)
    options = {key: compile_options[key] for key in ('max_entries', 'max_rep_dimension', 'max_gauge_generators')
               if key in compile_options}
    report = {
        'version': __version__, 'task': 'break', 'structured_input': compiled['structured_input'],
        'model_id': source.model_id,
        'source_model_sha256': compiled['source_model_sha256'], 'breaking_input_sha256': source_digest(breaking),
        'breaking_input': breaking, 'backend': compiled['backend'], 'parent_status': compiled['status'],
        'parent_coverage': compiled['coverage'], 'stationarity': 'not_tested',
        'scope': 'Classical shift and residual symmetry at the supplied scalar background in the original component basis.',
    }
    if 'target' in breaking:
        from .target_vev import search_target_vev
        target = _given_target(breaking['target'], compiled['structured_input']['fields'])
        found = _partial(search_target_vev, compiled, target, max_candidates=max_candidates, **options)
        vevs = found.pop('vevs', {})
        report['target_search'] = found
        if not vevs:
            return encode_exact(dict(report, status=found['status']))
        # Vary the norm of each direction without changing its verified stabilizer.
        candidate = _vev_records(vevs)
        for row in candidate:
            row['amplitude'] = f"v_{row['field']}_{row['flavour']}"
        vevs = _read_vevs(candidate, compiled, max_expansion_entries)
    else:
        vevs = _read_vevs(breaking['vevs'], compiled, max_expansion_entries)
    records = _vev_records(vevs)
    amplitudes = sorted({row['amplitude'] for row in records if 'amplitude' in row})
    continuous = _partial(continuous_stabilizer, compiled, vevs, **options)
    continuous_fixes = (continuous.get('status') == 'complete' and
                        continuous.get('dimension') == len(continuous.get('parent_generators', [])))
    discrete = _partial(discrete_stabilizer, compiled, vevs, max_elements=max_discrete_elements,
                        continuous_fixes_vevs=continuous_fixes)
    torus = _partial(torus_stabilizer, compiled, vevs)
    shifted = _partial(shift_action, compiled, vevs, max_entries=max_expansion_entries)
    status = 'complete' if all(item.get('status', 'complete') == 'complete'
                               for item in (compiled, continuous, discrete, torus, shifted)) else 'partial'
    if discrete.get('mixed_compensations') == 'not_determined':
        status = 'partial'
    return encode_exact(dict(
        report, status=status, vevs=records,
        vev_parameters=[{'id': name, 'type': 'real', 'mass_dimension': '1', 'nonzero': True}
                        for name in amplitudes],
        symmetry_scope={'continuous': 'Lie algebra of the identity component',
                        'discrete': 'Embedded subgroup of the declared finite and cyclic factors',
                        'abelian_torus': 'Exact pure U(1) subgroup including charge-lattice remnants'},
        residual_symmetry={'continuous': continuous, 'discrete': discrete, 'abelian_torus': torus},
        broken_model={'fields': compiled['structured_input']['fields'], 'field_basis': compiled['field_basis'],
                      'component_basis': 'Every original matter component denotes its fluctuation after the shift.',
                      'residual_field_actions_at': 'residual_symmetry.continuous.field_actions',
                      'residual_gauge_field_actions_at': 'residual_symmetry.continuous.gauge_field_actions',
                      'residual_finite_embedding_at': 'residual_symmetry.discrete.embedding',
                      'matter_fields': 'All parent fields are retained, including all scalar fluctuations.',
                      'gauge_basis': 'Parent gauge connections, with broken and unbroken generator embeddings recorded separately.'},
        parameters=compiled['parameters'], broken_lagrangian=shifted,
    ))
