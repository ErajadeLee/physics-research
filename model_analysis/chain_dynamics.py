# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Check candidate chain backgrounds at one common tree-level parameter point.

This module does not infer a thermal history from a stabilizer-inclusion graph.
It deliberately solves tadpoles at most once, at the endpoint, and retains the
same parent couplings when inspecting every earlier background.
"""

from __future__ import annotations

from copy import deepcopy

from .analysis import source_digest


def _parameter_definitions(report):
    rows = report.get('parameters', [])
    definitions = {row['id']: row for row in rows}
    if len(rows) != len(definitions):
        raise ValueError('A chain dynamics report contains duplicate parent parameter definitions.')
    return definitions


def _summary(identifier, spectrum):
    scalar = spectrum['mass_basis']['scalar']
    return {
        'id': identifier,
        'status': 'partial' if spectrum['scalar']['status'] != 'complete' else
                  'conditional' if spectrum['stationarity']['status'] in ('conditional', 'partial', 'satisfied_within_tolerance')
                  or scalar['status'] in ('requires_parameters', 'conditional', 'partial', 'unavailable')
                  else 'complete',
        'stationarity': spectrum['stationarity'],
        'vacuum_assessment': spectrum['vacuum_assessment'],
        'scalar_curvature': scalar.get('curvature', 'undetermined'),
        'scalar_mass_squared': scalar.get('mass_squared'),
        'scalar_basis_status': scalar['status'],
        'goldstones': {key: spectrum.get('goldstones', {}).get(key)
                       for key in ('rank', 'ward_identity')},
        'parameter_values': spectrum['parameter_values'],
        'parent_action_status': spectrum['parent_action_status'],
    }


def evaluate_chain_dynamics(nodes, configuration=None, *, max_coordinates=512,
                            max_expansion_entries=2_000_000):
    """Assess ordered ``{'id', 'broken_report'}`` nodes at common couplings.

    ``configuration`` is the spectrum configuration. Its ``solve_tadpoles``
    list is used only at the final non-reference node. Resolved endpoint
    parameter assignments are then applied unchanged to all preceding nodes;
    no stage is allowed to silently retune the UV potential. An endpoint-only
    VEV symbol occurring in the solution is retained at earlier stages as a
    real reference parameter, never introduced as an additional background.

    A node ``{'id': ..., 'reference_only': True}`` is an explicitly untested
    reference, useful for the unbroken UV endpoint. None disables this optional
    check; an explicit empty configuration requests symbolic conditions.

    Completion means the tree-level checks ran. Even a chain of stationary
    local minima is not a proof of tunnelling, thermal evolution, scale
    separation, or the validity of integrating out selected IR fields.
    """
    if configuration is None:
        return {'status': 'not_requested', 'assessment': 'not_tested',
                'thermal_history': 'not_tested', 'tunnelling': 'not_tested'}
    if not isinstance(nodes, (list, tuple)) or not nodes:
        raise ValueError('Chain dynamics requires an ordered nonempty node list.')
    if not isinstance(configuration, dict):
        raise ValueError('Chain dynamics configuration must be a spectrum configuration object.')
    selected, identities = [], set()
    references = []
    for node in nodes:
        if not isinstance(node, dict) or not isinstance(node.get('id'), str) or not node['id']:
            raise ValueError('Each chain dynamics node needs a nonempty string id.')
        if node['id'] in identities:
            raise ValueError('Chain dynamics node IDs must be distinct.')
        identities.add(node['id'])
        if node.get('reference_only') is True:
            if 'broken_report' in node:
                raise ValueError('A reference-only node must not also supply a broken report.')
            references.append({'id': node['id'], 'status': 'not_tested', 'reason': 'reference_only'})
            continue
        report = node.get('broken_report')
        if not isinstance(report, dict) or report.get('task') != 'break' or 'broken_lagrangian' not in report:
            raise ValueError(f"Dynamics node {node['id']} requires a VEV-shifted break report.")
        selected.append((node['id'], report))
    if not selected:
        raise ValueError('Chain dynamics requires at least one non-reference background.')

    endpoint_id, endpoint = selected[-1]
    parent_digest = endpoint.get('source_model_sha256')
    if not isinstance(parent_digest, str) or not parent_digest:
        raise ValueError('Break reports require a source-model digest for common-parameter checks.')
    definitions = _parameter_definitions(endpoint)
    vev_definitions = {}
    for identifier, report in selected:
        if report.get('source_model_sha256') != parent_digest:
            raise ValueError('All chain dynamics backgrounds must come from the same UV model.')
        if report.get('structured_input') != endpoint.get('structured_input'):
            raise ValueError('Chain stages have different structured UV models despite their supplied digests.')
        if _parameter_definitions(report) != definitions:
            raise ValueError('Chain stages have different parent parameter definitions; recompile them with the same action settings.')
        for row in report.get('vev_parameters', []):
            if row['id'] in definitions:
                raise ValueError('A VEV parameter collides with a parent action parameter.')
            previous = vev_definitions.get(row['id'])
            if previous is not None and previous != row:
                raise ValueError('A VEV amplitude has inconsistent parameter definitions across stages.')
            vev_definitions[row['id']] = row

    def augmented(report):
        # Reference parameters make the same endpoint-derived expression legal
        # in an earlier report; neither vevs nor vev_parameters are changed.
        result = deepcopy(report)
        active = {row['id'] for row in result.get('vev_parameters', [])}
        for name, definition in vev_definitions.items():
            if name not in active:
                result['parameters'].append({'id': name, 'type': definition.get('type', 'real'),
                                              'mass_dimension': definition.get('mass_dimension', '1'),
                                              'sector': 'chain_reference_amplitude'})
        return result

    from .spectrum import analyze_spectrum
    options = {'max_coordinates': max_coordinates,
               'max_expansion_entries': max_expansion_entries}
    endpoint_result = analyze_spectrum(augmented(endpoint), deepcopy(configuration), **options)
    common_values = endpoint_result['parameter_values']
    common_configuration = {'parameters': common_values}
    if 'tolerance' in configuration:
        common_configuration['tolerance'] = configuration['tolerance']
    results = []
    for identifier, report in selected:
        result = (endpoint_result if identifier == endpoint_id else
                  analyze_spectrum(augmented(report), common_configuration, **options))
        summary = _summary(identifier, result)
        summary['vevs'] = deepcopy(report.get('vevs', []))
        results.append(summary)

    stationarity = [row['stationarity']['status'] for row in results]
    curvature = [row['scalar_curvature'] for row in results]
    partial = any(row['status'] == 'partial' for row in results)
    conditional = any(row['status'] == 'conditional' for row in results)
    all_stationary = all(value == 'satisfied' for value in stationarity)
    all_nonnegative = all(value in ('positive_definite', 'positive_semidefinite', 'empty')
                          for value in curvature)
    if any(value == 'not_satisfied' for value in stationarity):
        assessment = 'nonstationary_stage_at_common_parameters'
    elif all_stationary and any(value == 'negative_directions' for value in curvature):
        assessment = 'unstable_stationary_stage_at_common_parameters'
    elif partial:
        assessment = 'incomplete'
    elif all_stationary and all_nonnegative:
        assessment = 'all_tested_stages_stationary_with_nonnegative_quadratic_curvature'
    else:
        assessment = 'conditional'
    return {
        'status': 'partial' if partial else 'conditional' if conditional or assessment == 'conditional' else 'complete',
        'assessment': assessment,
        'source_model_sha256': parent_digest,
        'configuration_sha256': source_digest(configuration),
        'shared_parameter_consistency': 'enforced_same_UV_couplings',
        'common_parameter_point': dict(common_values),
        'tadpole_policy': 'solve_only_at_final_background_then_reuse_couplings',
        'endpoint_node': endpoint_id,
        'endpoint_tadpole_solution': endpoint_result['tadpole_solution'],
        'endpoint_reference_amplitudes': sorted(vev_definitions),
        'stages': results,
        'untested_reference_nodes': references,
        'thermal_history': 'not_tested',
        'tunnelling': 'not_tested',
        'heavy_field_decoupling': 'not_tested',
        'scope': 'Zero-temperature local tree-level checks of the specified cumulative VEV backgrounds in one UV potential. Nonnegative quadratic curvature does not prove stability along additional flat directions or the physical realization of any transition.',
    }
