# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Exact membership of known pure-U(1) remnants in connected target tori."""

from fractions import Fraction
import unittest

from model_analysis.chains import _symmetry_data
from model_analysis.chain_embeddings import validate_embedding
from model_analysis.chain_torus import check_torus_remnants
from model_analysis.breaking import _read_vevs
from model_analysis.discrete_stabilizer import torus_stabilizer
from model_analysis.stabilizer import ContinuousParent
from model_analysis.target_vev import _target_basis


def _compiled(model):
    return _symmetry_data(model, max_entries=2_000_000, max_rep_dimension=128, max_gauge_generators=128)


class ChainTorusTests(unittest.TestCase):
    def test_su2_spectator_does_not_absorb_independent_z2(self):
        uv = {'groups': [{'id': 'S', 'kind': 'lie', 'family': 'A', 'rank': 1, 'global_form': 'SU(2)'},
                         {'id': 'Y', 'kind': 'u1', 'charge_unit': '1'}],
              'fields': [{'id': 'H', 'spin': 'scalar', 'representations': {'S': [0], 'Y': 2}}]}
        ir = {'groups': [{'id': 'S', 'kind': 'lie', 'family': 'A', 'rank': 1}], 'fields': []}
        compiled = _compiled(uv)
        parent = ContinuousParent(compiled)
        embedding = validate_embedding(uv, ir, {'factor_embeddings': [{'target_factor': 'S', 'kind': 'lie',
            'simple_roots': [{'parent_factor': 'S', 'root': [1]}]}]})
        target = _target_basis(parent, embedding['target'], 2_000_000)
        vevs = _read_vevs([{'field': 'H', 'components': [{'indices': [0, 0], 'coefficient': 1}]}], compiled, 2_000_000)
        found, detail = check_torus_remnants(parent, target, torus_stabilizer(compiled, vevs))
        self.assertFalse(found)
        self.assertEqual(detail['status'], 'additional_remnant')
        self.assertEqual(detail['generators'][0]['lattice_index'], 2)
        self.assertEqual(detail['generators'][0]['augmented_lattice_index'], 1)

    def test_electroweak_pure_hypercharge_z3_is_inside_em_torus(self):
        uv = {'groups': [{'id': 'W', 'kind': 'lie', 'family': 'A', 'rank': 1, 'global_form': 'SU(2)'},
                         {'id': 'Y', 'kind': 'u1', 'charge_unit': '1/6'}],
              'fields': [{'id': 'H', 'spin': 'scalar', 'representations': {'W': [1], 'Y': '1/2'}}]}
        compiled = _compiled(uv)
        parent = ContinuousParent(compiled)
        target = _target_basis(parent, {'generators': [{'coefficients': [
            {'factor': 'W', 'generator': 'K0', 'coefficient': '1/2'},
            {'factor': 'Y', 'generator': 'Q', 'coefficient': 1}]}]}, 2_000_000)
        vevs = _read_vevs([{'field': 'H', 'components': [{'indices': [1, 0], 'coefficient': 1}]}], compiled, 2_000_000)
        torus = torus_stabilizer(compiled, vevs)
        self.assertEqual(torus['component_group_order'], 3)
        found, detail = check_torus_remnants(parent, target, torus)
        self.assertTrue(found)
        self.assertEqual(detail['target_cartan_rank'], 1)
        # exp(4 pi i Q_em) is a pure hypercharge rotation because
        # exp(4 pi i T3) is the identity in SU2.
        self.assertTrue(detail['generators'][0]['in_connected_target_cartan'])

    def test_full_cartan_contains_every_torus_representative(self):
        uv = {'groups': [{'id': 'U', 'kind': 'u1', 'charge_unit': '1'}],
              'fields': [{'id': 'H', 'spin': 'scalar', 'representations': {'U': 4}}]}
        compiled = _compiled(uv)
        parent = ContinuousParent(compiled)
        vevs = _read_vevs([{'field': 'H', 'components': [{'indices': [0], 'coefficient': 1}]}], compiled, 2_000_000)
        found, detail = check_torus_remnants(parent, [{0: Fraction(1)}], torus_stabilizer(compiled, vevs))
        self.assertTrue(found)
        self.assertEqual(detail['annihilator_rank'], 0)
        self.assertTrue(detail['lattice_full_row_rank'])

    def test_intersection_does_not_project_a_noncartan_generator(self):
        uv = {'groups': [{'id': 'W', 'kind': 'lie', 'family': 'A', 'rank': 1},
                         {'id': 'Y', 'kind': 'u1', 'charge_unit': '1'}], 'fields': []}
        compiled = _compiled(uv)
        parent = ContinuousParent(compiled)
        indices = {(x['factor'], x['name']): i for i, x in enumerate(parent.generators)}
        target = [{indices['W', 'R0']: Fraction(1), indices['Y', 'Q']: Fraction(1)}]
        torus = {'status': 'complete', 'parent_factors': [{'id': 'Y', 'charge_unit': '1'}],
                 'component_group_order': 2, 'embedding': {'cyclic_generators': [{'order': 2, 'parent_turns': ['1/2']}]}}
        found, detail = check_torus_remnants(parent, target, torus)
        self.assertFalse(found)
        self.assertEqual(detail['target_cartan_rank'], 0)

    def test_joint_lattice_membership_and_charge_units_are_exact(self):
        uv = {'groups': [{'id': f'U{i}', 'kind': 'u1', 'charge_unit': '1'} for i in range(3)], 'fields': []}
        parent = ContinuousParent(_compiled(uv))
        torus = {'status': 'complete', 'parent_factors': [{'id': f'U{i}', 'charge_unit': '1'} for i in range(3)],
                 'component_group_order': 2, 'embedding': {'cyclic_generators': [{'order': 2, 'parent_turns': ['1/2', 0, '1/2']}]}}
        target = [{0: Fraction(1), 1: Fraction(2), 2: Fraction(3)}]
        self.assertTrue(check_torus_remnants(parent, target, torus)[0])
        torus['embedding']['cyclic_generators'][0]['parent_turns'][1] = '1/2'
        self.assertFalse(check_torus_remnants(parent, target, torus)[0])
        with self.assertRaises(ValueError):
            torus['parent_factors'][0]['charge_unit'] = '1/2'
            check_torus_remnants(parent, target, torus)

    def test_unknown_parent_quotient_keeps_failed_membership_unresolved(self):
        uv = {'groups': [{'id': 'W', 'kind': 'lie', 'family': 'A', 'rank': 1},
                         {'id': 'Y', 'kind': 'u1', 'charge_unit': '1'}], 'fields': []}
        parent = ContinuousParent(_compiled(uv))
        target = [{i: Fraction(1)} for i, row in enumerate(parent.generators) if row['factor'] == 'W']
        torus = {'status': 'complete', 'parent_factors': [{'id': 'Y', 'charge_unit': '1'}],
                 'component_group_order': 2, 'embedding': {'cyclic_generators': [{'order': 2, 'parent_turns': ['1/2']}]}}
        found, detail = check_torus_remnants(parent, target, torus)
        self.assertFalse(found)
        self.assertEqual(detail['status'], 'unresolved')
        self.assertFalse(detail['parent_coroot_lattice_is_full'])

    def test_cartan_intersection_uses_cancellation_between_generators(self):
        uv = {'groups': [{'id': 'W', 'kind': 'lie', 'family': 'A', 'rank': 1},
                         {'id': 'Y', 'kind': 'u1', 'charge_unit': '1'}], 'fields': []}
        parent = ContinuousParent(_compiled(uv))
        indices = {(x['factor'], x['name']): i for i, x in enumerate(parent.generators)}
        target = [{indices['W', 'R0']: Fraction(1), indices['Y', 'Q']: Fraction(1)},
                  {indices['W', 'R0']: Fraction(1), indices['Y', 'Q']: Fraction(-1)}]
        torus = {'status': 'complete', 'parent_factors': [{'id': 'Y', 'charge_unit': '1'}],
                 'component_group_order': 2, 'embedding': {'cyclic_generators': [{'order': 2, 'parent_turns': ['1/2']}]}}
        found, detail = check_torus_remnants(parent, target, torus)
        self.assertTrue(found)
        self.assertEqual(detail['target_cartan_rank'], 1)


if __name__ == '__main__':
    unittest.main()
