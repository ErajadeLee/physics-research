"""Fermion masses reconstructed from compiled, shifted Grassmann polynomials."""

from copy import deepcopy
import json
from pathlib import Path
import os
import unittest

import sympy as sp

from model_analysis.breaking import break_model
from model_analysis.lagrangian import compile_lagrangian
from model_analysis.lie import ResourceLimit
from model_analysis.mass_common import parameter_symbols
from model_analysis.mass_fermion import build_fermion_sector, fermion_mass_sector
from model_analysis.vev_shift import shift_action


EXAMPLES = Path(__file__).resolve().parents[1] / 'model_analysis' / 'examples'


def _unshifted(document):
    compiled = compile_lagrangian(document)
    return {'structured_input': compiled['structured_input'],
            'parent_coverage': compiled['coverage'], 'parameters': compiled['parameters'],
            'broken_lagrangian': shift_action(compiled, {})}


class FermionMassTests(unittest.TestCase):
    def test_majorana_flavour_tensor_has_displayed_operator_normalization(self):
        report = _unshifted({'groups': [], 'fields': [{'id': 'N', 'spin': 'weyl', 'flavours': 2}]})
        sector = build_fermion_sector(report)
        p = parameter_symbols(report)
        self.assertEqual(sector['mass_matrix'], sp.Matrix([
            [-2*p['c_M_1'], -p['c_M_2']], [-p['c_M_2'], -2*p['c_M_3']],
        ]))
        self.assertEqual(sector['kinetic_matrix'], sp.eye(2))
        self.assertEqual(sector['status'], 'complete')
        self.assertEqual(sector['quadratic_reconstruction'], 'verified_for_available_terms')
        self.assertEqual(len(sector['component_map']), 8)
        # Reports, including source maps, remain serializable without custom hooks.
        json.dumps(fermion_mass_sector(report))

    def test_right_weyl_uses_the_conjugate_operator_once(self):
        report = _unshifted({'groups': [], 'fields': [{'id': 'N', 'spin': 'right_weyl'}]})
        sector = build_fermion_sector(report)
        c = parameter_symbols(report)['c_M_1']
        self.assertEqual(sector['mass_matrix'], sp.Matrix([[2*sp.conjugate(c)]]))
        self.assertEqual(sector['coordinates'][0]['species'], '~N')
        self.assertEqual(sector['component_map'][('N', 0, 0, 1)], {(0, 1, True): 1})
        self.assertEqual(sector['component_map'][('~N', 0, 1, 0)], {(0, 1, False): 1})

    def test_left_right_dirac_pair_and_generated_dirac_pair(self):
        group = {'id': 'U', 'kind': 'u1'}
        fields = [{'id': 'L', 'spin': 'weyl', 'representations': {'U': 1}},
                  {'id': 'R', 'spin': 'right_weyl', 'representations': {'U': 1}}]
        for source in (fields, [{'id': 'D', 'kind': 'dirac', 'representations': {'U': 1}}]):
            with self.subTest(source=source):
                report = _unshifted({'groups': [group], 'fields': source})
                sector = build_fermion_sector(report)
                c = parameter_symbols(report)['c_M_1']
                self.assertEqual(sector['mass_matrix'], sp.Matrix([[0, -c], [-c, 0]]))
                self.assertEqual(sector['kinetic_matrix'], sp.eye(2))

    def test_complex_vev_induces_mass_with_the_correct_phase(self):
        document = {'groups': [{'id': 'U', 'kind': 'u1'}], 'fields': [
            {'id': 'S', 'spin': 'scalar', 'representations': {'U': -2}},
            {'id': 'N', 'spin': 'weyl', 'representations': {'U': 1}},
        ]}
        background = {'vevs': [{'field': 'S', 'amplitude': 'v', 'components': [
            {'indices': [0], 'coefficient': {'root_of_unity': [4, 1]}}
        ]}]}
        report = break_model(document, background)
        p = parameter_symbols(report)
        sector = build_fermion_sector(report)
        self.assertEqual(sector['mass_matrix'], sp.Matrix([[-2*sp.I*p['c_Y_1']*p['v']]]))
        self.assertEqual(sector['source_quadratic_summands'], 2)

    def test_nonorthonormal_triplet_metric_gives_degenerate_canonical_masses(self):
        report = _unshifted({
            'groups': [{'id': 'G', 'kind': 'lie', 'family': 'A', 'rank': 1, 'role': 'global'}],
            'fields': [{'id': 'N', 'spin': 'weyl', 'representations': {'G': [2]}}],
        })
        sector = build_fermion_sector(report)
        self.assertEqual(sector['kinetic_matrix'], sp.diag(1, 2, 4))
        normalizer = sp.diag(1, 1/sp.sqrt(2), sp.Rational(1, 2))
        normalized = normalizer.T * sector['mass_matrix'] * normalizer
        c = parameter_symbols(report)['c_M_1']
        self.assertEqual(sp.simplify(normalized.H * normalized), c*sp.conjugate(c)*sp.eye(3))

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_pseudoreal_finite_doublet_pairs_flavours(self):
        report = _unshifted({
            'groups': [{'id': 'Q8', 'kind': 'finite', 'order': 8, 'catalog_id': 4}],
            'fields': [{'id': 'N', 'spin': 'weyl', 'flavours': 2, 'representations': {'Q8': 5}}],
        })
        sector = build_fermion_sector(report)
        mass = sector['mass_matrix']
        self.assertEqual(mass.shape, (4, 4))
        self.assertEqual(mass, mass.T)
        self.assertEqual(mass[:2, :2], sp.zeros(2))
        self.assertEqual(mass[2:, 2:], sp.zeros(2))
        self.assertNotEqual(mass[:2, 2:], sp.zeros(2))
        self.assertEqual(mass.rank(), 4)

    def test_sm_charged_yukawas_have_full_rank(self):
        document = json.loads((EXAMPLES / 'sm_fields.json').read_text(encoding='utf-8'))
        background = json.loads((EXAMPLES / 'sm_ewsb.json').read_text(encoding='utf-8'))
        report = break_model(document, background)
        sector = build_fermion_sector(report)
        parameters = parameter_symbols(report)
        point = {parameters['v']: 1}
        field_types = {row['id']: row['statistics'] for row in report['structured_input']['fields']}
        for term in report['broken_lagrangian']['local_terms']:
            if term['kind'] != 'yukawa':
                continue
            factors = [component for component in term['polynomial'][0]['components']
                       if field_types[component[0].removeprefix('~')] == 'fermion']
            point[parameters[term['coefficient']]] = int(factors[0][1] == factors[1][1])
        mass = sector['mass_matrix'].subs(point)
        self.assertEqual(mass.shape, (45, 45))
        self.assertEqual(mass.rank(), 42)
        left = [row['index'] for row in sector['coordinates']
                if row['field'] == 'L' and row['internal_indices'][1] == 1]
        right = [row['index'] for row in sector['coordinates'] if row['field'] == 'ec']
        self.assertEqual(mass.extract(left, right).rank(), 3)

    def test_partial_coverage_limits_and_invalid_conjugate_are_not_hidden(self):
        report = _unshifted({'groups': [], 'fields': [{'id': 'N', 'spin': 'weyl', 'flavours': 2}]})
        with self.assertRaises(ResourceLimit):
            build_fermion_sector(report, max_coordinates=1)
        partial = deepcopy(report)
        partial['parent_coverage']['unresolved_tensors'].append({'factors': ['N', 'N'], 'reason': 'test budget'})
        self.assertEqual(build_fermion_sector(partial)['status'], 'partial')
        scalar_only = deepcopy(report)
        scalar_only['parent_coverage']['unresolved_tensors'].append({'factors': ['S']*4, 'reason': 'test budget'})
        self.assertEqual(build_fermion_sector(scalar_only)['status'], 'complete')
        missing = deepcopy(report)
        missing['broken_lagrangian']['field_basis'] = []
        result = build_fermion_sector(missing)
        self.assertEqual(result['status'], 'partial')
        self.assertTrue(result['diagnostics'])
        invalid = deepcopy(report)
        invalid['broken_lagrangian']['local_terms'][0]['conjugate_polynomial'][0]['coefficient'] = 7
        with self.assertRaisesRegex(ArithmeticError, 'Hermitian'):
            build_fermion_sector(invalid)


if __name__ == '__main__':
    unittest.main()
