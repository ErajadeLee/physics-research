"""Independent four-dimensional anomaly identities and negative controls."""

import json
from pathlib import Path
import os
import unittest

from model_analysis.analysis import read_model_document
from model_analysis.anomalies import analyze_anomalies, mixed_rephasing_anomalies


ROOT = Path(__file__).resolve().parents[1]


def check(report, kind, *factors):
    return next(row for row in report['checks'] if row['kind'] == kind and row['factors'] == list(factors))


def lie(family, rank):
    return {'id': 'G', 'kind': 'lie', 'family': family, 'rank': rank}


def weyl(name, **reps):
    return {'id': name, 'spin': 'weyl', 'representations': reps}


class GaugeAnomalyTests(unittest.TestCase):
    def test_sm_and_scotogenic_extensions(self):
        for path in ('model_analysis/examples/sm_fields.json', 'model_analysis/examples/st_symmetry_fields.json',
                     'model_analysis/examples/ma_symmetry_fields.json'):
            with self.subTest(path=path):
                result = analyze_anomalies(read_model_document(ROOT/path))
                self.assertEqual(result['status'], 'passed')
                self.assertTrue(result['complete'])
                self.assertEqual({row['value'] for row in result['checks']}, {'0'})
                terms = check(result, 'G2_U1', 'weak', 'Y')['contributions']
                nonzero = {row['field']: row['value'] for row in terms if row['value'] != '0'}
                self.assertEqual(nonzero, {'L': '-3/4', 'Q': '3/4'})
                json.dumps(result, allow_nan=False)

    def test_su5_chiral_generation_and_deliberately_missing_antifundamental(self):
        uv = read_model_document(ROOT/'model_analysis/examples/chain_su5_uv.json')
        result = analyze_anomalies(uv)
        self.assertEqual(result['status'], 'passed')
        terms = check(result, 'G3', 'gut')['contributions']
        self.assertEqual({row['field']: row['value'] for row in terms}, {'Fbar5': '-1', 'F10': '1'})
        uv['fields'] = [f for f in uv['fields'] if f['id'] != 'Fbar5']
        self.assertEqual(analyze_anomalies(uv)['status'], 'failed')

    def test_su3_cubic_indices_and_chirality(self):
        model = {'groups': [lie('A', 2)], 'fields': [
            weyl('six', G=[2, 0]), weyl('bar10', G=[0, 3]), weyl('adjoint', G=[1, 1]),
            dict(weyl('right', G=[1, 0]), spin='right_weyl', flavours=2),
        ]}
        row = check(analyze_anomalies(model), 'G3', 'G')
        self.assertEqual(row['value'], '-22')
        self.assertEqual([term['value'] for term in row['contributions']], ['7', '-27', '0', '-2'])

    def test_dirac_expansion_and_explicit_right_weyl(self):
        groups = [lie('A', 2), {'id': 'Y', 'kind': 'u1'}]
        reps = {'G': [2, 0], 'Y': '-4/3'}
        for fields in ([{'id': 'd', 'kind': 'dirac', 'representations': reps}],
                       [weyl('l', **reps), dict(weyl('r', **reps), spin='right_weyl')]):
            with self.subTest(fields=fields):
                result = analyze_anomalies({'groups': groups, 'fields': fields})
                self.assertEqual(result['status'], 'passed')
                self.assertEqual(len(check(result, 'G3', 'G')['contributions']), 2)

    def test_witten_mod_two_is_not_just_counting_even_dimensional_reps(self):
        for label, parity in ((0, 0), (1, 1), (2, 0), (3, 0), (5, 1), (7, 0), (9, 1)):
            with self.subTest(label=label):
                model = {'groups': [lie('A', 1)], 'fields': [weyl('a', G=[label])]}
                result = analyze_anomalies(model)
                self.assertEqual(check(result, 'SU2_Witten', 'G')['value'], str(parity))
                self.assertEqual(result['status'], 'failed' if parity else 'passed')
                model['fields'][0]['flavours'] = 2
                self.assertEqual(analyze_anomalies(model)['status'], 'passed')

    def test_quadratic_index_normalization_and_symplectic_parity(self):
        for family, rank, labels, index in (('B', 2, [0, 1], '1/2'), ('C', 2, [1, 0], '1/2'),
                                             ('B', 3, [1, 0, 0], '1'), ('D', 5, [0,0,0,0,1], '2'),
                                             ('E', 6, [1,0,0,0,0,0], '3'), ('G', 2, [0,1], '1'),
                                             ('F', 4, [0,0,0,1], '3')):
            with self.subTest(family=family, rank=rank):
                model = {'groups': [lie(family, rank), {'id': 'Y', 'kind': 'u1'}],
                         'fields': [weyl('f', G=labels, Y=1)]}
                result = analyze_anomalies(model)
                self.assertEqual(check(result, 'G2_U1', 'G', 'Y')['value'], index)
                self.assertEqual(check(result, 'G3', 'G')['value'], '0')
                if index == '1/2':
                    self.assertEqual(check(result, 'Sp_Witten', 'G')['value'], '1')

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_spectators_and_mixed_u1s(self):
        model = {'groups': [{'id': 'A', 'kind': 'u1'}, {'id': 'B', 'kind': 'u1'},
                            {'id': 'F', 'kind': 'finite', 'order': 12, 'catalog_id': 3},
                            dict(lie('A', 1), role='global')],
                 'fields': [dict(weyl('f', A='1/2', B=-1, F=4, G=[1]), flavours=2)]}
        result = analyze_anomalies(model)
        # 2 flavours x 2 SU(2) x 3 A4 = 12 independent Weyl carriers.
        self.assertEqual(len(result['checks']), 6)
        self.assertEqual(check(result, 'U1_U1_U1', 'A', 'A', 'B')['value'], '-3')
        self.assertEqual(check(result, 'U1_U1_U1', 'A', 'B', 'B')['value'], '6')
        self.assertEqual(check(result, 'gravity2_U1', 'A')['value'], '6')
        self.assertEqual(check(result, 'gravity2_U1', 'B')['value'], '-12')

    def test_u1_cross_anomaly_only(self):
        model = {'groups': [{'id': name, 'kind': 'u1'} for name in ('A', 'B')],
                 'fields': [weyl('f', A=1, B=1), weyl('g', A=-1), weyl('h', B=-1)]}
        result = analyze_anomalies(model)
        self.assertEqual(result['status'], 'failed')
        self.assertEqual([row['factors'] for row in result['checks'] if row['status'] == 'failed'],
                         [['A','A','B'], ['A','B','B']])

    def test_incomplete_checks_and_known_failures_are_distinct(self):
        model = {'groups': [lie('A', 2)], 'fields': [weyl('f', G=[1, 0])]}
        result = analyze_anomalies(model, max_weights=1)
        self.assertEqual(result['status'], 'partial')
        self.assertIsNone(check(result, 'G3', 'G')['value'])
        self.assertTrue(result['diagnostics'])
        model['groups'].append({'id': 'P', 'kind': 'cyclic', 'order': 2, 'role': 'gauge'})
        result = analyze_anomalies(model)
        self.assertEqual(result['status'], 'failed')
        self.assertFalse(result['complete'])
        model['fields'] = []
        self.assertEqual(analyze_anomalies(model)['status'], 'partial')
        with self.assertRaises(ValueError):
            analyze_anomalies(model, max_weights=False)

    def test_unsupported_chiral_spin_never_infers_cancellation(self):
        model = {'groups': [{'id': 'A', 'kind': 'u1'}],
                 'fields': [{'id': 'rs', 'lorentz': ['1','1/2'], 'canonical_dimension': '3/2',
                             'reps': {'A': 1}}, weyl('other', A=1)]}
        result = analyze_anomalies(model)
        self.assertEqual(result['status'], 'partial')
        self.assertIsNone(check(result, 'gravity2_U1', 'A')['value'])


class MixedAnomalyTests(unittest.TestCase):
    def test_lepton_number_and_b_minus_l_with_neutrino_singlets(self):
        sm = {'fields': [], 'include_sm': True}
        lepton = mixed_rephasing_anomalies(sm, {'L': 1, 'ec': -1})
        self.assertEqual(check(lepton, 'G2_X', 'weak')['value'], '3/2')
        self.assertEqual(check(lepton, 'U1_U1_X', 'Y', 'Y')['value'], '-3/2')
        charge = {'L': -1, 'ec': 1, 'Q': '1/3', 'uc': '-1/3', 'dc': '-1/3'}
        result = mixed_rephasing_anomalies(sm, charge)
        self.assertEqual([(row['kind'], row['value']) for row in result['checks'] if row['value'] != '0'],
                         [('gravity2_X', '-3')])
        sm['fields'].append({'id': 'Nc', 'spin': 'weyl', 'su2': 1, 'y': 0, 'flavours': 3})
        self.assertEqual(mixed_rephasing_anomalies(sm, dict(charge, Nc=1))['status'], 'passed')

    def test_invalid_rephasing_assignments(self):
        model = {'groups': [], 'fields': [{'id': 'r', 'spin': 'scalar', 'reality': 'real'}, weyl('f')]}
        for values in (None, {'r': 1}, {'missing': 0}, {'f': 1.0}):
            with self.subTest(values=values), self.assertRaises(ValueError):
                mixed_rephasing_anomalies(model, values)


if __name__ == '__main__':
    unittest.main()
