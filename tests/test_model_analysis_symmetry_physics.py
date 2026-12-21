"""Physical selection-rule checks independent of a particular Smith basis."""

import json
from pathlib import Path
import os
import unittest

from model_analysis.symmetries import analyze_symmetries


MODELS = Path(__file__).resolve().parents[1] / 'model_analysis' / 'examples'
SIX_QUARK = {'id': 'six_quark', 'factors': ['uc', 'dc', 'dc']*2}


def by_id(rows, name):
    result, = [row for row in rows if row['id'] == name]
    return result


def real_singlet():
    # S and S^3 both explicitly break the same sign. Neither removal alone
    # protects a sign-odd operator. Its vacuum also matters for protection.
    model = {'groups': [], 'fields': [{'id': 'S', 'spin': 'scalar', 'reality': 'real'}]}
    config = {'couplings': {'linear': ['S'], 'cubic': ['S']*3, 'mass': ['S']*2},
              'targets': [{'id': 'odd', 'factors': ['S']*5},
                          {'id': 'even', 'factors': ['S']*6}],
              'probe': ['linear', 'cubic', 'mass']}
    return model, config


class SymmetryPhysicsTests(unittest.TestCase):
    def test_sm_accidental_baryon_and_lepton_number_before_extra_operators(self):
        # One common phase per species. The generic three-generation Yukawa
        # matrices leave B and L after the hypercharge direction is removed.
        result = analyze_symmetries({'include_sm': True, 'fields': []},
                                    {'targets': [SIX_QUARK], 'vev_fields': ['Phi']})
        self.assertEqual(result['status'], 'complete')
        self.assertEqual(result['action']['additional']['rank'], 2)
        self.assertEqual(result['vacuum']['additional']['rank'], 2)
        target = by_id(result['protection'], 'six_quark')
        self.assertGreater(target['declared_invariant_count'], 0)
        self.assertEqual(target['status'], 'already_forbidden')
        self.assertEqual(target['minimum_size'], 0)
        # The six-quark operator carries baryon number. The B-L direction
        # cancels mixed gauge anomalies but has a mixed gravitational anomaly.
        witness = target['solutions'][0]['witness']
        self.assertEqual(witness['type'], 'continuous')
        q = witness['charges']
        self.assertEqual(3*q['Q'] + q['L'], 0)
        self.assertEqual(witness['target_charge'], 2*q['uc'] + 4*q['dc'])
        self.assertNotEqual(q['L'], 0)
        for check in witness['mixed_anomalies']['checks']:
            if check['kind'] == 'gravity2_X':
                self.assertEqual(int(check['value']), 3*q['L'])
            else:
                self.assertEqual(check['value'], '0')

    def test_scalar_sextic_protection_in_both_inert_backgrounds(self):
        for case in ('st', 'ma'):
            with self.subTest(model=case):
                model = json.loads((MODELS / f'{case}_symmetry_fields.json').read_text(encoding='utf-8'))
                config = json.loads((MODELS / f'{case}_symmetry_config.json').read_text(encoding='utf-8'))
                result = analyze_symmetries(model, config)
                self.assertEqual(result['status'], 'complete')
                target = by_id(result['protection'], 'scalar_sextic')
                self.assertEqual(target['declared_invariant_count'], 1)
                self.assertEqual(target['status'], 'minimal_found')
                self.assertEqual(target['minimum_size'], 1)
                solution, = target['solutions']
                self.assertEqual(solution['set_to_zero'], ['lambda5'])
                witness = solution['witness']
                self.assertEqual(witness['type'], 'continuous')
                q = witness['charges']
                self.assertNotEqual(q['L'], 0)
                self.assertEqual(q.get('Phi', 0), 0)
                self.assertEqual(q.get('Omega', 0), 0)
                self.assertEqual(q.get('N', 0), 0)
                self.assertEqual(q.get('Sigma', 0), 0)
                self.assertEqual(q['eta'], -q['L'])
                self.assertEqual(q['ec'], -q['L'])
                self.assertEqual(witness['target_charge'], -2*q['eta'])
                self.assertEqual(by_id(result['naturalness'], 'lambda5')['status'], 'enhanced')
                self.assertEqual(by_id(result['naturalness'], 'portal')['status'], 'no_enhancement')

    def test_real_singlet_needs_both_odd_couplings_removed(self):
        model, config = real_singlet()
        result = analyze_symmetries(model, config, max_removed=2)
        target = by_id(result['protection'], 'odd')
        self.assertEqual(target['status'], 'minimal_found')
        self.assertEqual(target['minimum_size'], 2)
        solution, = target['solutions']
        self.assertEqual(set(solution['set_to_zero']), {'linear', 'cubic'})
        witness = solution['witness']
        self.assertEqual(witness['type'], 'finite')
        period, charge = witness['denominator'], witness['charges']['S']
        self.assertEqual((2*charge) % period, 0)
        self.assertNotEqual((5*charge) % period, 0)
        self.assertEqual(witness['target_charge'] % period, (5*charge) % period)
        self.assertFalse(by_id(result['protection'], 'even')['solutions'])
        for row in result['naturalness']:
            self.assertEqual(row['status'], 'no_enhancement')

    def test_nonzero_real_singlet_background_breaks_recovered_parity(self):
        model, config = real_singlet()
        config['vev_fields'] = ['S']
        result = analyze_symmetries(model, config, max_removed=2)
        self.assertFalse(by_id(result['protection'], 'odd')['solutions'])

    def test_z3_cubic_enhances_action_but_vev_breaks_its_protecting_current(self):
        model = {'groups': [{'id': 'P', 'kind': 'cyclic', 'order': 3}],
                 'fields': [{'id': 'S', 'spin': 'scalar', 'representations': {'P': 1}}]}
        config = {'couplings': {'cubic': ['S']*3}, 'probe': ['cubic'],
                  'vev_fields': ['S'], 'targets': [{'id': 'third', 'factors': ['S']*3}]}
        result = analyze_symmetries(model, config)
        cubic = by_id(result['naturalness'], 'cubic')
        self.assertEqual(cubic['status'], 'enhanced')
        self.assertEqual(cubic['witness']['type'], 'continuous')
        self.assertFalse(cubic['survives_vevs'])
        self.assertIsNone(cubic['vacuum_witness'])
        self.assertFalse(by_id(result['protection'], 'third')['solutions'])

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_limited_finite_character_check_preserves_valid_phase_evidence(self):
        # The finite-character data offer no fifth Adams trace. This limits
        # the optional operator count, not the real singlet's sign selection.
        model, config = real_singlet()
        model['groups'] = [{'id': 'A', 'kind': 'finite', 'order': 12, 'catalog_id': 3}]
        model['fields'][0]['representations'] = {'A': 1}
        result = analyze_symmetries(model, config)
        odd = by_id(result['protection'], 'odd')
        self.assertIsNone(odd['declared_invariant_count'])
        self.assertTrue(odd['invariant_scope'])
        self.assertEqual(odd['minimum_size'], 2)
        self.assertEqual(odd['solutions'][0]['witness']['type'], 'finite')

    def test_two_distinct_monomials_with_identical_charge(self):
        # S^2 and |S|^2 S^2 both break Z4 down to the imposed Z2.
        # S^4 is allowed in the enhanced limit, and need not be deleted.
        model = {'groups': [{'id': 'P', 'kind': 'cyclic', 'order': 2}],
                 'fields': [{'id': 'S', 'spin': 'scalar', 'representations': {'P': 1}}]}
        config = {'couplings': {'bilinear': ['S', 'S'], 'quartic': ['~S', 'S', 'S', 'S']},
                  'probe': ['bilinear', 'quartic'],
                  'targets': [{'id': 'split', 'factors': ['S', 'S']}]}
        result = analyze_symmetries(model, config)
        self.assertEqual(result['action']['additional']['rank'], 0)
        self.assertFalse(result['action']['additional']['finite'])
        self.assertEqual({s['status'] for s in result['naturalness']}, {'no_enhancement'})
        target = by_id(result['protection'], 'split')
        self.assertEqual(target['minimum_size'], 2)
        solution, = target['solutions']
        self.assertEqual(set(solution['set_to_zero']), {'bilinear', 'quartic'})
        witness = solution['witness']
        q, d = witness['charges']['S'], witness['denominator']
        self.assertEqual(4*q % d, 0)
        self.assertNotEqual(2*q % d, 0)

    def test_partial_inventory_cannot_establish_a_protection_limit(self):
        model, _ = real_singlet()
        result = analyze_symmetries(model, {'targets': [{'id': 'odd', 'factors': ['S']*5}]},
                                    max_monomials=1)
        self.assertEqual(result['status'], 'partial')
        self.assertFalse(result['protection'])
        self.assertFalse(result['naturalness'])

    def test_trial_budget_cannot_turn_a_missed_pair_into_a_no_go(self):
        model, config = real_singlet()
        result = analyze_symmetries(model, config, max_trials=1)
        target = by_id(result['protection'], 'odd')
        self.assertEqual(target['status'], 'inconclusive')
        self.assertIsNone(target['minimum_size'])
        self.assertFalse(target['solutions'])


if __name__ == '__main__':
    unittest.main()
