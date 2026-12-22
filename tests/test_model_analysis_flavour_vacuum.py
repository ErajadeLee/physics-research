# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Vacuum witnesses use the same compact gauge action as the compiler."""
import json
import unittest
from functools import lru_cache

import sympy as sp

from model_analysis.flavour_vacuum import vacuum_generators
from model_analysis.lagrangian import compile_lagrangian
from model_analysis.lie import ResourceLimit


I = sp.I
SU2 = [sp.diag(I, -I), sp.Matrix([[0, 1], [-1, 0]]), sp.Matrix([[0, I], [I, 0]])]
PAIR = [('H', 0), ('H', 1)]


@lru_cache(None)
def pair(gauge='u1', role='gauge'):
    factor = {'id': 'G', 'kind': gauge, 'role': role}
    if gauge == 'lie':
        factor.update(family='A', rank=1)
    return compile_lagrangian({'groups': [factor], 'fields': [
        {'id': 'H', 'spin': 'scalar', 'flavours': 2, 'reps': {'G': [1] if gauge == 'lie' else 1}}]})


class FlavourVacuumTests(unittest.TestCase):
    def test_one_common_compensator_for_all_vevs(self):
        v = [{'field': 'H', 'value': 1}]
        kept, details = vacuum_generators(pair(), PAIR, SU2, v)
        self.assertEqual(kept, [SU2[0]])
        self.assertEqual(details['direct_dimension'], 0)
        self.assertEqual(details['compensated_dimension'], 1)
        self.assertEqual(details['unbroken_gauge_dimension'], 0)
        self.assertEqual(details['witnesses'][0]['gauge_coordinates'], ['-1'])
        v.append({'field': 'H', 'flavour': 1, 'value': 'I'})
        # Both entries must share the same U(1) compensator. Opposite phases fail.
        self.assertEqual(vacuum_generators(pair(), PAIR, [SU2[0]], v)[0], [])
        kept, details = vacuum_generators(pair(), PAIR, SU2, v)
        self.assertEqual(kept, [SU2[1]])
        self.assertEqual(details['witnesses'][0]['gauge_coordinates'], ['-1'])
        json.dumps(details)

    def test_global_charge_cannot_compensate(self):
        kept, details = vacuum_generators(pair(role='global'), PAIR, SU2, [{'field': 'H', 'value': 1}])
        self.assertFalse(kept)
        self.assertEqual(details['gauge_dimension'], 0)

    def test_two_doublets_locked_to_gauge_su2(self):
        v = [{'field': 'H', 'flavour': i, 'indices': [i], 'value': '1/sqrt(2)'} for i in range(2)]
        kept, details = vacuum_generators(pair('lie'), PAIR, SU2 + [I*sp.eye(2)], v)
        self.assertEqual(kept, SU2)
        self.assertEqual(details['direct_dimension'], 0)
        self.assertEqual(details['compensated_dimension'], 3)
        self.assertEqual(details['gauge_dimension'], 3)
        self.assertEqual(details['unbroken_gauge_dimension'], 0)
        # The doublet gauge basis K0, R0, I0 has the same matrices as SU2 above.
        for x, row in zip(kept, details['witnesses']):
            t = sum((int(c)*g for c, g in zip(row['gauge_coordinates'], SU2)), sp.zeros(2))
            self.assertEqual(x + t.T, sp.zeros(2))
        # Rank-one background has both directly invariant and compensated directions.
        kept, details = vacuum_generators(pair('lie'), PAIR, SU2 + [I*sp.eye(2)], v[:1])
        self.assertEqual(len(kept), 2)
        self.assertEqual(details['direct_dimension'], 1)
        self.assertEqual(details['compensated_dimension'], 1)
        self.assertEqual([r['needs_compensation'] for r in details['witnesses']], [False, True])

    def test_real_triplet_nontrivial_conjugation_without_flavour(self):
        lag = compile_lagrangian({'groups': [{'id': 'G', 'kind': 'lie', 'family': 'A', 'rank': 1}],
                                  'fields': [{'id': 'X', 'spin': 'scalar', 'reality': 'real',
                                              'reps': {'G': [2]}}]})
        # The middle component obeys v* = -v in this basis.
        row = {'field': 'X', 'indices': [1], 'value': 'I'}
        kept, details = vacuum_generators(lag, [('X', 0)], [], [row])
        self.assertEqual(kept, [])
        self.assertEqual(details['unbroken_gauge_dimension'], 1)
        with self.assertRaisesRegex(ValueError, 'reality'):
            vacuum_generators(lag, [('X', 0)], [], [{**row, 'value': 1}])

    def test_no_background_and_no_gauge(self):
        kept, details = vacuum_generators(pair(), PAIR, SU2, [])
        self.assertEqual(kept, SU2)
        self.assertEqual(details['unbroken_gauge_dimension'], 1)
        self.assertEqual(details['direct_dimension'], 3)
        lag = compile_lagrangian({'groups': [], 'fields': [
            {'id': 'S', 'spin': 'scalar', 'reality': 'real'}, {'id': 'F', 'spin': 'weyl'}]})
        kept, details = vacuum_generators(lag, [('S', 0), ('F', 0)], [sp.diag(0, I)],
                                          [{'field': 'S', 'value': 'sqrt(2)'}])
        self.assertEqual(kept, [sp.diag(0, I)])
        self.assertEqual(details['witnesses'][0]['gauge_coordinates'], [])
        with self.assertRaisesRegex(ValueError, 'scalar'):
            vacuum_generators(lag, [('S', 0), ('F', 0)], [], [{'field': 'F', 'value': 1}])
        with self.assertRaisesRegex(ValueError, 'reality'):
            vacuum_generators(lag, [('S', 0), ('F', 0)], [], [{'field': 'S', 'value': 'I'}])

    def test_bad_entries_and_budget(self):
        row = {'field': 'H', 'indices': [1], 'value': 1}
        for bad in (None, [row, row], [{'field': 'H', 'value': 1}], [{}],
                    [{**row, 'indices': [True]}], [{**row, 'indices': [2]}],
                    [{**row, 'flavour': 2}], [{**row, 'bad': 0}], [{**row, 'value': 'v'}]):
            with self.subTest(bad=bad), self.assertRaises(ValueError):
                vacuum_generators(pair('lie'), PAIR, SU2, bad)
        with self.assertRaises(ResourceLimit):
            vacuum_generators(pair('lie'), PAIR, SU2, [row], max_entries=1)
        with self.assertRaises(ResourceLimit):
            vacuum_generators({**pair('lie'), 'status': 'partial'}, PAIR, SU2, [row])
