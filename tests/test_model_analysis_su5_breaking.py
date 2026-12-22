# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Checks of the SU(5) adjoint breaking in the defining matrix representation."""

from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import unittest

from model_analysis.breaking import break_model
from model_analysis.finite import Cyclotomic
from model_analysis.gauge import compact_gauge_basis
from model_analysis.generators import lie_representation
from model_analysis.tensors import decode_exact


EXAMPLES = Path(__file__).resolve().parents[1] / 'model_analysis' / 'examples'


def _read(name):
    return json.loads((EXAMPLES / name).read_text(encoding='utf-8'))


def _combine(terms):
    result = {}
    for scale, matrix in terms:
        for entry, value in matrix.items():
            result[entry] = result.get(entry, 0) + scale * value
    return {entry: value for entry, value in result.items() if value}


def _multiply(first, second):
    result = {}
    for (i, k), a in first.items():
        for (l, j), b in second.items():
            if k == l:
                result[i, j] = result.get((i, j), 0) + a * b
    return result


def _adjoint_matrices():
    """Transport the highest-weight adjoint basis by commutators with E_(i+1,i)."""
    rep = lie_representation('A', 4, [1, 0, 0, 1])
    parents = {}
    for index in range(4):
        for parent, entries in enumerate(zip(*rep.generators[3*index + 1])):
            column = {child: value for child, value in enumerate(entries) if value}
            if column:
                parents.setdefault(max(column), (index, parent, column))

    matrices = [{(0, 4): Fraction(1)}]
    for child in range(1, rep.dimension):
        index, parent, column = parents[child]
        lowering = {(index + 1, index): Fraction(1)}
        terms = [(1, _multiply(lowering, matrices[parent])), (-1, _multiply(matrices[parent], lowering))]
        terms.extend((-value, matrices[descendant]) for descendant, value in column.items() if descendant != child)
        matrices.append(_combine([(Fraction(1, column[child]), _combine(terms))]))
    return matrices


class SU5BreakingTests(unittest.TestCase):
    def test_adjoint_vev_in_fundamental_matrix_basis(self):
        report = break_model(_read('su5_adjoint.json'), _read('su5_sm_vev.json'), max_components=6000)
        self.assertEqual(report['status'], 'complete')
        residual = report['residual_symmetry']['continuous']
        self.assertEqual((residual['gauge_dimension'], residual['broken_gauge_dimension']), (12, 12))

        # Verify the specified VEV independently in the conventional matrix basis.
        adjoint = _adjoint_matrices()
        vev, = report['vevs']
        background = _combine((decode_exact(row['coefficient']), adjoint[row['indices'][0]])
                              for row in vev['components'])
        self.assertEqual(background, {(i, i): value for i, value in enumerate((2, 2, 2, -3, -3))})

        basis = compact_gauge_basis('A', 4)
        fundamental = lie_representation('A', 4, [1, 0, 0, 0])
        actions = {name: {(i, j): value for i, row in enumerate(matrix) for j, value in enumerate(row) if value}
                   for name, matrix in basis.actions(fundamental).items()}
        for generator in residual['generators']:
            matrix = _combine((decode_exact(row['coefficient']), actions[row['generator']])
                              for row in generator['coefficients'])
            # Together with dimension 12 this identifies the traceless 3+2 block centralizer.
            self.assertTrue(matrix)
            self.assertTrue(all((i < 3) == (j < 3) for i, j in matrix))

        center, = residual['center']
        standard_y = _combine((-decode_exact(row['coefficient']) / 2, actions[row['generator']])
                              for row in center['coefficients'])
        imaginary = Cyclotomic.root(4, 1)
        self.assertEqual(standard_y, {(i, i): imaginary * (Fraction(-1, 3) if i < 3 else Fraction(1, 2))
                                      for i in range(5)})
        charges = residual['component_center_charges']['Sigma'][center['id']]
        self.assertEqual(Counter(-decode_exact(row['charge']) / 2 for row in charges),
                         {0: 12, Fraction(5, 6): 6, Fraction(-5, 6): 6})

        shifted = report['broken_lagrangian']
        self.assertEqual(Counter(len(row['factors']) for row in shifted['local_terms']), {2: 1, 3: 1, 4: 2})
        kinetic, = shifted['matter_kinetic']
        self.assertEqual({row['generator'] for row in kinetic['background']},
                         {f'{kind}{index}' for kind in 'RI' for index in (1, 4, 5, 7, 8, 9)})


if __name__ == '__main__':
    unittest.main()
