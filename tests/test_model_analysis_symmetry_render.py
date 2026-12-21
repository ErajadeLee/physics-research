"""Test exact anomaly and selection-rule evidence in human-readable reports."""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from model_analysis.anomalies import analyze_anomalies
from model_analysis.render_symmetries import write_symmetry_markdown


class SymmetryRenderTests(unittest.TestCase):
    def render(self, data):
        saved = deepcopy(data)
        with TemporaryDirectory() as directory:
            path = Path(directory)/'nested'/'summary.md'
            self.assertEqual(write_symmetry_markdown(data, path), path.resolve())
            result = path.read_text(encoding='utf-8')
        self.assertEqual(data, saved)
        return result

    def test_local_and_witten_anomalies_and_escaping(self):
        report = analyze_anomalies({'groups': [{'id': 'W', 'kind': 'lie', 'family': 'A', 'rank': 1},
                                               {'id': 'X', 'kind': 'u1'}],
                                    'fields': [{'id': 'D', 'spin': 'weyl', 'representations': {'W': [1], 'X': '1/3'}}]})
        report['structured_input'] = {'name': 'A<script>|B\n# Title'}
        result = self.render(report)
        self.assertIn('局域规范与引力混合反常', result)
        self.assertIn('Witten 奇偶检验', result)
        self.assertIn('D=1/6', result)
        self.assertIn('D=2/27', result)
        self.assertIn(r'SU2\_Witten | W | 1', result)
        self.assertNotIn('<script>', result)
        self.assertIn(r'A&lt;script&gt;\|B \# Title', result)

    def test_display_coset_order_charges_and_incomplete_minimum_layer(self):
        witness = {'type': 'finite', 'charges': {'S': 1}, 'denominator': 4, 'target_charge': 2}
        report = {'task': 'symmetries', 'status': 'complete', 'field_order': ['S'],
                  'action': {'additional': {'continuous': [], 'finite': [
                      {'order': 2, 'charges': [1], 'denominator': 4}]}},
                  'protection': [{'id': 'T', 'factors': ['S','S'], 'status': 'minimal_found', 'minimum_size': 1,
                                  'trial_limit_reached': True, 'solutions': [{'set_to_zero': ['m2'], 'witness': witness}]}],
                  'naturalness': [{'id': 'm2', 'status': 'enhanced', 'witness': witness, 'vacuum_witness': None}]}
        result = self.render(report)
        self.assertIn('额外 | Z2 | 4 | S=1', result)
        self.assertIn('目标电荷 2（模 4）', result)
        self.assertIn('达到尝试次数上限', result)
        self.assertIn('对称性增强', result)
        self.assertIn('未找到证据不能推出振幅非零', result)

    def test_partial_report_does_not_imply_trivial_group(self):
        report = {'task': 'symmetries', 'status': 'partial', 'diagnostics': ['cutoff | <error>']}
        result = self.render(report)
        self.assertIn('未完整检查', result)
        self.assertIn(r'cutoff \| &lt;error&gt;', result)
        self.assertNotIn('平凡群', result)

    def test_global_current_anomaly_and_zero_invariants_are_separate(self):
        from model_analysis.symmetries import analyze_symmetries
        report = analyze_symmetries({'include_sm': True, 'fields': []},
                                    {'targets': [{'id': 'QQ', 'factors': ['Q', 'Q']}], 'probe': []})
        result = self.render(report)
        self.assertIn('规范混合', result)
        self.assertIn('引力混合', result)
        self.assertIn('没有无导数不变量', result)
        self.assertIn('原有对称性已禁止', result)
        self.assertIn('检查结果为 **已检项通过**', result)


if __name__ == '__main__':
    unittest.main()
