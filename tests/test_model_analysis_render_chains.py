# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Bounded display and safe rendering of exact chain witnesses."""
from copy import deepcopy
from pathlib import Path
import tempfile
import unittest

from model_analysis.render_chains import write_chains_markdown


def fixture():
    def node(index, vevs):
        return {'id':f'N{index}', 'continuous_dimension':3-index, 'gauge_dimension':3-index,
                'finite_order':1, 'vevs':vevs, 'active_vev_blocks':[], 'stationarity':'not_tested',
                'residual_symmetry':{'continuous':{'algebra':{'regular_classification':{'status':'complete','label':'su(2)'}}}}}
    vev = {'field':'S','flavour':0,'amplitude':'v','components':[
        {'indices':[0],'coefficient':{'root_of_unity':[4,1]}}, {'indices':[1],'coefficient':'1/2'}]}
    return {'task':'chains','version':'test','status':'found','uv_model':{'name':'UV<script>|`bad`','groups':[],'fields':[]},
            'ir_model':{'name':'IR','groups':[],'fields':[]},'scope':{'endpoint':'Matter representations only.'},
            'solutions':[{'id':'S0','nodes':[node(0,[]),node(1,[vev]),node(2,[vev])],
                'edges':[{'from':'N0','to':'N1'},{'from':'N1','to':'N2'}],
                'chains':[['N0','N1','N2']], 'coverage':{'all_vev_subsets_enumerated':True},
                'endpoint_match':{'status':'matched','missing':[],'excess':[],
                                  'decoupling':{'status':'assumed'},'declared_omitted_inventory':[]}}],
            'search_coverage':{'candidate_pairs_tested':1,'exhaustive_over_all_embeddings_or_vevs':False}}


class ChainRenderingTests(unittest.TestCase):
    def test_exact_coefficients_safe_names_and_chain_graph(self):
        report = fixture()
        before = deepcopy(report)
        with tempfile.TemporaryDirectory() as directory:
            path = write_chains_markdown(report,Path(directory)/'chains.md')
            output = path.read_text(encoding='utf-8')
        self.assertIn(r'ζ\_4',output)
        self.assertIn('1/2',output)
        self.assertIn('flowchart TD',output)
        self.assertIn('n0 --> n1',output)
        self.assertNotIn('<script>',output)
        self.assertIn('&lt;script&gt;',output)
        self.assertIn('These omissions are input assumptions',output)
        self.assertEqual(report,before)

    def test_display_caps_and_unresolved_dynamics_are_explicit(self):
        with tempfile.TemporaryDirectory() as directory:
            path = write_chains_markdown(fixture(),Path(directory)/'chains.md',max_graph_nodes=2,max_vev_components=1)
            output = path.read_text(encoding='utf-8')
        self.assertNotIn('```mermaid',output)
        self.assertIn('exceed the display limit',output)
        self.assertIn('No stationarity or local curvature checks were requested',output)
        self.assertIn('See the JSON file for the full directions',output)

    def test_inconclusive_never_reads_as_no_go(self):
        report = fixture()
        report.update(status='inconclusive',solutions=[],candidates=[{'id':'E0','status':'no_fixed_direction'}])
        with tempfile.TemporaryDirectory() as directory:
            output = write_chains_markdown(report,Path(directory)/'chains.md').read_text(encoding='utf-8')
        self.assertIn('The lack of a certificate does not rule out a symmetry-breaking chain',output)


if __name__ == '__main__':
    unittest.main()
