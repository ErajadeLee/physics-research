# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Boundary tests for model-bound generator maps and the three public clients."""
from copy import deepcopy
from fractions import Fraction
from itertools import product
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch
import io
import json
import sys
import unittest

from physics_core import (Model, CyclicEmbedding, ResourceLimit, cyclic_order, cyclic_subgroups,
                          restrict_cyclic, read_model_document, rename_fields)
from model_analysis import AnalysisSession, export_cyclic_embedding
from quantum_analysis import match_discrete


ROOT = Path(__file__).resolve().parents[1]
EX = ROOT/"model_analysis"/"examples"


def run_cli(main, args):
    with patch.object(sys, "argv", ["cli", *map(str, args)]), patch("sys.stdout", new_callable=io.StringIO) as out:
        if main() != 0:
            raise AssertionError(args)
        return json.loads(out.getvalue())


def cyclic_model(*orders):
    keys = "ABCD"
    return Model({"groups": [{"id": k, "kind": "cyclic", "order": n, "role": "global"}
                             for k, n in zip(keys, orders)],
                  "fields": [{"id": "psi", "spin": "weyl",
                              "reps": {k: 1 for k in keys[:len(orders)]}}]})


class GeneratorTests(unittest.TestCase):
    def test_all_subgroups_against_brute_force(self):
        for orders in ((2, 4), (4, 6), (5, 7), (2, 3, 2), (2, 2, 2), (1,)):
            def orbit(g):
                h = cyclic_order(orders, g)
                return frozenset(tuple((a*b) % n for a, n in zip(g, orders)) for b in range(h))
            actual = list(cyclic_subgroups(orders))
            expected = {orbit(g) for g in product(*(range(n) for n in orders)) if any(g)}
            self.assertEqual(len(actual), len(expected))
            self.assertEqual({orbit(g) for g, _ in actual}, expected)
            for g, d in actual:
                self.assertEqual(len(orbit(g)), d)
        with self.assertRaises(ResourceLimit):
            list(cyclic_subgroups([5, 13], max_elements=64))

    def test_exact_mixed_charge_pullback(self):
        orders = [4, 6, 10]
        character = [-3, 4, 8]
        for g in product(*(range(n) for n in orders)):
            h = cyclic_order(orders, g)
            restricted = restrict_cyclic(orders, g, character)
            angle = sum(Fraction(q*i, n) for q, i, n in zip(character, g, orders))
            self.assertEqual(angle % 1, Fraction(restricted, h))
        for inputs in [([4, 2], [1], [1]), ([False], [1], [2]), ([2], [True], [1]), ([3], [2], [1.5])]:
            with self.assertRaises(ValueError):
                restrict_cyclic(*inputs)

    def test_map_identity_and_replay(self):
        source, target = cyclic_model(4, 6), cyclic_model(6)
        inp = {"ir_factor": "A", "uv_generator": {"A": 2, "B": 2}}
        m = CyclicEmbedding.from_document(source, target, inp)
        inp["uv_generator"].clear()
        self.assertEqual(m.uv_generator, {"A": 2, "B": 2})
        self.assertEqual(m.charge({"A": 1, "B": {"phase_turns": "1/6"}}), 5)
        self.assertEqual(CyclicEmbedding.from_document(source, target, m.to_report()), m)
        self.assertIs(CyclicEmbedding.from_document(source, target, m), m)
        with self.assertRaises(ValueError):
            m.charge({"A": 2})
        for attr in ("embedding_id", "uv_model_id", "ir_model_id", "order", "schema"):
            bad = m.to_report()
            bad[attr] = 42
            with self.assertRaises(ValueError):
                CyclicEmbedding.from_document(source, target, bad)
        bad = m.to_report()
        bad["uv_generator"]["B"] = 4   # also order 6, but different orientation
        with self.assertRaises(ValueError):
            CyclicEmbedding.from_document(source, target, bad)

    def test_reject_unknown_or_noninjective_map(self):
        uv, ir = cyclic_model(4, 6), cyclic_model(3)
        for bad in ({"A": 1}, {"B": 6}, {"B": True}, {"X": 2}, {}, {"A": 0}):
            with self.assertRaises(ValueError):
                CyclicEmbedding(uv, ir, {"ir_factor": "A", "uv_generator": bad})


class CrossModuleTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.uv = Model.from_file(EX/"chain_cyclic_uv.json")
        cls.ir = Model.from_file(EX/"chain_cyclic_ir.json")
        cls.chain = AnalysisSession(cls.uv).chains(cls.ir)

    def test_replay_nonzero_matching(self):
        image = export_cyclic_embedding(self.chain, "H")
        self.assertEqual(image.uv_generator, {"A": 2})
        report = match_discrete(self.uv, self.ir, image.to_report())
        self.assertEqual(report["embedding_id"], image.embedding_id)
        self.assertEqual(report["status"], "matched")
        self.assertEqual([c["uv_phase_turns"] for c in report["checks"]], ["1/9", "2/3"])
        self.assertTrue(all(c["difference_turns"] == "0" for c in report["checks"]))
        with self.assertRaises(ValueError):
            match_discrete(self.uv, rename_fields(self.ir, {"P": "renamed"}), image)

    def test_reject_incomplete_or_ambiguous_endpoint(self):
        for change in ("altered_id", "missing_path", "missing_vevs", "charged_background", "wrong_subgroup",
                       "unverified_map", "bad_homomorphism", "ambiguous", "partial"):
            r = deepcopy(self.chain)
            solution = r["solutions"][0]
            node = solution["nodes"][-1]
            if change == "altered_id":
                r["uv_model_id"] = "bad"
            if change == "missing_path":
                solution["chains"] = []
            if change == "missing_vevs":
                node.pop("vevs")
            if change == "charged_background":
                node["vevs"][0]["field"] = "P"
            if change == "wrong_subgroup":
                node["residual_symmetry"]["discrete"]["embedding"]["elements"][-1] = [5]
            if change == "unverified_map":
                solution["finite_embedding"]["verified"] = False
            if change == "bad_homomorphism":
                solution["finite_embedding"]["element_images"][1] = [1]
            if change == "ambiguous":
                r["solutions"].append(dict(solution, id="S1"))
                self.assertEqual(export_cyclic_embedding(r, "H", solution_id="S1").order, 3)
            if change == "partial":
                r["status"] = "partial"
            with self.subTest(change=change), self.assertRaises(ValueError):
                export_cyclic_embedding(r, "H")

    def test_independent_cli_exchange(self):
        from model_analysis.__main__ import main as ma
        from quantum_analysis.__main__ import main as qa
        with TemporaryDirectory() as tmp:
            uv, ir = EX/"chain_cyclic_uv.json", EX/"chain_cyclic_ir.json"
            structural = run_cli(ma, ["chains", "--uv-model", uv, "--ir-model", ir,
                                      "--export-cyclic", "H", "--output-dir", tmp])
            result = run_cli(qa, ["match", "--model", uv, "--ir-model", ir, "--embedding",
                                  structural["embedding_json"], "--output-dir", tmp])
            checked = read_model_document(result["report_json"])
            self.assertEqual(structural["embedding_id"], checked["embedding_id"])
            self.assertEqual(checked["status"], "matched")

    def test_multistrata_domain_and_cli(self):
        from model_analysis.__main__ import main
        with TemporaryDirectory() as tmp:
            data = run_cli(main, ["multistrata", "--model", EX/"strata_triplet_model.json",
                                  "--multistrata-config", EX/"multistrata_inconsistent.json", "--output-dir", tmp])
            self.assertEqual(data["domain_status"], "empty")
            self.assertEqual(data["witnessed_dimensions"], [])
            self.assertIn("Proven empty", Path(data["report_markdown"]).read_text("utf8"))


if __name__ == "__main__":
    unittest.main()
