"""Physical checks of the portable field-table action compiler."""

from collections import Counter
import json
from pathlib import Path
import os
import unittest

from model_analysis.analysis import analyze
from model_analysis.finite import Cyclotomic
from model_analysis.lagrangian import compile_lagrangian
from model_analysis.tensors import decode_exact


ROOT = Path(__file__).resolve().parents[1]


def _scalar(name, *, real=False, representations=None):
    return {"id": name, "spin": "scalar", "reality": "real" if real else "complex",
            "representations": representations or {}}


class LagrangianTests(unittest.TestCase):
    def test_standard_model_field_table(self):
        report = compile_lagrangian({"include_sm": True, "fields": []})
        self.assertEqual(report["status"], "complete")
        sectors = Counter(term["kind"] for term in report["local_terms"])
        self.assertEqual(sectors, {"scalar_potential": 2, "yukawa": 27})
        self.assertEqual({item["factor"] for item in report["gauge"]["gauge_fields"]},
                         {"color", "weak", "Y"})
        self.assertEqual(len(report["matter_kinetic"]), 6)
        yukawa_pairs = Counter()
        for term in report["local_terms"]:
            self.assertTrue(term["polynomial"])
            if term["kind"] == "yukawa":
                self.assertTrue(term["add_hermitian_conjugate"])
                self.assertTrue(term["conjugate_polynomial"])
                names = sorted(name.lstrip("~") for name in term["factors"])
                yukawa_pairs[tuple(names)] += 1
            else:
                self.assertFalse(term["add_hermitian_conjugate"])
        self.assertEqual(yukawa_pairs, {("Phi", "Q", "uc"): 9,
                                         ("Phi", "Q", "dc"): 9,
                                         ("L", "Phi", "ec"): 9})

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_real_su3_adjoint_and_finite_a4_scalar(self):
        document = json.loads((ROOT / "model_analysis/examples/su3_a4.json").read_text(encoding="utf-8"))
        report = compile_lagrangian(document)
        self.assertEqual(report["status"], "complete")
        self.assertEqual(Counter(tuple(term["factors"]) for term in report["local_terms"]), {
            ("X",) * 2: 1, ("X",) * 3: 1, ("X",) * 4: 1,
            ("s",) * 2: 1, ("s",) * 3: 1, ("s",) * 4: 2,
            ("X", "X", "s", "s"): 1,
        })
        self.assertTrue(all(term["kind"] == "scalar_potential" and term["polynomial"]
                            and not term["add_hermitian_conjugate"] for term in report["local_terms"]))
        self.assertEqual([item["factor"] for item in report["gauge"]["gauge_fields"]], ["color"])
        self.assertEqual({item["prefactor"] for item in report["matter_kinetic"]}, {"1/2"})

    def test_two_abelian_connections_and_one_kinetic_mixing(self):
        report = compile_lagrangian({
            "groups": [{"id": "U", "kind": "u1"}, {"id": "V", "kind": "u1"}],
            "fields": [_scalar("phi", representations={"U": "1/2", "V": "-3"})],
        })
        self.assertEqual(report["status"], "complete")
        self.assertEqual(len(report["gauge"]["gauge_kinetic_terms"]), 2)
        mixing, = report["gauge"]["abelian_mixing"]
        self.assertEqual({mixing["left"], mixing["right"]}, {"F_U", "F_V"})
        self.assertEqual(mixing["prefactor"], "-1/2")
        kinetic, = report["matter_kinetic"]
        self.assertEqual(kinetic["field"], "phi")
        actions = {record["coupling"]: decode_exact(record["actions"]["Q"][0][0])
                   for record in kinetic["covariant_derivative"]}
        imaginary = Cyclotomic.root(4, 1)
        self.assertEqual(actions, {"g_U": imaginary / 2, "g_V": -3 * imaginary})
        self.assertEqual({int(term["operator_dimension"]) for term in report["local_terms"]}, {2, 4})

    @unittest.skipUnless(os.environ.get("PHYSICS_FINITE_GROUPS"), "requires PHYSICS_FINITE_GROUPS")
    def test_pseudoreal_finite_fermion_needs_two_flavours_for_mass(self):
        group = {"id": "Q8", "kind": "finite", "order": 8, "catalog_id": 4}
        field = {"id": "psi", "spin": "weyl", "representations": {"Q8": 5}}
        one_flavour = compile_lagrangian({"groups": [group], "fields": [field]})
        self.assertEqual(one_flavour["status"], "complete")
        self.assertEqual(one_flavour["local_terms"], [])
        two_flavours = compile_lagrangian({"groups": [group], "fields": [dict(field, flavours=2)]})
        self.assertEqual(two_flavours["status"], "complete")
        term, = two_flavours["local_terms"]
        self.assertEqual(term["kind"], "fermion_mass")
        self.assertTrue(term["add_hermitian_conjugate"])
        self.assertTrue(term["polynomial"])
        for row in term["polynomial"]:
            self.assertEqual({component[1] for component in row["components"]}, {0, 1})

    def test_limited_tensor_budget_marks_action_partial(self):
        report = compile_lagrangian({
            "groups": [{"id": "weak", "kind": "lie", "role": "global", "family": "A", "rank": 1}],
            "fields": [_scalar("H", representations={"weak": [1]})],
        }, max_rep_dimension=1)
        self.assertEqual(report["status"], "partial")
        coverage = report["coverage"]
        self.assertTrue(coverage["interaction_count"]["complete"])
        self.assertTrue(coverage["unresolved_tensors"])
        self.assertEqual([entry["field"] for entry in coverage["unresolved_matter_kinetic"]], ["H"])

    def test_unsupported_physical_inputs_are_rejected_in_both_tasks(self):
        base = {"groups": [], "fields": [_scalar("s", real=True)]}
        unsupported = [
            ("vevs", {"vevs": {"s": "v"}}),
            ("potential", {"potential": {"coefficient": "lambda"}}),
            ("kinetic_terms", {"kinetic_terms": []}),
            ("coefficient", {"interactions": [{"factors": ["s", "s"], "coefficient": "m2"}]}),
            ("tensor", {"interactions": [{"factors": ["s", "s"], "tensor": [[1]]}]}),
            ("derivatives", {"interactions": [{"factors": ["s", "s"], "derivatives": 2}]}),
        ]
        for task in (analyze, compile_lagrangian):
            for field, additions in unsupported:
                with self.subTest(task=task.__name__, input=field):
                    with self.assertRaisesRegex(ValueError, field):
                        task(dict(base, **additions))


if __name__ == "__main__":
    unittest.main()
