# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Cross-package invariants for the first shared-core release."""
import hashlib
import importlib
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import physics_core as pc
from physics_core.finite import CATALOG_SHA256
from model_analysis import anomalies
from model_analysis.analysis import analyze
from model_analysis.symmetries import analyze_symmetries
from quantum_analysis import analyze_anomalies


def sm():
    return {"include_sm": True, "fields": []}


TARGET = {"targets": [{"id": "six_quark", "factors": ["uc", "dc", "dc"] * 2}]}


class CoreIdentityTests(unittest.TestCase):
    def test_bundled_sm_is_a_standalone_field_table(self):
        table = pc.Model.from_file(Path(pc.__file__).parent / "data" / "StandardModel.json")
        source = table.source_document()
        self.assertEqual([field["id"] for field in source["fields"]], ["Phi", "L", "ec", "Q", "uc", "dc"])
        self.assertNotIn("interactions", source)
        self.assertEqual(table.to_document()["fields"], pc.Model(sm()).to_document()["fields"])

    def test_legacy_and_schema2_share_id_but_keep_distinct_input_hashes(self):
        raw = dict(sm(), name="标准模型")
        model = pc.Model(raw)
        converted = pc.Model(model.to_document())
        self.assertNotEqual(model.source_model_sha256, converted.source_model_sha256)
        self.assertEqual(model.model_id, converted.model_id)
        self.assertIs(model, pc.Model.from_document(model))
        self.assertEqual(model.source_model_sha256, hashlib.sha256(
            json.dumps(raw, sort_keys=True, separators=(",", ":")).encode()).hexdigest())
        self.assertEqual(pc.Model(dict(reversed(list(raw.items())))).model_id, model.model_id)
        self.assertEqual(pc.normalize_model(model), model.to_document())

    def test_snapshot_defensively_copies_input_and_output(self):
        source = sm()
        m = pc.Model(source)
        source["fields"].append({})
        m.source_document()["fields"].append({})
        m.to_document()["fields"].clear()
        self.assertEqual(m.source_document(), sm())
        self.assertEqual(len(m.to_document()["fields"]), 6)
        with self.assertRaises(AttributeError):
            m.model_id = "other"

    def test_reject_mismatched_and_missing_ids(self):
        m = pc.Model(sm())
        self.assertEqual(pc.Model.from_report(m.to_report()).model_id, m.model_id)
        report = m.to_report()
        report["structured_input"]["fields"][0]["flavours"] = 2
        with self.assertRaisesRegex(ValueError, "model_id"):
            pc.Model.from_report(report)
        report.pop("model_id")
        with self.assertRaisesRegex(ValueError, "model_id"):
            pc.Model.from_report(report)
        with self.assertRaisesRegex(ValueError, "structured_input"):
            pc.Model.from_report({"model_id": m.model_id})

    def test_order_changes_model_identity(self):
        m = pc.Model(sm())
        changed = m.to_document()
        changed["fields"].reverse()
        self.assertNotEqual(pc.Model(changed).model_id, m.model_id)

    def test_unicode_bom_and_duplicate_json_keys(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "model.json"
            path.write_text(json.dumps(sm()), encoding="utf-8-sig")
            self.assertEqual(pc.Model.from_file(path).model_id, pc.Model(sm()).model_id)
            path.write_text('{"fields": [], "fields": []}', encoding="utf-8")
            with self.assertRaisesRegex(ValueError, "Duplicate JSON"):
                pc.Model.from_file(path)

    def test_bundled_catalog_is_the_default(self):
        source = Path(pc.__file__).parent / "data" / "BundledFiniteGroups.json"
        self.assertEqual(hashlib.sha256(source.read_bytes()).hexdigest(), CATALOG_SHA256)
        with patch.dict(os.environ):
            os.environ.pop("PHYSICS_FINITE_GROUPS", None)
            catalog = pc.finite_group_catalog()
            self.assertEqual(len(catalog), 312)
            self.assertEqual(pc.finite_group(12, 3).dimensions, (1, 1, 1, 3))
            os.environ["PHYSICS_FINITE_GROUPS"] = ""
            self.assertEqual(pc.finite_group_catalog(), catalog)

    def test_reference_override_is_verified_and_never_silently_ignored(self):
        with TemporaryDirectory() as directory, patch.dict(os.environ):
            os.environ.pop("PHYSICS_FINITE_GROUPS", None)
            original = pc.finite_group(12, 3)
            path = Path(directory) / "groups.json"
            os.environ["PHYSICS_FINITE_GROUPS"] = str(path)
            with self.assertRaisesRegex(ValueError, "Cannot access"):
                pc.finite_group_catalog()
            source = Path(pc.__file__).parent / "data" / "BundledFiniteGroups.json"
            path.write_bytes(source.read_bytes())
            self.assertEqual(pc.finite_group(12, 3).dimensions, original.dimensions)
            path.write_bytes(b"{}")
            with self.assertRaisesRegex(ValueError, "SHA-256 mismatch"):
                pc.finite_group(12, 3)
            os.environ.pop("PHYSICS_FINITE_GROUPS")
            self.assertEqual(pc.finite_group(12, 3).dimensions, original.dimensions)

    @patch.dict(os.environ, {"PHYSICS_FINITE_GROUPS": "unavailable-reference.json"})
    def test_catalog_change_reloads_custom_group_and_invalidates_snapshot(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "catalog.json"
            # The two characters of C2 and its power maps are elementary.
            data = {"Order": 2, "ID": 1, "Name": "C2", "Abelian": True, "Matrices": [],
                    "Characters": [2, 1, [1, 1], [1, 2], 2, [[1, 1], [1, -1]],
                                   [1, 2], [1, 1], [[1, 2], [1, 1]] * 2, [], []]}
            catalog = {"Format": "UVBuilderFiniteGroupBundle-v1", "Groups": [data]}
            path.write_text(json.dumps(catalog), encoding="utf-8")
            raw = {"groups": [{"id": "C2", "kind": "finite", "order": 2,
                               "catalog_id": 1, "data_file": str(path)}],
                   "fields": [{"id": "T", "spin": "scalar", "reality": "real",
                               "representations": {"C2": 2}}]}
            old = pc.Model(raw)
            report = old.to_report()
            self.assertEqual(report["catalog_sha256"]["C2"], hashlib.sha256(path.read_bytes()).hexdigest())
            data["Name"] = "custom C2"
            path.write_text(json.dumps(catalog), encoding="utf-8")
            self.assertEqual(pc.finite_group(2, 1, str(path)).record["Name"], "custom C2")
            with self.assertRaisesRegex(ValueError, "data changed"):
                old.to_document()
            with self.assertRaisesRegex(ValueError, "model_id"):
                pc.Model.from_report(report)
            self.assertNotEqual(pc.Model(raw).model_id, old.model_id)

    def test_compatibility_aliases_share_types_and_caches(self):
        for name in ("native", "lie", "finite", "schema", "tensors", "generators", "interactions",
                     "operator_basis", "discrete_stabilizer", "rephasing_lattice"):
            with self.subTest(name=name):
                self.assertIs(importlib.import_module("model_analysis." + name),
                              importlib.import_module("physics_core." + name))


class ProviderBoundaryTests(unittest.TestCase):
    def test_same_model_across_packages_and_reports(self):
        model = pc.Model(sm())
        classical = analyze(model)
        direct = analyze_anomalies(model)
        forwarded = analyze_anomalies(pc.Model.from_report(classical))
        self.assertEqual({r["model_id"] for r in (classical, direct, forwarded)}, {model.model_id})
        self.assertEqual(direct["checks"], forwarded["checks"])
        self.assertEqual(anomalies.analyze_anomalies(model), direct)

    def test_off_does_not_even_import_provider(self):
        with patch.object(anomalies, "import_module") as load:
            result = analyze_symmetries(sm(), TARGET, quantum="off")
            load.assert_not_called()
        self.assertEqual(result["status"], "complete")
        self.assertEqual(result["gauge_anomalies"]["status"], "not_requested")
        witness = result["protection"][0]["solutions"][0]["witness"]
        self.assertGreater(witness["target_charge"], 0)
        self.assertEqual(witness["mixed_anomalies"]["status"], "not_requested")

    def test_unavailable_is_distinct_from_passed(self):
        exc = ModuleNotFoundError("Missing QA", name="quantum_analysis")
        with patch.object(anomalies, "import_module", side_effect=exc):
            result = analyze_symmetries(sm(), TARGET)
            with self.assertRaisesRegex(ImportError, "quantum-analysis"):
                analyze_symmetries(sm(), TARGET, quantum="required")
            with self.assertRaisesRegex(ImportError, "quantum-analysis"):
                anomalies.analyze_anomalies(sm())
        self.assertEqual(result["gauge_anomalies"]["status"], "not_available")
        self.assertFalse(result["gauge_anomalies"]["complete"])
        witness = result["protection"][0]["solutions"][0]["witness"]
        self.assertEqual(witness["mixed_anomalies"]["status"], "not_available")

    def test_bad_install_is_not_silently_ignored(self):
        error = ModuleNotFoundError("missing dependency", name="broken_dependency")
        with patch.object(anomalies, "import_module", side_effect=error):
            with self.assertRaisesRegex(ModuleNotFoundError, "missing dependency"):
                anomalies.quantum_backend()
        with patch.object(anomalies, "import_module", return_value=object()):
            with self.assertRaisesRegex(ImportError, "interface"):
                anomalies.quantum_backend()
        with self.assertRaises(ValueError):
            anomalies.quantum_backend("false")

    def test_auto_and_required_both_use_the_provider(self):
        model = pc.Model(sm())
        first = analyze_symmetries(model, TARGET)
        second = analyze_symmetries(model, TARGET, quantum="required")
        self.assertEqual(first["gauge_anomalies"]["status"], "passed")
        self.assertEqual(first["protection"], second["protection"])
        self.assertEqual(first["model_id"], first["gauge_anomalies"]["model_id"])


if __name__ == "__main__":
    unittest.main()
