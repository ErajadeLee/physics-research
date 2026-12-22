# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Versioned, immutable model snapshots shared by classical and quantum analyses."""
from __future__ import annotations

from dataclasses import dataclass, field
import hashlib
import json
from pathlib import Path

from .schema import MODEL_METADATA, check_keys, rational, validate_model


def legacy_fields(document, *, task="analyze"):
    """Translate the existing field table without changing its quantum numbers."""
    check_keys(document, MODEL_METADATA | {"schema", "fields", "include_sm", "symmetries",
                                          "spacetime", "interactions"},
               f"Legacy field-table input for {task}")
    if "schema" in document and (type(document["schema"]) is not int or document["schema"] != 1):
        raise ValueError("Legacy field tables without explicit group factors require model schema 1.")
    if not isinstance(document.get("fields"), list):
        raise ValueError("A legacy model needs a fields list.")
    fields = list(document["fields"])
    include_sm = document.get("include_sm", False)
    if type(include_sm) is not bool:
        raise ValueError("include_sm must be true or false.")
    field_keys = {"id", "spin", "su2", "y", "color", "z2", "reality", "flavours", "flavors",
                  "chirality", "canonical_dimension", "metadata"}
    for index, field in enumerate(fields):
        check_keys(field, field_keys, f"Legacy field {index}")
    if include_sm:
        source = Path(__file__).resolve().parent / "data" / "StandardModel.json"
        standard_fields = json.loads(source.read_text(encoding="utf-8"))["fields"]
        fields = [{key: value for key, value in field.items() if key in field_keys}
                  for field in standard_fields] + fields
    colors = {1: [0, 0], 3: [1, 0], -3: [0, 1], 8: [1, 1]}
    gauge_groups = {
        "SU(3)_c": {"id": "color", "kind": "lie", "family": "A", "rank": 2},
        "SU(2)_L": {"id": "weak", "kind": "lie", "family": "A", "rank": 1},
        "U(1)_Y": {"id": "Y", "kind": "u1"},
    }
    symmetries = document.get("symmetries", {})
    check_keys(symmetries, {"gauge", "discrete"}, "Legacy symmetries")
    gauge = symmetries.get("gauge", list(gauge_groups))
    if not isinstance(gauge, list) or any(not isinstance(name, str) or name not in gauge_groups for name in gauge):
        raise ValueError("Legacy gauge factors must be chosen from SU(3)_c, SU(2)_L and U(1)_Y. Use schema 2 for other groups.")
    if len(gauge) != len(set(gauge)):
        raise ValueError("Legacy gauge factors must be unique.")
    groups = [specification for name, specification in gauge_groups.items() if name in gauge]
    discrete = symmetries.get("discrete", ["Z2"] if any(field.get("z2", 0) for field in fields) else [])
    if discrete not in ([], ["Z2"]):
        raise ValueError("Legacy discrete factors must be [] or ['Z2']. Use schema 2 for other groups.")
    has_z2 = "Z2" in discrete
    if has_z2:
        groups.append({"id": "Z2", "kind": "cyclic", "order": 2})
    converted = []
    for field in fields:
        name = field.get("id")
        color = field.get("color", 1)
        if type(color) is not int or color not in colors:
            raise ValueError("Use explicit Dynkin labels for this color representation.")
        weak = field.get("su2")
        if weak is not None and (type(weak) is not int or weak < 1):
            raise ValueError(f"Legacy field {name!r} needs a positive integer SU(2) dimension.")
        if ("SU(2)_L" in gauge and weak is None) or ("U(1)_Y" in gauge and "y" not in field):
            raise ValueError(f"Legacy field {name!r} needs su2 and y values for its declared gauge factors.")
        weak = 1 if weak is None else weak
        charge = rational(field.get("y", 0), f"Legacy field {name!r} hypercharge")
        parity = field.get("z2", 0)
        if type(parity) is not int or parity not in (0, 1):
            raise ValueError(f"Legacy field {name!r} needs an integer Z2 parity, 0 or 1.")
        outside = [factor for factor, nontrivial in (("SU(3)_c", color != 1),
                                                   ("SU(2)_L", weak != 1), ("U(1)_Y", charge != 0))
                   if nontrivial and factor not in gauge]
        if parity and not has_z2:
            outside.append("Z2")
        if outside:
            raise ValueError(f"Legacy field {name!r} carries charges under undeclared factors: {', '.join(outside)}.")
        representations = {}
        if "SU(3)_c" in gauge:
            representations["color"] = colors[color]
        if "SU(2)_L" in gauge:
            representations["weak"] = [weak - 1]
        if "U(1)_Y" in gauge:
            representations["Y"] = str(charge)
        if has_z2:
            representations["Z2"] = parity
        converted.append(dict(
            {key: value for key, value in field.items() if key not in {"color", "su2", "y", "z2"}},
            representations=representations,
        ))
    shared_keys = MODEL_METADATA | {"spacetime", "interactions"}
    result = {key: value for key, value in document.items() if key in shared_keys}
    result.setdefault("name", "Field model")
    return dict(result, schema=2, groups=groups, fields=converted)


def normalize_model(document, *, task="analyze"):
    """Validate the portable task input, converting a legacy field table if needed."""
    if isinstance(document, Model):
        if task not in ("analyze", "lagrangian"):
            raise ValueError(f"Unknown model validation task {task!r}.")
        return document.to_document()
    if not isinstance(document, dict):
        raise ValueError("The model specification must be an object.")
    if "groups" not in document:
        document = legacy_fields(document, task=task)
    return validate_model(document, task=task)


def read_model_document(path):
    """Read JSON without silently replacing duplicated object keys."""
    def unique_keys(pairs):
        result = {}
        for key, value in pairs:
            if key in result:
                raise ValueError(f"Duplicate JSON input key {key!r}.")
            result[key] = value
        return result

    return json.loads(Path(path).read_text(encoding="utf-8-sig"), object_pairs_hook=unique_keys)


def _json(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"), ensure_ascii=False, allow_nan=False)


def source_digest(document):
    """Legacy SHA-256 of sorted compact UTF-8 input JSON, before normalization."""
    if isinstance(document, Model):
        document.assert_current()
        return document.source_model_sha256
    return hashlib.sha256(json.dumps(document, sort_keys=True, separators=(",", ":"),
                                     allow_nan=False).encode()).hexdigest()


def _catalogs(document):
    return tuple((g["id"], g["data_file"], hashlib.sha256(Path(g["data_file"]).read_bytes()).hexdigest())
                 for g in document["groups"] if g.get("data_file") is not None)


@dataclass(frozen=True, slots=True, init=False)
class Model:
    """Validated field definition. Arrays retain their order, maps do not.

    The ID binds a schema-2 record and any external finite-group data. It
    does not identify physically equivalent theories in different bases.
    """
    model_id: str
    source_model_sha256: str
    _source: str = field(repr=False)
    _normalized: str = field(repr=False)
    _files: tuple = field(repr=False)

    def __init__(self, document):
        if not isinstance(document, dict):
            raise ValueError("Model requires a field-table JSON object.")
        normalized = normalize_model(document)
        files = _catalogs(normalized)
        fingerprint = {"schema": "physics_core.model.v1", "model": normalized,
                       "external_catalogs": [[key, digest] for key, _, digest in files]}
        object.__setattr__(self, "_source", _json(document))
        object.__setattr__(self, "_normalized", _json(normalized))
        object.__setattr__(self, "_files", files)
        object.__setattr__(self, "source_model_sha256", source_digest(document))
        object.__setattr__(self, "model_id", source_digest(fingerprint))

    @classmethod
    def from_document(cls, document):
        if isinstance(document, cls):
            document.assert_current()
            return document
        return cls(document)

    @classmethod
    def from_file(cls, path):
        return cls.from_document(read_model_document(Path(path)))

    @classmethod
    def from_report(cls, report):
        """Accept a report with an unambiguous, verified input model only."""
        if not isinstance(report, dict) or not isinstance(report.get("structured_input"), dict):
            raise ValueError("Expected a report with a structured_input field table.")
        model = cls.from_document(report["structured_input"])
        if model.model_id != report.get("model_id"):
            raise ValueError("Report model_id is missing or does not match structured_input.")
        return model

    def assert_current(self):
        for key, path, previous in self._files:
            if hashlib.sha256(Path(path).read_bytes()).hexdigest() != previous:
                raise ValueError(f"Finite-group data changed for {key}. Create a new Model before continuing.")

    def source_document(self):
        self.assert_current()
        return json.loads(self._source)

    def to_document(self):
        self.assert_current()
        return json.loads(self._normalized)

    def to_report(self):
        from . import __version__
        return {"task": "model", "version": __version__, "status": "complete",
                "model_id": self.model_id, "source_model_sha256": self.source_model_sha256,
                "structured_input": self.to_document(),
                "catalog_sha256": {key: digest for key, _, digest in self._files}}
