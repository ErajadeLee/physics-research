# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Identity and transport of ordered polynomial constraints in a named real basis."""
from .model import source_digest
from .schema import check_keys

_FIELDS = ("model_id", "family_id", "real_symbols", "relations")


def validate_relation_id(config):
    """Bind input expressions to the exact coordinates/model, not just the ideal.

    This is a consistency check. It neither authenticates the sender nor checks
    the physics of a separately supplied vector field.
    """
    if not isinstance(config, dict):
        raise ValueError("Expected a parameter relation record.")
    for key in ("model_id", "family_id"):
        v = config.get(key)
        if v is not None and (not isinstance(v, str) or not v.strip()):
            raise ValueError(f"{key} must be a non-empty string.")
    names, rels = config.get("real_symbols"), config.get("relations")
    if (not isinstance(names, list) or not names or
            any(not isinstance(n, str) or not n.strip() for n in names) or len(names) != len(set(names))):
        raise ValueError("Specify distinct real_symbols.")
    if not isinstance(rels, list) or any(type(r) not in (int, str) for r in rels):
        raise ValueError("Expected a list of polynomial zero relations.")
    digest = source_digest({"schema": "parameter-relations/1",
                            **{key: config.get(key) for key in _FIELDS}})
    if "relations_id" in config and config["relations_id"] != digest:
        raise ValueError("relations_id does not match model, parameter family, coordinates or constraints.")
    return digest


def parameter_relations(config):
    """Extract a JSON record that can be validated without importing either client."""
    identity = validate_relation_id(config)
    return {"relations_id": identity, "real_symbols": list(config["real_symbols"]),
            "relations": list(config["relations"]),
            **{k: config[k] for k in ("model_id", "family_id") if config.get(k) is not None}}


def attach_relations(config, record):
    """Join two inputs without silently replacing conflicting coordinates or equations."""
    check_keys(record, set(_FIELDS) | {"relations_id"}, "Shared parameter relations")
    if "relations_id" not in record or not isinstance(config, dict):
        raise ValueError("Expected an identified relation record and a configuration object.")
    fields = parameter_relations(record)
    conflicts = [k for k in fields if k in config and source_digest(config[k]) != source_digest(fields[k])]
    if conflicts:
        raise ValueError("Conflicting parameter data: " + ", ".join(conflicts))
    result = {**config, **fields}
    validate_relation_id(result)
    return result
