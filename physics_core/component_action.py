# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Shared identity of real canonical scalar and left-Weyl component data."""
from .model import Model, source_digest


def component_action_id(model_id, family_id, components):
    return source_digest(dict(schema="physics-core/components/1", model_id=model_id,
                              family_id=family_id, components=components))


def read_component_action(report):
    if (not isinstance(report, dict) or report.get("status") != "complete"
            or report.get("task") != "export-rge" or not isinstance(report.get("components"), dict)):
        raise ValueError("Expected a complete exported component action.")
    snapshot = Model.from_report(report)
    family = report.get("family_id")
    if not isinstance(family, str) or not family:
        raise ValueError("Missing parameter family ID.")
    if report.get("action_id") != component_action_id(snapshot.model_id, family, report["components"]):
        raise ValueError("The action_id disagrees with the model, coordinates or component tensors.")
    return snapshot, report["components"]
