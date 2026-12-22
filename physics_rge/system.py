# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Transport a generated flow without importing the classical compiler."""
from copy import deepcopy
from physics_core.model import source_digest
from physics_core.schema import check_keys

NORMALIZATION = "(4 pi)^2 d/d ln mu"


def system_id(flow):
    check_keys(flow, {"model_id", "family_id", "loop_order", "normalization", "real_symbols", "beta"}, "Generated flow")
    symbols = flow.get("real_symbols")
    if (not isinstance(symbols, list) or not symbols or
            any(not isinstance(k, str) or not k for k in symbols) or len(set(symbols)) != len(symbols)):
        raise ValueError("Generated flows require a nonempty list of distinct symbols.")
    if (type(flow.get("loop_order")) is not int or flow["loop_order"] != 1
            or flow.get("normalization") != NORMALIZATION):
        raise ValueError("This format records one-loop D=(4 pi)^2 d/d ln mu.")
    if not isinstance(flow.get("beta"), dict) or set(flow["beta"]) != set(symbols):
        raise ValueError("The generated flow does not contain exactly one beta function per coordinate.")
    return source_digest({"schema": "physics-rge/flow/1", "flow": flow})


def attach_system(options, report):
    """Accept a complete, intact generated system and disjoint task settings."""
    if not isinstance(options, dict) or not isinstance(report, dict):
        raise ValueError("Provide a task object and a generated report.")
    if report.get("status") != "complete" or report.get("task") not in ("gauge", "matter"):
        raise ValueError("Cannot evolve or test an incomplete generated system.")
    flow = report.get("flow")
    if not isinstance(flow, dict) or system_id(flow) != report.get("system_id"):
        raise ValueError("Inconsistent or missing generated system_id.")
    for key, value in flow.items():
        for supplied in (report, options):
            if key in supplied and source_digest(supplied[key]) != source_digest(value):
                raise ValueError("Conflicting system data for " + key)
    return deepcopy({**options, **flow})
