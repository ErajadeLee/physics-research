# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Public task boundary for the standalone model analysis package."""

MODEL_TASKS = ("group", "finite", "tensors", "analyze", "lagrangian", "break",
               "spectrum", "chains", "anomalies", "symmetries", "flavour", "strata", "equivalence", "cp", "multistrata", "search-cp", "search-equivalence",
               "parameter-count", "spurions", "protection", "classify-cp", "vacuum-stability", "export-rge", "inert-vacuum", "component-vacuum")
UTILITIES = ("scope", "backend", "uvbuilder-interface")


def analysis_scope():
    """Return fresh data so callers cannot enable a task by editing a report."""
    return {
        "mode": "model_analysis_only",
        "phenomenology_enabled": False,
        "external_task_fallback": False,
        "model_tasks": list(MODEL_TASKS),
        "utilities": list(UTILITIES),
    }
