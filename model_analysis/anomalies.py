# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Legacy anomaly API. Actual calculations live in the optional quantum-analysis package."""

from importlib import import_module


def quantum_backend(mode="auto"):
    """Return a compatible provider or an explicit absence for classical use.

    Do not mask broken installs, missing transitive dependencies or computation errors.
    """
    if mode not in ("auto", "off", "required"):
        raise ValueError("quantum must be auto, off or required.")
    if mode == "off":
        return None
    try:
        provider = import_module("quantum_analysis.anomalies")
    except ModuleNotFoundError as error:
        if error.name != "quantum_analysis":
            raise
        if mode == "auto":
            return None
        raise ImportError("This operation needs quantum-analysis==0.7.0. "
                          "Install the Quantum Analysis wheel with physics-core==0.7.0.") from error
    if getattr(provider, "__version__", None) != "0.7.0":
        raise ImportError("Model Analysis 0.19.0 requires the quantum-analysis==0.7.0 interface.")
    return provider


def unchecked(mode):
    if mode == "off":
        return {"status": "not_requested", "complete": False, "checks": [],
                "diagnostics": ["Quantum checks were explicitly disabled."]}
    return {"status": "not_available", "complete": False, "checks": [],
            "diagnostics": ["Quantum Analysis is not installed. Only classical selection rules were tested."]}


def analyze_anomalies(document, *, max_weights=20000):
    return quantum_backend("required").analyze_anomalies(document, max_weights=max_weights)


def mixed_rephasing_anomalies(model, charges, *, max_weights=20000):
    return quantum_backend("required").mixed_rephasing_anomalies(model, charges, max_weights=max_weights)
