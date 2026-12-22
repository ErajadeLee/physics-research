# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Quantum consistency checks over the shared Physics Core model."""
__version__ = "0.7.0"

from .rg_stability import analyze_rg_stability
from .anomalies import analyze_anomalies, mixed_rephasing_anomalies, prefer_current
from .currents import analyze_currents
from .discrete import analyze_discrete
from .restrictions import analyze_joint, analyze_twisted, match_discrete

def __getattr__(name):
    if name == "analyze_radiative_vacuum":
        from .radiative_vacuum import radiative_vacuum
        return radiative_vacuum
    if name == "analyze_cw":
        from .effective_potential import analyze_cw
        return analyze_cw
    if name == "analyze_evidence":
        from .evidence import analyze_evidence
        return analyze_evidence
    raise AttributeError(name)


__all__ = ["analyze_rg_stability", "__version__", "analyze_anomalies", "mixed_rephasing_anomalies",
           "prefer_current", "analyze_currents", "analyze_discrete",
           "analyze_joint", "analyze_twisted", "match_discrete"]
