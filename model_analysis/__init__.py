# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Portable exact model-building calculations with optional native acceleration."""

__version__ = "0.19.0"

from physics_core import Model, LieGroup, ResourceLimit, native
from .session import AnalysisSession
from .chain_export import export_cyclic_embedding

def __getattr__(name):
    if name == "analyze_component_vacuum":
        from .component_vacuum import component_vacuum
        return component_vacuum
    if name == "analyze_inert_vacuum":
        from .inert_vacuum import analyze_inert_vacuum
        return analyze_inert_vacuum
    if name == "classify_cp":
        from .cp_classification import classify_cp
        return classify_cp
    if name == "analyze_vacuum_stability":
        from .vacuum_stability import analyze_vacuum_stability
        return analyze_vacuum_stability
    if name == "export_rge":
        from .export_rge import export_rge
        return export_rge
    if name == "analyze_parameter_count":
        from .parameter_count import analyze_parameter_count
        return analyze_parameter_count
    if name == "analyze_protection":
        from .protection import analyze_protection
        return analyze_protection
    if name == "analyze_spurions":
        from .spurions import analyze_spurions
        return analyze_spurions
    raise AttributeError(name)


__all__ = ["Model", "AnalysisSession", "export_cyclic_embedding", "native", "LieGroup", "ResourceLimit", "__version__"]
