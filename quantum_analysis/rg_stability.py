# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Compatibility bridge. Polynomial RG tests live in the independent engine."""
from . import __version__


def engine():
    try:
        from physics_rge import rg_stability
    except ImportError as exc:
        raise ImportError("RG calculations require physics-rge==0.3.0 and SymPy 1.13 or 1.14. "
                          "Install quantum-analysis[rg].") from exc
    if rg_stability.__version__ != "0.3.0":
        raise ImportError("Expected physics-rge==0.3.0.")
    return rg_stability


def analyze_rg_stability(config):
    data = engine().analyze_rg_stability(config)
    data["engine_version"] = data["version"]
    data["version"] = __version__
    return data


def rg_markdown(report):
    return engine().rg_markdown(report)
