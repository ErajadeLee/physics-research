# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Independent one-loop generation, evolution and stability tests."""
__version__ = "0.3.0"


def __getattr__(name):
    if name == "evolve_thresholds":
        from .thresholds import evolve_thresholds
        return evolve_thresholds
    if name == "locate_events":
        from .events import locate_events
        return locate_events
    if name in ("analyze_rg_stability", "rg_markdown"):
        from . import rg_stability
        return getattr(rg_stability, name)
    if name == "generate_gauge":
        from .gauge import generate_gauge
        return generate_gauge
    if name == "generate_matter":
        from .matter import generate_matter
        return generate_matter
    if name == "evolve":
        from .evolution import evolve
        return evolve
    if name == "attach_system":
        from .system import attach_system
        return attach_system
    raise AttributeError(name)
