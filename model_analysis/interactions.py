"""Compatibility alias. The implementation and caches live in physics_core.interactions."""
import sys
from physics_core import interactions as _shared

sys.modules[__name__] = _shared
