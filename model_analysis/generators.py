"""Compatibility alias. The implementation and caches live in physics_core.generators."""
import sys
from physics_core import generators as _shared

sys.modules[__name__] = _shared
