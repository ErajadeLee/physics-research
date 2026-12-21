"""Compatibility alias. The implementation and caches live in physics_core.finite."""
import sys
from physics_core import finite as _shared

sys.modules[__name__] = _shared
