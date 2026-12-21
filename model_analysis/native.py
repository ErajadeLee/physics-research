"""Compatibility alias. The implementation and caches live in physics_core.native."""
import sys
from physics_core import native as _shared

sys.modules[__name__] = _shared
