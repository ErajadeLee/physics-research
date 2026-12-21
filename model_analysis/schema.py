"""Compatibility alias. The implementation and caches live in physics_core.schema."""
import sys
from physics_core import schema as _shared

sys.modules[__name__] = _shared
