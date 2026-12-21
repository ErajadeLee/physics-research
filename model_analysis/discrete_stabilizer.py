"""Compatibility alias. The implementation and caches live in physics_core.discrete_stabilizer."""
import sys
from physics_core import discrete_stabilizer as _shared

sys.modules[__name__] = _shared
