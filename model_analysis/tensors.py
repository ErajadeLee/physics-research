"""Compatibility alias. The implementation and caches live in physics_core.tensors."""
import sys
from physics_core import tensors as _shared

sys.modules[__name__] = _shared
