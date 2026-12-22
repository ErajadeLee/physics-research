# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Compatibility alias. The implementation and caches live in physics_core.lie."""
import sys
from physics_core import lie as _shared

sys.modules[__name__] = _shared
