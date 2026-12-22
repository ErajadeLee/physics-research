# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Compatibility alias. The implementation and caches live in physics_core.operator_basis."""
import sys
from physics_core import operator_basis as _shared

sys.modules[__name__] = _shared
