# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Optional application layer for Physics Suite. No network required."""
from .api import invoke, tools_catalog

__version__ = "0.19.0"
__all__ = ["invoke", "tools_catalog"]
