# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Opt-in research contracts and bilingual reports for the local dispatch layer."""
from .session import ReportSession
from .validation import validate_report
from .render import render_html, render_markdown

__all__ = ["ReportSession", "validate_report", "render_html", "render_markdown"]
