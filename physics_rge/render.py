# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Markdown output for standalone RG computations."""
from html import escape


def _safe(text):
    result = escape(" ".join(str(text).split()))
    for char in ("\\", "|", "*", "_", "$", chr(96), "[", "]"):
        result = result.replace(char, "\\"+char)
    return result

def equations(report):
    scope = "gauge couplings" if report["task"] == "gauge" else "matter and gauge couplings"
    lines = [f"# One-loop equations for {scope}", "", f"Calculation status **{report['status']}**", "",
             "The equations use $D=(4\\pi)^2 d/d\\ln\\mu$ and real parameter coordinates.", ""]
    if report.get("beta"):
        lines += ["| Parameter | D applied to the parameter |", "| --- | --- |"]
        lines += ["| " + _safe(k) + " | " + _safe(v) + " |" for k,v in report["beta"].items()]
    if report.get("diagnostics"):
        lines += ["", "## Diagnostics", ""] + ["- " + _safe(v) for v in report["diagnostics"]]
    if report.get("projection",{}).get("residuals"):
        lines += ["", "## Directions outside the selected basis", ""]
        lines += ["- "+_safe(v) for v in report["projection"]["residuals"]]
    return "\n".join(lines)+"\n"
