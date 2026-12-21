"""Markdown output for standalone RG computations."""
from html import escape


def _safe(text):
    result = escape(" ".join(str(text).split()))
    for char in ("\\", "|", "*", "_", "$", chr(96), "[", "]"):
        result = result.replace(char, "\\"+char)
    return result

def equations(report):
    scope = ("规范耦合" if report["task"] == "gauge" else "物质与规范耦合")
    lines = ["# " + scope + "的一圈方程", "", "计算状态为 " + report["status"] + "。", "",
             "以下使用 $D=(4\\pi)^2 d/d\\ln\\mu$。参数按实坐标表示。", ""]
    if report.get("beta"):
        lines += ["| 参数 | D 作用于参数的结果 |","| --- | --- |"]
        lines += ["| " + _safe(k) + " | " + _safe(v) + " |" for k,v in report["beta"].items()]
    if report.get("diagnostics"):
        lines += ["","## 诊断",""] + ["- " + _safe(v) for v in report["diagnostics"]]
    if report.get("projection",{}).get("residuals"):
        lines += ["", "## 所选基底无法表示的方向", ""]
        lines += ["- "+_safe(v) for v in report["projection"]["residuals"]]
    return "\n".join(lines)+"\n"
