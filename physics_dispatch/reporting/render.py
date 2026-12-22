# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Offline views of a reviewed report. Values are data, never markup."""
from html import escape
import json
import re


LANGUAGES = ("en", "zh", "both")
_SCOPES = {"model": ("本模型", "Model"), "independent": ("独立计算", "Independent")}
_REVIEW = {
    "agent_commentary": ("智能体的研究意见", "Agent commentary"),
    "control_comparison": ("对照能否区分所提机制", "Whether controls distinguish the proposed mechanisms"),
    "mixed_evidence": ("检验结果有分歧", "Mixed evidence"),
    "open_questions": ("尚未解决的约定问题", "Open required questions"),
    "conditional_evidence": ("依赖附加条件的结论", "Conditional findings"),
    "independent_results": ("独立计算的适用范围", "Scope of independent results"),
}


_STYLE = """
body{margin:0;color:#173043;background:#fff;font:16px/1.6 system-ui,"Microsoft YaHei",sans-serif}
main{max-width:62rem;margin:auto;padding:2rem 5vw 4rem;overflow-wrap:anywhere}
h1,h2,h3{line-height:1.3;break-after:avoid}
h1{border-top:5px solid #00746b;padding-top:1rem}
h2{margin-top:2rem;color:#00645d;border-bottom:1px solid #bfd3d1;padding-bottom:.4rem}
h3{margin:1.6rem 0 .6rem}
p{margin:.6rem 0}p[lang=en]{margin-top:-.4rem;color:#3d5366}
table{border-collapse:collapse;width:100%;font-size:.9rem;margin:1rem 0;font-variant-numeric:tabular-nums}
th,td{text-align:left;vertical-align:top;padding:.4rem .55rem;border-bottom:1px solid #d5dfe5}
th{color:#1e4758;background:#edf4f5}tr{break-inside:avoid}
@media(max-width:640px){th,td{padding:.3rem;font-size:.8rem}}
@media print{main{padding:0}body{font-size:10pt}table{font-size:9pt}}
"""


def _text(value):
    if isinstance(value, str):
        return " ".join(value.splitlines()).strip()
    return json.dumps(value, ensure_ascii=False, allow_nan=False, sort_keys=True)


def _markdown(value):
    # Escape punctuation after collapsing lines so a note cannot open a new block.
    text = escape(_text(value), quote=False)
    text = re.sub(r"([\\`*{}\[\]|!#$~]|(?<!\w)_|_(?!\w))", r"\\\1", text)
    return re.sub(r"^(\d{0,9})([-+=.)])(?=\s|[-=]|$)", r"\1\\\2", text)


def check_language(language):
    if language not in LANGUAGES:
        raise ValueError("Report language must be en, zh or both.")


class _Document:
    def __init__(self, html, language):
        check_language(language)
        self.language = language
        self.html = html
        self.blocks = []

    def label(self, zh, en, separator=" / "):
        """Choose only from known translations. Never parse or translate user text."""
        if self.language == "both":
            return separator.join(text for text in (zh, en) if text)
        return (zh if self.language == "zh" else en) or ""

    def scope(self, name):
        return self.label(*_SCOPES[name]) if name in _SCOPES else "—"

    def heading(self, level, title):
        if self.html:
            self.blocks.append(f"<h{level}>{escape(_text(title))}</h{level}>")
        else:
            self.blocks.append("#" * level + " " + _markdown(title))

    def pair(self, zh, en):
        for lang, text in (("zh", zh), ("en", en)):
            if text and self.language in (lang, "both"):
                self.blocks.append(f'<p lang="{lang}">{escape(_text(text))}</p>'
                                   if self.html else _markdown(text))

    def table(self, headings, rows):
        if not rows:
            return
        if self.html:
            def row(values, tag):
                cells = "".join(f"<{tag}>{escape(_text(v))}</{tag}>" for v in values)
                return f"<tr>{cells}</tr>"

            body = "\n".join(row(r, "td") for r in rows)
            self.blocks.append(f'<table><thead>{row(headings, "th")}</thead><tbody>{body}</tbody></table>')
        else:
            def cells(values):
                return "| " + " | ".join(map(_markdown, values)) + " |"

            # The delimiter row is Markdown syntax. Only escape user-visible cells.
            delimiter = "| " + " | ".join(["---"] * len(headings)) + " |"
            self.blocks.append("\n".join([cells(headings), delimiter, *map(cells, rows)]))

    def data_table(self, headings, rows, source):
        """Only high-volume data are abbreviated. Preserve verdicts, warnings and IDs."""
        displayed = []
        shortened = 0
        for *prefix, value in rows[:48]:
            text = _text(value)
            if len(text) > 600:
                shortened += 1
                text = text[:600] + " …"
            displayed.append([*prefix, text])
        self.table(headings, displayed)
        if shortened or len(rows) > len(displayed):
            count = f"{len(displayed)}/{len(rows)}"
            self.pair(f"显示 {count} 行，{shortened} 个值已截短。完整数据见 {source}。",
                      f"Showing {count} rows with {shortened} abbreviated values. Full data in {source}.")

    def finish(self):
        body = "\n\n".join(self.blocks)
        if not self.html:
            return body + "\n"
        # The bilingual view retains the exact layout used by older verified bundles.
        lang = "en" if self.language == "en" else "zh"
        title = self.label("物理研究报告", "Physics research report", " · ")
        style = _STYLE if self.language == "both" else _STYLE.replace("p[lang=en]", "p[lang=zh]+p[lang=en]")
        return (f'<!doctype html>\n<html lang="{lang}"><head><meta charset="utf-8">'
                '<meta name="viewport" content="width=device-width,initial-scale=1">'
                '<meta http-equiv="Content-Security-Policy" '
                'content="default-src \'none\';style-src \'unsafe-inline\';base-uri \'none\'">'
                f'<title>{title}</title>'
                f'<style>{style}</style></head><body><main>{body}</main></body></html>\n')


def _finding(doc, finding):
    key = finding["id"]
    title = f"{key} · {finding['task']}"
    if finding.get("scope") in _SCOPES:
        title += " · " + doc.scope(finding["scope"])
    doc.heading(3, title)
    doc.table([doc.label("计算执行", "Execution"), doc.label("物理判断", "Verdict"), doc.label("对照对象", "Control for")],
              [[finding.get(k, "—") for k in ("execution", "verdict", "control_of")]])
    doc.table([doc.label("研究决策", "Research decision"), doc.label("记录", "Record")],
              [[label, finding[k]] for k, label in (("reason", doc.label("依据", "Motivation")),
                                                    ("test", doc.label("检验", "Test"))) if finding.get(k)])
    if finding.get("input_comparison"):
        doc.table([doc.label("变更字段", "Changed field"), doc.label("基准", "Baseline"), doc.label("对照", "Control")],
                  [[item["path"], *[doc.label("详见回执", "See receipt") if value == "详见回执 / See receipt" else value
                                    for value in (item.get("baseline", "—"), item.get("control", "—"))]]
                   for item in finding["input_comparison"]])
        if len(finding["changes"]) > len(finding["input_comparison"]):
            doc.pair("仅列出前 48 项输入变化，完整列表见 report.json。",
                     "Showing the first 48 input changes. See report.json for the complete list.")
    else:
        doc.data_table([doc.label("变更字段", "Changed fields")], [[p] for p in finding.get("changes", [])], "report.json")
    for limit in finding.get("limits", []):
        doc.pair(limit.get("zh"), limit.get("en"))
    doc.table([doc.label("诊断", "Diagnostics")], [[d] for d in finding.get("diagnostics", [])])
    rows = []
    for item in finding.get("observations", []):
        label = doc.label(item.get("label_zh"), item.get("label_en"))
        rows.append([label or "—", item["path"], item.get("unit") or "—", item["value"]])
    doc.data_table([doc.label("观测量", "Quantity"), doc.label("字段", "Path"), doc.label("单位", "Unit"), doc.label("结果", "Value")],
                   rows, f"evidence/{key}.json")


def _coverage(doc, questions, contract):
    if contract.get("scope_mode") == "strict":
        doc.pair("严格模式只允许执行约定任务及列明的对照。可选问题仅供后续研究参考。",
                 "Strict mode permits only the required tasks and declared controls. "
                 "Optional questions are suggestions for future studies.")
    elif contract.get("scope_mode") == "exploratory":
        doc.pair("探索模式允许在给定模型和预算内追加检验。追加计算和对照需说明依据与检验目标。",
                 "Exploratory mode allows follow-up tests within the model and budget. "
                 "Each additional calculation or control needs a rationale and a test.")
    required = [q for q in questions if q.get("required", True)]
    listed = {q["task"] for q in questions}
    required.extend({"task": task, "status": "unreported"}
                    for task in contract.get("tasks", []) if task not in listed)
    optional = [q for q in questions if not q.get("required", True)]
    pending = [q["task"] for q in required if q.get("status") != "complete"]
    if required:
        count = f"{len(required) - len(pending)}/{len(required)}"
        doc.pair(f"已完成 {count} 个约定问题。可选研究不计入完成数。",
                 f"Completed {count} required questions. This count excludes optional studies.")
    controls = [q["task"] for q in required + optional
                if q.get("requires_control") or q["task"] in contract.get("required_controls", [])]
    if controls:
        names = ", ".join(controls)
        doc.pair(f"{names} 需要完成基准与对照计算。needs_control 表示基准计算已完成，仍缺完整对照。",
                 f"The contract requires baseline and control runs for {names}. "
                 "The status needs_control means the baseline is complete and the control is outstanding.")
    if contract.get("require_interpretation"):
        doc.pair("每个约定问题都需要双语物理解读。needs_interpretation 表示仍缺对基准和必要对照的引用与解释。",
                 "Each required question needs a bilingual interpretation. A needs_interpretation entry lacks a discussion citing the baseline and any required control together.")
    for title, group in ((doc.label("约定问题", "Required questions", " · "), required),
                         (doc.label("可选研究", "Optional questions", " · "), optional)):
        if group:
            doc.heading(3, title)
            if group is required and pending:
                names = ", ".join(pending)
                doc.pair(f"待解决的问题包括 {names}。", f"Open questions include {names}.")
            doc.table([doc.label("任务", "Task"), doc.label("范围", "Scope"), doc.label("物理问题", "Question"), doc.label("状态", "Status"),
                       doc.label("缺失输入", "Missing inputs"), doc.label("证据", "Evidence")],
                      [[q["task"], doc.scope(q.get("scope")),
                        doc.label(q.get("zh"), q.get("en")) or "—",
                        q.get("status", "—"), ", ".join(q.get("missing", [])) or "—",
                        ", ".join(q.get("evidence", [])) or "—"] for q in group])


def _render(report, html, language):
    doc = _Document(html, language)
    contract = report["contract"]
    model = report.get("normalized_model") or contract.get("model") or {}
    findings = report.get("findings", [])
    questions = report.get("questions", [])
    independent = {f["id"] for f in findings if f.get("scope") == "independent"}
    doc.heading(1, doc.label("物理研究报告", "Physics research report", " · "))
    doc.table([doc.label("计算", "Execution"), doc.label("研究", "Research"), doc.label("报告", "Report"), doc.label("停止原因", "Stop reason")],
              [[report.get(k, "—") for k in (
                  "execution_status", "research_status", "report_status", "stop_reason")]])
    doc.table([doc.label("待复核的问题", "Validation issues")], [[x] for x in report.get("issues", [])])
    if report.get("review_required"):
        reasons = [_REVIEW.get(reason, (reason, reason)) for reason in report.get("review_reasons", [])]
        if language == "both":
            doc.table(["需科学审阅", "Scientific review required"], reasons or [["是", "Yes"]])
        else:
            doc.table([doc.label("需科学审阅", "Scientific review required")],
                      [[doc.label(*r)] for r in reasons or [("是", "Yes")]])
    doc.pair("报告完整性只反映记录是否齐全。物理判断取决于各项检验及其适用范围。",
             "Report completeness concerns the records. Physical conclusions depend on each test and its limits.")
    if independent or any(q.get("scope") == "independent" for q in questions):
        doc.pair("独立计算只检验各自的输入，不能据此判断本报告场表所定义的模型。",
                 "Independent calculations test their own inputs. They provide no direct evidence about the model defined by this field table.")
    examples = [v["example"] for v in contract.get("inputs", {}).values() if v.get("example")]
    if examples:
        names = ", ".join(examples)
        doc.pair(f"研究约定中的预设 {names} 仅用于演示。",
                 f"The contract specifies {names} for illustration only.")
    doc.heading(2, doc.label("研究目标与模型", "Objective and model", " · "))
    doc.table([doc.label("项目", "Item"), doc.label("约定", "Specification")],
              [[doc.label("问题", "Objective"), contract.get("objective", "—")],
               [doc.label("模型", "Model"), model.get("name", "—")],
               [doc.label("预算", "Budget"), contract.get("budget", {})],
               [doc.label("实际用量", "Usage"), report.get("usage", {})]])
    if report.get("normalized_model"):
        doc.pair("下表列出规范化后的模型定义，包含由简写展开的场和群。原始输入保存在 report.json。",
                 "The normalized model below expands shorthand fields and groups. The original input is in report.json.")
    elif model.get("include_sm"):
        doc.pair("模型包含标准模型场。此处仅列出显式指定的附加场。",
                 "The model includes Standard Model fields. Only explicitly supplied additional fields are listed.")
    doc.data_table([doc.label("模型约定", "Model assumptions"), doc.label("定义", "Definition")],
                   [[label, model[k]] for k, label in (("symmetries", doc.label("对称性", "Symmetries")),
                                                        ("spacetime", doc.label("时空", "Spacetime")),
                                                        ("interactions", doc.label("相互作用", "Interactions")))
                    if k in model], "report.json")
    for name, label in (("groups", doc.label("群", "Group")), ("fields", doc.label("场", "Field"))):
        doc.data_table([label, doc.label("定义", "Definition")],
                       [[x.get("id", "—"), {k: v for k, v in x.items() if k != "id"}]
                        for x in model.get(name, [])], "report.json")
    doc.heading(2, doc.label("研究问题与覆盖范围", "Questions and coverage", " · "))
    _coverage(doc, questions, contract)
    doc.heading(2, doc.label("计算证据与适用范围", "Evidence and limitations", " · "))
    if not findings:
        doc.pair("尚无计算结果，不能据此作物理判断。",
                 "No calculation results are available to support a physical conclusion.")
    for finding in findings:
        _finding(doc, finding)
    if report.get("notes"):
        doc.heading(2, doc.label("智能体的研究意见", "Agent commentary", " · "))
        doc.pair("以下假设、解释和建议需独立审阅。",
                 "The following hypotheses, interpretations and proposals require independent review.")
        kinds = {"hypothesis": doc.label("假设", "Hypothesis"), "interpretation": doc.label("解释", "Interpretation"),
                 "next_step": doc.label("后续研究", "Next step")}
        for note in report["notes"]:
            title = kinds[note["kind"]]
            if note.get("evidence"):
                refs = [f"{key} ({doc.scope('independent')})" if key in independent else key
                        for key in note["evidence"]]
                title += " · " + ", ".join(refs)
            doc.heading(3, title)
            doc.pair(note.get("zh"), note.get("en"))
    doc.heading(2, doc.label("复核依据", "Reproducibility", " · "))
    doc.table([doc.label("标识", "Record"), doc.label("值", "Value")], [
        ["report_id", report.get("report_id", "—")],
        ["contract_id", contract.get("contract_id", "—")], ["model_id", contract.get("model_id", "—")],
        [doc.label("版本", "Versions"), report.get("versions", {})]])
    for finding in findings:
        doc.heading(3, f"evidence/{finding['id']}.json")
        doc.table([doc.label("标识", "Record"), doc.label("值", "Value")],
                  [[k, finding.get(k, "—")] for k in ("receipt_id", "input_id")])
        doc.table([doc.label("阶段", "Stage"), doc.label("状态", "Status"), doc.label("结果标识", "Result ID")],
                  [[s["stage"], s["status"], s["result_id"]] for s in finding.get("stages", [])])
    return doc.finish()


def render_markdown(report, *, language="en"):
    """Render a Markdown view without changing the bilingual evidence."""
    return _render(report, False, language)


def render_html(report, *, language="en"):
    """Render a self-contained HTML report with no external dependencies."""
    return _render(report, True, language)
