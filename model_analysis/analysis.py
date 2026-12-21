"""Normalize models and produce portable field and invariant-interaction reports."""

from __future__ import annotations

from datetime import datetime, timezone
import html
import json
from pathlib import Path
import tempfile

from . import __version__, native
from physics_core import Model, field_dimension, normalize_model, read_model_document, source_digest
from physics_core.model import legacy_fields
from .scope import analysis_scope


def analyze(document, *, max_dimension=4, max_weights=20000, max_monomials=5000):
    from physics_core.interactions import enumerate_interactions, validate_monomial

    snapshot = Model.from_document(document)
    model = snapshot.to_document()
    declared = [validate_monomial(model, entry["factors"] if isinstance(entry, dict) else entry,
                                  max_weights=max_weights)
                for entry in model.get("interactions", [])]
    catalog = []
    for field in model["fields"]:
        catalog.append({**field, "component_dimension": field_dimension(field, model["groups"])})
    interactions = enumerate_interactions(model, max_dimension=max_dimension,
                                         max_weights=max_weights, max_monomials=max_monomials)
    return {
        "version": __version__, "status": "complete" if interactions["coverage"]["complete"] else "partial",
        "model_id": snapshot.model_id, "source_model_sha256": snapshot.source_model_sha256,
        "created_utc": datetime.now(timezone.utc).isoformat(),
        "structured_input": model, "fields": catalog, "interactions": interactions,
        "specified_interactions": declared, "backend": native.backend_status(),
        "scope": {
            "spacetime_dimension": 4, "derivatives": 0,
            "status_applies_to": "Derivative-free operator enumeration with the stated coverage limits.",
            "interaction_result": "Exact singlet multiplicities with joint Lorentz, internal and flavor exchange projection.",
            "explicit_tensors": "Available separately for supplied exact generator matrices through the tensors command.",
            **analysis_scope(),
            "physics": "Model analysis only. No process calculations or observable predictions.",
            "optional_uvbuilder_in_main_flow": False,
        },
    }


def save_report(report, output_directory):
    output_directory = Path(output_directory)
    output_directory.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix="general-", dir=output_directory))
    destination = run / "report.json"
    destination.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    fields = "".join(
        "<tr><td>" + html.escape(field["id"]) + "</td><td>" + str(field["component_dimension"])
        + "</td><td>" + html.escape(str(field["lorentz"])) + "</td><td>"
        + html.escape(str(field["representations"])) + "</td></tr>"
        for field in report["fields"]
    )
    operators = "".join(
        "<tr><td>" + html.escape(" ".join(record["factors"])) + "</td><td>"
        + html.escape(str(record["dimension"])) + "</td><td>"
        + str(record["invariant_count"]) + "</td></tr>"
        for record in report["interactions"]["operators"]
    )
    title = html.escape(report["structured_input"].get("name", "Model Analysis"))
    body = f"""<!doctype html><html lang="zh"><meta charset="utf-8"><title>{title}</title>
<style>body{{font:16px system-ui;max-width:1100px;margin:40px auto;padding:0 20px;color:#182536}}
table{{border-collapse:collapse;width:100%;margin:20px 0}}td,th{{border:1px solid #cbd3dc;padding:9px;text-align:left}}
code{{overflow-wrap:anywhere}}h1{{font-size:28px}}</style><h1>{title}</h1>
<p>Model Analysis {__version__} · {html.escape(report['status'])}</p>
<p>仅分析模型结构。算符允许性不代表某个物理过程存在或给出了可观测量预测。</p>
<p>每个相互作用的数量包含完整 Lorentz、内部群和味指标上的相同场交换投影。</p>
<table><tr><th>场</th><th>Lorentz × 内部表示维数</th><th>Lorentz 表示</th><th>内部表示</th></tr>{fields}</table>
<table><tr><th>相互作用场内容</th><th>质量维数</th><th>独立系数数量</th></tr>{operators}</table>
<p>计算范围为四维、无导数算符。共轭单项式分别列出，其 Hermitian 关系记录在 JSON 中。</p>
<pre>{html.escape(json.dumps(report['interactions']['coverage'],ensure_ascii=False,indent=2))}</pre></html>"""
    destination.with_suffix(".html").write_text(body, encoding="utf-8")
    return destination
