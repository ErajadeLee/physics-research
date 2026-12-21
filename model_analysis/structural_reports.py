"""CLI reports for structural comparisons, symmetry enhancement and specified CP."""
from pathlib import Path
import json
import tempfile

from physics_core import Model, native, read_model_document
from .lagrangian import save_lagrangian


def _format(value):
    if value is None:
        return "未判定"
    if value is True:
        return "是"
    if value is False:
        return "否"
    return str(value).replace("|", "&#124;").replace("\n", " ").replace("\r", " ").replace("<", "&lt;")


def _table(rows):
    return ["| 检查项 | 结果 |", "| --- | --- |",
            *[f"| {k} | {_format(v)} |" for k, v in rows], ""]


def _payload(data):
    text = json.dumps(data, ensure_ascii=False, indent=2)
    return ["~~~json", text.replace("~~~", "\\u007e\\u007e\\u007e"), "~~~", ""]


def render(report):
    name = report["task"]
    title = {"parameter_count": "独立实参数计数", "spurions": "显式破缺参数的最低允许次数",
             "protection": "经典连续对称性对参数关系的约束", "strata": "连续对称性随参数的变化", "cp": "指定的广义 CP 变换",
             "equivalence": "模型等价性检验", "multistrata": "多参数连续对称性分层",
             "search_cp": "广义 CP 搜索", "search_equivalence": "连续基底变换搜索"}[name]
    status = report["status"]
    lines = ["# "+title, "", f"计算状态为 **{status}**。", "",
             f"输入模型标识为 `{report['model_id']}`。", ""]
    if status != "complete":
        lines += ["本次计算未完成。不能据此排除其他解或断言不存在对称性。", ""]
    if name == "parameter_count":
        lines += _table([("独立实坐标数", report.get("real_parameters")),
                         ("允许换基的维数", report.get("basis_dimension")),
                         ("一般点稳定子维数", report.get("generic_stabilizer_dimension")),
                         ("一般轨道维数", report.get("orbit_dimension")),
                         ("物理参数数目", report.get("physical_parameters")),
                         ("物理参数上下界", report.get("physical_parameters_bounds"))])
        lines += ["限定在所选作用量和基底块。未将复标量实化，也未加入场与共轭场的混合。一般点维数不区分质量、混合角和相位。", ""]
    elif name == "spurions":
        lines += ["次数由重相位选择定则给出。它约束解析展开，不保证允许项非零，也不决定圈阶。"
                  "前缀 ~ 表示相应系数的复共轭。", ""]
        for target in report.get("targets", []):
            lines += ["## " + _format(target["id"]), ""]
            for key, title in (("action", "经典作用量"), ("vacuum", "指定非零背景")):
                if key == "vacuum" and not report.get("vev_fields"):
                    continue
                row = target[key]
                lines += ["### " + title, ""] + _table([
                    ("判定", row["status"]), ("零次项受禁戒", row.get("protected_at_zero")),
                    ("最低允许总次数", row.get("minimum_degree")),
                    ("是否列全最低阶组合", row.get("solutions_complete"))])
                if row.get("monomials"):
                    lines += _payload(row["monomials"])
    elif name == "protection":
        captions = {"protected": "所列非平凡关系均由连续对称性要求",
                    "partly_protected": "部分关系有保护证据", "empty": "参数域为空",
                    "identity": "仅含恒等式", "not_established": "未获得所测连续对称性的保护证据",
                    "undetermined": "未判定"}
        lines += _table([("结论", captions[report["verdict"]]),
                         ("共同连续对称性的维数增量", report.get("dimension_gain")),
                         ("重新施加生成元得到的约束", report.get("enforced_relations")),
                         ("实点", report.get("witness"))])
        lines += ["只检验所选参数族中的变化。量子修正、真空与离散变换另行分析。", ""]
        if report.get("checks"):
            lines += ["## 逐项证据", ""] + _payload(report["checks"])
    elif name in ("search_cp", "search_equivalence"):
        outcome = {"found": "已找到并复核", "undetermined": "未判定", "inequivalent": "已证明范围内不等价"}
        lines += _table([("判定", outcome.get(report.get("verdict"))),
                         ("方法", report.get("method") or report.get("reason") or "未找到可核验的变换")])
        if report.get("witness") is not None:
            lines += ["## 经逐项检验的变换", ""] + _payload(report["witness"])
        verification = report.get("verification") or {}
        keys = ("canonical_cp_invariant", "cp_invariant", "vacuum_invariant", "verdict", "reason")
        if verification:
            lines += ["## 独立复核", ""] + _table([(key, verification[key]) for key in keys if key in verification])
        lines += ["有限搜索未找到变换时，仍可能存在其他连续换基或广义 CP。", ""]
    elif name == "multistrata":
        domain = report.get("domain_status")
        description = {"witnessed": "已找到实点", "empty": "已证明为空集",
                       "unknown": "尚未判定实点是否存在"}.get(domain, "未完成")
        lines += _table([("实参数", ", ".join(report.get("real_symbols", []))),
                         ("参数域", description),
                         ("秩上界", "不适用" if domain == "empty" else report.get("rank_upper_bound")),
                         ("其余独立实坐标数", len(report.get("independent_symbols") or []))])
        if report.get("independent_symbols"):
            lines += ["在每个参数点上，维数对应其余独立系数任意取值时共同保留的连续对称性。", ""]
        if report.get("strata"):
            lines += ["## 秩与维数", "", "等式列中的多项式须同时为零。非零条件列只需一项非零。空列表示无额外条件。", "",
                      "| 秩 | 维数 | 等式 | 非零条件 | 实点 |", "| --- | --- | --- | --- | --- |"]
            for row in report["strata"]:
                def cell(key):
                    terms = row.get(key) or []
                    return ", ".join("`"+_format(v)+"`" for v in terms) if terms else "—"
                status_text = {"witnessed": "已验证", "unknown": "未知", "empty": "空"}.get(row.get("real_status"), "未知")
                lines.append(f"| {row['rank']} | {row['dimension']} | {cell('equations')} | {cell('nonzero_any')} | {status_text} |")
            lines += ["", "未判定实点存在性的层仅给出条件。秩上界可能高于可实现的实秩。", ""]
        if report.get("points"):
            lines += ["## 指定点复核", ""] + _payload([{k: row.get(k) for k in ("values", "rank", "dimension", "point_id")} for row in report["points"]])
    elif name == "equivalence":
        verdict = {"equivalent": "已验证等价映射", "inequivalent": "在约定范围内不等价",
                   "undetermined": "尚未判定"}.get(report.get("verdict"))
        lines += [f"另一模型标识为 `{report['right_model_id']}`。", ""]
        lines += _table([("范围", "场表与群表示" if report["mode"] == "structure" else "指定参数下的局域作用量"),
                         ("判定", verdict), ("依据", report.get("reason"))])
        if report.get("witness") is not None:
            lines += ["## 经验证的映射", ""] + _payload(report["witness"])
        lines += ["场表同构只涉及指定群和表示。有限搜索未找到映射时，仍可能存在未测试的连续换基。", ""]
    elif name == "cp":
        lines += _table([("标准 CP 保持作用量", report.get("canonical_cp_invariant")),
                         ("指定 CP 保持作用量", report.get("cp_invariant")),
                         ("指定真空保持该变换", report.get("vacuum_invariant"))])
        if report.get("cp_square") is not None:
            lines += ["## 连续施加两次 CP", ""] + _payload(report["cp_square"])
        lines += ["判定针对给定变换和约定。某个变换检验失败仍可能存在其他广义 CP。", ""]
    else:
        common, generic = report.get("common") or {}, report.get("generic") or {}
        lines += _table([("参数", report.get("parameter")), ("全族共同对称性的维数", common.get("dimension")),
                         ("一般参数点的维数", generic.get("dimension")),
                         ("一般秩", generic.get("rank"))])
        if report.get("independent_symbols") and report.get("independent_mode") == "common":
            count = len(report["independent_symbols"])
            lines += [f"每个参数值分别求解其余 {count} 个独立实系数任意取值时共同保留的连续对称性。", ""]
        if report.get("special_points"):
            lines += ["## 维数增强点", "", "| 参数值 | 秩下降 | 维数 | 李代数 |",
                      "| --- | --- | --- | --- |"]
            for point in report["special_points"]:
                lie = point["action"].get("lie_algebra")
                lines.append(f"| {_format(point['value'])} | {point['rank_drop']} | {point['dimension']} | {_format(lie)} |")
            lines += [""]
        elif status == "complete":
            lines += ["在这条参数直线上没有连续对称性维数增强点。", ""]
        lines += ["结论限于指定实参数仿射族中维数的改变。同维数下的李代数类型变化需要另行判断。", ""]
    if report.get("diagnostics"):
        lines += ["## 诊断", ""] + ["- "+_format(d) for d in report["diagnostics"]] + [""]
    return "\n".join(lines + ["## 计算范围", ""] + _payload(report.get("scope", {})))


def run_structural(args):
    name = args.command
    config_key = {"parameter-count": "count", "spurions": "spurion"}.get(name, name.removeprefix("search-"))
    path = getattr(args, config_key+"_config")
    config = read_model_document(path) if path else {}
    if not isinstance(config, dict):
        raise ValueError("The task configuration must be a JSON object.")
    model = Model.from_file(args.model)
    limits = {k: v for k, v in vars(args).items() if k.startswith("max_")}
    if name == "parameter-count":
        from .parameter_count import analyze_parameter_count
        report = analyze_parameter_count(model, config, **limits)
        summary = {k: report.get(k) for k in ("real_parameters", "physical_parameters", "physical_parameters_bounds")}
    elif name == "spurions":
        from .spurions import analyze_spurions
        report = analyze_spurions(model, config, **limits)
        summary = {"targets": [{"id": t["id"], "action": t["action"].get("minimum_degree"),
                                "vacuum": t["vacuum"].get("minimum_degree")} for t in report["targets"]]}
    elif name == "protection":
        from .protection import analyze_protection
        report = analyze_protection(model, config, **limits)
        summary = {k: report.get(k) for k in ("verdict", "dimension_gain", "relations_id")}
    elif name in ("search-cp", "search-equivalence"):
        from .basis_search import search_cp, search_equivalence
        report = (search_cp(model, config, **limits) if name == "search-cp" else
                  search_equivalence(model, Model.from_file(args.right_model), config, **limits))
        summary = {"verdict": report["verdict"]}
    elif name == "multistrata":
        from .multistrata import analyze_multistrata
        report = analyze_multistrata(model, config, **limits)
        summary = {"rank_upper_bound": report.get("rank_upper_bound"), "domain_status": report.get("domain_status"),
                   "witnessed_dimensions": [row["dimension"] for row in report.get("strata", [])
                                            if row["real_status"] == "witnessed"],
                   "dimensions": [row["dimension"] for row in report.get("strata", [])]}
    elif name == "equivalence":
        from .equivalence import compare_models
        report = compare_models(model, Model.from_file(args.right_model), config, **limits)
        summary = {"verdict": report["verdict"], "mode": report["mode"]}
    elif name == "cp":
        from .generalized_cp import analyze_cp
        report = analyze_cp(model, config, **limits)
        summary = {key: report.get(key) for key in ("cp_invariant", "canonical_cp_invariant", "vacuum_invariant")}
    else:
        from .strata import analyze_strata
        report = analyze_strata(model, config, **limits)
        summary = {"generic_dimension": (report.get("generic") or {}).get("dimension"),
                   "special_values": [p["value"] for p in report.get("special_points", [])]}
    report["backend"] = native.backend_status()
    markdown = render(report)
    args.output_dir.mkdir(parents=True, exist_ok=True)
    run = Path(tempfile.mkdtemp(prefix=name+"-", dir=args.output_dir))
    output = save_lagrangian(report, run/(name+".json"))
    if report.get("relation_record"):
        path = output.with_name("relations.json")
        path.write_text(json.dumps(report["relation_record"], ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
        summary["relations_json"] = str(path.resolve())
    md = output.with_suffix(".md")
    md.write_text(markdown, encoding="utf-8")
    return dict(status=report["status"], model_id=model.model_id, report_json=str(output),
                report_markdown=str(md), backend=report["backend"], **summary)
