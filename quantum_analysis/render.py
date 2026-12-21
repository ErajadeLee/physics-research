"""Lightweight Markdown reporting, with channel-level and per-field evidence."""
from html import escape
from pathlib import Path


def _safe(text):
    result = escape(" ".join(str(text).split()))
    for char in ("\\", "|", "*", "_", "$", chr(96), "[", "]"):
        result = result.replace(char, "\\"+char)
    return result


def _charges(entries):
    return "，".join(f"{_safe(f)} = {_safe(q)}" for f, q in entries.items()) or "全部为零"


def _checks(lines, report):
    states = {"passed": "已检验项均为零", "failed": "发现非零系数", "partial": "未完整检验"}
    lines.extend([f"**{states[report['status']]}**", ""])
    if "charges" in report:
        lines.extend(["各多重态的电荷为 " + _charges(report["charges"]) + "。", ""])
    if report["checks"]:
        lines.extend(["| 通道 | 群因子 | 总系数 | 逐场贡献 |",
                      "| --- | --- | ---: | --- |"])
    for item in report["checks"]:
        channels = " × ".join(_safe(f) for f in item["factors"]) or "引力"
        total = "未确定" if item["value"] is None else item["value"]
        parts = "，".join(f"{_safe(e['field'])} = {e['value'] if e['value'] is not None else '未确定'}"
                           for e in item["contributions"]) or "无手征费米子"
        lines.append(f"| {_safe(item['kind'])} | {channels} | {total} | {parts} |")
    if not report["checks"]:
        lines.append("模型没有本版支持的规范检验通道。")
    lines.append("")
    if report["diagnostics"]:
        lines.extend(["未覆盖内容与诊断", ""])
        lines.extend("- "+_safe(d) for d in report["diagnostics"])
        lines.append("")


def _discrete(lines, report):
    states = {"passed": "所列检验的余数均为零", "failed": "发现非零余数", "partial": "未完整检验"}
    role = "规范" if report["role"] == "gauge" else "全局"
    lines.extend([f"因子 {_safe(report['factor'])} 的阶为 {report['order']}，角色为{role}对称性。", "",
                  f"**{states[report['status']]}**", ""])
    if report["checks"]:
        lines.extend(["| 通道 | 因子 | 分子 | 模数 | 余数 | 相位（圈） | 逐场分子 |",
                      "| --- | --- | ---: | ---: | ---: | ---: | --- |"])
    for item in report["checks"]:
        factors = " × ".join(_safe(f) for f in item["factors"])
        parts = "，".join(f"{_safe(e['field'])} = {e['value'] if e['value'] is not None else '未确定'}"
                          for e in item["contributions"]) or "无手征费米子"
        values = " | ".join("未确定" if item[k] is None else str(item[k])
                            for k in ("numerator", "modulus", "value", "phase_turns"))
        lines.append(f"| {_safe(item['kind'])} | {factors} | {values} | {parts} |")
    if report["fermions"]:
        lines.extend(["", "## 费米子电荷与重数", "",
                      "| 场 | 手征 | 离散电荷 | 整数化 U(1) 电荷 | 总重数 |",
                      "| --- | --- | ---: | --- | ---: |"])
        for f in report["fermions"]:
            chirality = {1: "左", -1: "右", None: "不支持"}[f["sign"]]
            charges = _charges(f["Q"]) if f["Q"] else "无"
            lines.append(f"| {_safe(f['field'])} | {chirality} | {f['s']} | {charges} | {f['copies']} |")
    if report["diagnostics"]:
        lines.extend(["", "**覆盖不完整**", ""])
        lines.extend("- " + _safe(d) for d in report["diagnostics"])
    lines.extend(["", "## 适用范围", "",
                  "假定普通四维自旋流形，所选循环群独立于费米子宇称。左手 Weyl 取正号，右手取负号。"
                  "计入味重数和旁观群维数。Dirac 场按两个左手载体计。", "",
                  "两个自旋与循环群指标分别检验三次项和引力混合项。连续规范群的混合项只检验"
                  "单连通覆盖群的单位瞬子、整数磁通和三维透镜空间等指定直积背景。"
                  "这些是必要条件，未覆盖所有可能的背景或群商。"])
    units = report["scope"]["u1_charge_units"]
    if units:
        lines.extend(["", "各 U(1) 的电荷单位为 " + _charges(units) + "。"
                      "若未显式给出，Physics Core 会从场谱推断单位。结果以此电荷格为前提。"])
    if role == "全局":
        lines.extend(["", "全局对称性的非零指标可能限制其规范化，不能据此判定现有规范理论不自洽。"])
    lines.extend(["", "本报告只计所给费米子的贡献。未纳入额外抵消机制，"
                  "未检验连续规范群自身的一致性、其他离散混合项或自旋与内部对称性的对角商。", "",
                  "公式依据见 [Hsieh 式 2.31–2.32](https://arxiv.org/abs/1808.02881)"
                  " 和 [García-Etxebarria 与 Montero 式 4.2、4.5、4.19](https://arxiv.org/abs/1808.00009)。"])



def _restrictions(lines, report):
    labels = {"passed": "已列通道均为零", "failed": "发现非零通道", "partial": "未完整检验",
              "matched": "所列相位匹配", "mismatched": "存在不匹配相位"}
    lines.extend(["**"+labels[report["status"]]+"**", ""])
    if report["task"] == "joint":
        lines.extend(["所选因子为 " + "、".join(map(_safe, report["factors"])) + "。"
                      f"已检验 {report['subgroups_tested']} 个非平凡循环子群，其中 "
                      f"{report['failed_subgroups']} 个存在非零通道。", "",
                      "| 生成元 | 子群阶 | 子群类型 | 结论 | 非零相位（圈） |",
                      "| --- | ---: | --- | --- | --- |"])
        for item in report["subgroups"]:
            nonzero = "，".join(_safe(c["kind"])+
                               ("("+",".join(_safe(k) for k in c["factors"][:-1])+")" if len(c["factors"]) > 1 else "")+
                               " = "+c["phase_turns"] for c in item["checks"] if c["status"] == "failed")
            kind = "对角" if item["diagonal"] else "单因子"
            lines.append(f"| {_charges(item['generator'])} | {item['order']} | {kind} | "
                         f"{labels[item['status']]} | {nonzero or '—'} |")
        lines.extend(["", "每个循环子群检查一个生成元，包含指定的连续规范混合背景。"
                      "通过这些必要条件仍可能存在一般直积群背景下的反常。"])
    elif report["task"] == "twisted":
        lines.extend([f"内部因子 {_safe(report['factor'])} 的阶为 {report['order']}，"
                      f"m = {report['m']}。中心的二阶元素等于费米子宇称，已检查全体场的奇偶电荷。", "",
                      "| 自旋指标 | 分子 | 模数 | 余数 | 相位（圈） |",
                      "| --- | ---: | ---: | ---: | ---: |"])
        for item in report["checks"]:
            values = " | ".join("未确定" if item[k] is None else str(item[k])
                                for k in ("numerator", "modulus", "value", "phase_turns"))
            lines.append(f"| {_safe(item['kind'])} | {values} |")
        lines.extend(["", "两个指标均须为零，它们可能相互关联。其余群仅计入表示维数。未检验其混合反常。",
                      "", "见 [Hsieh 式 2.49–2.50](https://arxiv.org/abs/1808.02881)。"])
    else:
        lines.extend(["IR 模型标识为 " + _safe(report["ir_model_id"]) + "。", "",
                      "残余生成元 " + _safe(report["embedding"]["ir_factor"]) + " 映至 "
                      + _charges(report["embedding"]["uv_generator"]) + "。"
                      + f"其阶为 {report['order']}，所用结构为 {_safe(report['scope']['structure'])}。", "",
                      "| 通道 | 因子 | UV 限制相位 | IR 相位 | 差（模 1） | 结论 |",
                      "| --- | --- | ---: | ---: | ---: | --- |"])
        for item in report["checks"]:
            values = " | ".join(item[k] or "未确定" for k in ("uv_phase_turns", "ir_phase_turns", "difference_turns"))
            lines.append("| "+_safe(item["kind"])+" | "+" × ".join(map(_safe, item["factors"]))+
                         " | "+values+" | "+labels[item["status"]]+" |")
        lines.extend(["", "匹配仅表示指定背景下两份费米子谱的相位相同，双方都可能非零。"
                      "未推导实际破缺真空或低能谱，未计入 Wess–Zumino 项和拓扑扇区。"])
    if report["diagnostics"]:
        lines.extend(["", "**覆盖不完整**", ""])
        lines.extend("- "+_safe(message) for message in report["diagnostics"])
    lines.extend(["", "相位单位为一整圈。完整 JSON 包含逐场分子、角色、假设和适用范围。"
                  "全局对称性有非零指标不能直接推出当前规范理论不自洽。"])


def write_markdown(report, path):
    gauge = report["task"] == "anomalies"
    topic = {"anomalies": "规范反常", "discrete": "独立循环群反常",
             "joint": "多循环群反常限制", "twisted": "扭曲自旋结构反常", "match": "残余循环子群反常匹配"}.get(report["task"], "候选全局流的混合反常")
    lines = [f"# Quantum Analysis {report['version']} · {topic}", "",
             f"模型标识 {_safe(report['model_id'])}", ""]
    if "input_report" in report:
        lines.extend(["本次检验使用上游报告中记录的输入场表。破缺后场谱需另行指定。", ""])
        if not report["input_report"]["model_id_verified"]:
            lines.extend(["**上游报告缺少模型标识，已按显式选项重新校验输入场表。**", ""])
    if report["task"] in ("discrete", "joint", "match", "twisted"):
        (_discrete if report["task"] == "discrete" else _restrictions)(lines, report)
        path = Path(path)
        path.write_text("\n".join(lines)+"\n", encoding="utf-8")
        return path
    if report["task"] == "currents":
        lines.extend(["## 目标与选取结果", "",
                      "目标场乘积为 " + " ".join(map(_safe, report["target"])) + "。", ""])
        choice = report["selected"]
        if choice is None:
            lines.append("在给定张成空间中目标恒为中性。" if report["complete"]
                         else "检验未完成，未给出所选方向。")
        else:
            summary = {
                "all_tested": "此方向的已检验规范混合项和引力混合项均为零。",
                "gauge_only": "此方向的已检验规范混合项为零，引力混合项非零。",
                "charged_only": "目标带电，但发现非零的规范混合项。",
                "partial": "仅有部分检验结果，不能判定所有相关混合项均为零。",
            }
            lines.extend([summary[choice["kind"]], "",
                          "候选流组合系数为 " + _charges(choice["coefficients"]) + "。",
                          f"目标电荷为 {choice['target_charge']}。", ""])
            _checks(lines, choice)
        if not report["complete"]:
            lines.extend(["", "**搜索或覆盖不完整**", ""])
            lines.extend("- "+_safe(d) for d in report["diagnostics"])
        for key, current in report["candidates"].items():
            lines.extend(["", f"## 候选流 {_safe(key)}", ""])
            _checks(lines, current)
    else:
        _checks(lines, report)
    lines.extend(["", "## 适用范围", "",
                  "按四维手征费米子计算，左手 Weyl 取正号，右手取负号，Dirac 展开为两个左手载体。"
                  "计入味重数和旁观表示维数。SU(N) 基本表示的二次指标为 1/2，N ≥ 3 时三次指标为 1。"])
    if gauge:
        lines.append("包括适用的连续规范、引力混合系数及普通 SU(2) 和 Sp 的 Witten 模二检验。"
                     "未加入其他抵消扇区。")
    else:
        lines.append("只检查一次全局流插入与两个连续规范流或引力的混合项。"
                     "全局流的非零混合系数不能直接判为规范理论自相矛盾。"
                     "未检验经典作用量和真空是否保持该流，未判断全阶保护或该流能否规范化。")
    lines.append("未完整检验任意离散规范群的反常、整体群商或非自旋流形。")
    path = Path(path)
    path.write_text("\n".join(lines)+"\n", encoding="utf-8")
    return path
