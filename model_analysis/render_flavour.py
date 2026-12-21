"""Chinese overview for a machine-checkable flavour analysis."""
from pathlib import Path

from .render_symmetries import _table, _text


def _summary(item):
    return [item["dimension"], item["center_dimension"], item["derived_dimension"],
            item["lie_algebra"], "是" if item["non_abelian"] else "否"]


def _entries(matrix):
    return "，".join(f"({i},{j})={x}" for i, row in enumerate(matrix)
                     for j, x in enumerate(row) if x != "0")


def write_flavour_markdown(report, destination):
    title = _text(report["structured_input"].get("name", "场模型"))
    lines = [f"# {title} 的味旋转与连续对称性", "",
             "Model Analysis " + report["version"] + " · 四维经典作用量", ""]
    if report["status"] != "complete":
        lines.extend(["**计算未完成，暂不判断对称性。**", ""])
        lines.extend(_text(x) for x in report["diagnostics"])
    else:
        c, a, v, rotation = (report[k] for k in ("constraints", "action", "vacuum", "rotation"))
        fixed = c["interpretation"] == "fixed_coefficients"
        if fixed:
            lines.extend(["已在指定的精确耦合点求解。", ""])
        else:
            lines.extend(["要求同一组生成元对所有独立实参数同时成立。特定参数点还可能保留其他生成元。", ""])
        lines.extend([f"动能允许 {c['columns']} 个方向。作用量约束的实秩为 {c['rank']}，"
                      f"扣除 {a['gauge_dimension']} 个独立规范相位后，保留 {a['dimension']} 个方向。", ""])
        rows = [["作用量", *_summary(a)]]
        if v is not None:
            rows.append(["指定背景", *_summary(v)])
        _table(lines, ["对象", "维数", "中心维数", "导出代数维数", "李代数", "非阿贝尔"], rows)
        if v is not None:
            b = v["background"]
            lines.extend([f"指定背景下，所选代表中有 {b['direct_dimension']} 个独立方向直接保留，"
                          f"另有 {b['compensated_dimension']} 个方向依靠规范补偿保留。"
                          f"未破缺的规范李代数维数为 {b['unbroken_gauge_dimension']}。"
                          "未检查背景的驻点与极小值条件。", ""])
        else:
            lines.extend(["未指定 VEV，未检查真空稳定子。", ""])
        if "parameter_count" in c:
            count = c["parameter_count"]
            lo, hi = count["local_real_parameters_after_basis_changes_bounds"]
            estimate = str(lo) if lo == hi else f"{lo} 至 {hi}"
            lines.extend([f"一般相互作用含 {c['real_local_coefficients']} 个实系数。"
                          f"扣除一般参数点上的换基自由度后，局域相互作用的独立实参数数目为 {estimate}。"
                          "不计规范耦合和真空能，区间表示尚未得到唯一计数。", ""])
        lines.extend(["## 可混合的场", ""])
        _table(lines, ["块 ID", "动能变换群", "按矩阵顺序排列的味分量"],
               ((b["id"], b["group"], "、".join(f"{f}[{i}]" for f, i in b["members"]))
                for b in report["blocks"]))
        if report["matrices"]:
            lines.extend(["## 给定的质量与 Yukawa 矩阵", ""])
            _table(lines, ["场顺序", "秩", "判定条件"],
                   ((" ".join(m["factors"]), m["rank"], "一般参数值" if m["rank_kind"] == "generic"
                     else "固定参数值") for m in report["matrices"]))
        lines.extend(["## 生成元", "", "下标从 0 开始，表中仅列出非零矩阵元。", ""])
        _table(lines, ["对象", "序号", "矩阵元"],
               ((label, i, _entries(g)) for label, item in [("作用量", a), ("指定背景", v)]
                if item is not None for i, g in enumerate(item["generators"])), limit=24)
        if not a["dimension"]:
            lines.extend(["扣除规范冗余后没有连续味生成元。", ""])
        if a["structure_constants"]:
            lines.extend(["结构常数按 [Xi,Xj] = Σk fijk Xk 记录，只列 i < j 的非零项。", ""])
            _table(lines, ["i", "j", "k", "fijk"],
                   ((e["i"], e["j"], e["k"], e["value"]) for e in a["structure_constants"]), limit=24)
        if rotation is not None:
            lines.extend(["## 有限换基", "", "按旧场 = U × 新场变换。算符重建、逆变换和生成元检验通过。", "",
                          "该变换保持给定作用量。" if rotation["preserves_action"]
                          else "该变换改变了基底中的耦合系数。", ""])
            _table(lines, ["系数", "原基底", "新基底"],
                   ((k, x, rotation["parameters"][k]) for k, x in report["parameters"].items()
                    if x != "0" or rotation["parameters"][k] != "0"))
        lines.extend(["## 适用范围", "", "只考虑与全部已声明群作用对易的味变换，复场按酉变换，实标量按正交变换。"
                      "已声明的全局相位保留在结果中。未检验场与共轭场的额外混合、广义 CP、"
                      "不连通变换、整体群商、量子反常或全阶辐射稳定性。完整矩阵和系数见同目录 JSON。", ""])
    target = Path(destination)
    target.write_text("\n".join(lines)+"\n", encoding="utf-8")
    return target
