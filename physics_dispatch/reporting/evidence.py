# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Conservative, task-specific readings of trusted local physics_run receipts.

Only selected values are displayed. Paths always refer to the *full* receipt,
never to a shortened copy of the data or to an LLM's account of a calculation.
"""
from copy import deepcopy
import json


def _outcome(task, status, summary, reports):
    """Execution status is independent of the sign of a physical test."""
    if status in ("error", "needs_input"):
        return status, "not_evaluated"
    if status == "stopped":
        return "stopped", "undetermined"
    if status == "symbolic":
        return "complete", "conditional"
    if task == "chains" and status == "not_found":
        return "complete", "undetermined"
    # Previously exported receipts lack the discrete residue view. Preserve
    # their original verdict when reconstructing a verified report.
    partial_evidence = task == "evidence" and status == "partial" and "discrete_residues" in summary
    if not partial_evidence and status not in ("complete", "found", "passed", "failed", "closed", "violated", "empty"):
        return "partial", "undetermined"
    execution = "partial" if partial_evidence or summary.get("complete") is False else "complete"
    if task == "anomalies":
        if status == "failed":
            return execution, "refuted"
        checks = reports.get("quantum.anomalies", summary).get("checks")
        return execution, "supported" if status == "passed" and checks else "undetermined"
    if task == "evidence":
        joint = reports.get("quantum.evidence", summary)
        outcomes = {joint.get(k) for k in ("current_status", "classical_status", "rg_status")}
        # A purely discrete model can have an empty continuous channel list.
        # Its vacuous pass is not independent support against a counterexample.
        if ("discrete_residues" not in joint or joint.get("anomaly_status") != "passed"
                or joint.get("anomalies", {}).get("checks") != []):
            outcomes.add(joint.get("anomaly_status"))
        outcomes.update(joint.get("discrete_status", {}).values())
        positive = outcomes.intersection({"passed", "protected", "closed"})
        negative = outcomes.intersection({"failed", "violated"})
        if negative and positive:
            return execution, "mixed"
        if negative:
            return execution, "refuted"
        if partial_evidence or outcomes - {None, "not_requested", "passed", "protected", "closed"}:
            return execution, "undetermined"
        return execution, "computed"
    if task == "rg-stability":
        return execution, {"closed": "supported", "violated": "refuted"}.get(status, "undetermined")
    if task == "protection":
        return execution, {"protected": "supported", "partly_protected": "conditional",
                           "identity": "computed"}.get(summary.get("verdict"), "undetermined")
    if task == "chains" and status == "found":
        return execution, "supported"
    return execution, "computed"


def evaluate(receipt):
    """Extract bilingual evidence and limits without changing the source receipt."""
    task, status = receipt["task"], receipt["status"]
    s, reports = receipt.get("summary", {}), receipt.get("reports", {})
    execution, verdict = _outcome(task, status, s, reports)
    observations, limits, diagnostics = [], [], []

    def lookup(path):
        # All components are fixed field names or integer indices, never user keys.
        value = receipt
        for key in path[1:].split("/"):
            if isinstance(value, list) and key.isdecimal() and int(key) < len(value):
                value = value[int(key)]
            elif isinstance(value, dict) and key in value:
                value = value[key]
            else:
                return
        return value

    def show(path, zh, en, unit=None):
        path = path if path.startswith("/") else "/summary/" + path
        value = lookup(path)
        if value is None:
            return
        if len(json.dumps(value, ensure_ascii=False)) > 1024:
            diagnostics.append(f"See the full receipt for the large field {path}.")
            return
        row = dict(path=path, value=deepcopy(value), label_en=en, label_zh=zh)
        if unit:
            row["unit"] = unit
        observations.append(row)

    def limit(zh, en):
        limits.append(dict(en=en, zh=zh))

    def channels(path, zh, en):
        checks = lookup(path) or []
        # Record exact coefficients, keeping failed channels visible ahead of zeros.
        order = sorted(range(len(checks)), key=lambda i: checks[i]["status"] == "passed")
        for i in order[:12]:
            check = checks[i]
            channel = f"{check['kind']} ({', '.join(check['factors'])})"
            field = "value" if check.get("value") is not None else "status"
            show(f"{path}/{i}/{field}", f"{zh} {channel}", f"{en} {channel}")
        if len(checks) > 12:
            limit(f"{zh}只列出 12/{len(checks)} 个通道。完整结果见回执。",
                  f"Showing 12/{len(checks)} {en.lower()} channels. See the full receipt for all results.")

    for stage, data in reports.items():
        diagnostics.extend(f"{stage} / {d}" for d in data.get("diagnostics", []))
    for data in (s, s.get("scan", {})):
        for item in data.get("diagnostics", []):
            if not any(msg.endswith(" / " + str(item)) for msg in diagnostics):
                diagnostics.append(str(item))

    if status == "error":
        diagnostics.append(str(s.get("message", s.get("error", "Calculation failed."))))
    if execution != "complete":
        limit("仅已完成的步骤可提供证据。缺失或中断本身不能排除物理假设。",
              "Only completed steps provide evidence. Missing inputs or interrupted calculations alone cannot exclude a hypothesis.")
    show("reason", "判定或终止原因", "Reason for the decision or stop")
    if s.get("truncated"):
        limit("调度摘要已删节，完整数据见分步回执。",
              "The dispatch summary is abridged. Consult the full stage reports.")

    if task == "inspect":
        show("model_id", "模型标识", "Model identifier")
        show("model/name", "模型名称", "Model name")
    elif task == "lagrangian":
        show("local_terms_count", "局域项数", "Local term count")
        show("/reports/model.lagrangian/coverage/interaction_count/complete", "枚举完整性", "Enumeration complete")
        terms = reports.get("model.lagrangian", {}).get("local_terms", [])
        for i, term in enumerate(terms[:12]):
            name = f"{term['coefficient']} ({term['kind']})"
            show(f"/reports/model.lagrangian/local_terms/{i}/factors", f"{name} 场组合", f"{name} fields")
        if len(terms) > 12:
            limit(f"列出前 12/{len(terms)} 项。全部收缩和归一化见回执。",
                  f"Showing 12/{len(terms)} terms. The receipt contains all contractions and normalizations.")
        limit("限所选场表中四维经典可重整作用量。", "Four-dimensional classical renormalizable action for the given fields.")
    elif task == "break":
        show("/reports/model.break_model/residual_symmetry/continuous/dimension", "残余连续群维数", "Residual continuous dimension")
        limit("指定背景还需检验驻点与稳定性。", "The proposed background still needs stationarity and stability checks.")
    elif task == "spectrum":
        show("/reports/model.spectrum/stationarity/status", "驻点条件", "Stationarity")
        show("/reports/model.spectrum/vacuum_assessment/status", "局部曲率检验", "Local curvature test")
        show("/reports/model.spectrum/mass_basis/scalar/mass_squared", "标量质量平方", "Scalar squared masses")
        show("/reports/model.spectrum/mass_basis/gauge/mass_squared", "规范玻色子质量平方", "Gauge boson squared masses")
        show("/reports/model.spectrum/mass_basis/fermion/masses", "费米子质量", "Fermion masses")
        limit("仅给定背景的树级结论，未求极点质量。", "Tree level at the specified background. Pole masses were not computed.")
    elif task == "chains":
        show("chains_count", "候选链数", "Candidate chain count")
        show("/reports/model.chains/search_coverage/limits_reached", "触及搜索上限", "Search limits reached")
        limit("只检验嵌入和场内容的相容性。有限搜索未找到链不能排除其他路径。",
              "Checks embedding and field compatibility. A bounded search cannot rule out paths it did not find.")
    elif task == "parameter-count":
        for key, zh, en in (("real_parameters", "实参数", "Real parameters"), ("orbit_dimension", "轨道维数", "Orbit dimension"),
                            ("physical_parameters", "独立参数", "Independent parameters"),
                            ("physical_parameters_bounds", "参数数目上下界", "Parameter count bounds")):
            show("/reports/model.parameter_count/" + key, zh, en)
        limit("只计入所选扇区与允许换基群。", "Only the chosen sectors and allowed basis transformations enter the count.")
    elif task in ("classify-cp", "protection"):
        show("verdict", "经典判据", "Classical verdict")
        show("minimum/status", "最低点证据", "Minimum certificate")
        show("minimum/value", "势能", "Potential")
        show("/reports/model.classify_cp/action_cp_invariant", "作用量 CP 不变", "Action CP invariant")
        show("/reports/model.classify_cp/vacuum_cp_invariant", "背景 CP 不变", "Background CP invariant")
        show("/reports/model.protection/dimension_gain", "对称性维数增量", "Symmetry dimension gain")
        show("/reports/model.protection/enforced_relations", "对称性要求的关系", "Enforced relations")
        limit("仅限所选参数族的经典检验。", "Classical test for the specified parameter family only.")
    elif task == "spurions":
        show("/reports/model.spurions/targets/0/id", "首个目标", "First target")
        show("/reports/model.spurions/targets/0/action/minimum_degree", "首个目标的最低次数", "First target minimum degree")
        limit("选择定则只给出次数下界，不能推断实际振幅非零。",
              "Selection rules bound the degree from below. They cannot establish a nonzero amplitude.")
    elif task in ("vacuum-stability", "inert-vacuum", "orthant2"):
        show("bounded_from_below", "有下界", "Bounded below")
        show("global_minimum/value", "全局最低值", "Global minimum value")
        show("minimum", "最低值", "Minimum")
        show("minima", "最低点", "Minima")
        show("phase", "树级相", "Tree phase")
        show("parity", "规范轨道上的宇称", "Parity modulo gauge")
        if task != "orthant2":
            limit("只检验给定参数的经典势。", "Classical potential at the given parameters only.")
    elif task in ("anomalies", "evidence"):
        if task == "anomalies":
            show("/status", "规范反常检验", "Gauge anomaly test")
            checks = "/reports/quantum.anomalies/checks"
        else:
            if s.get("discrete_status"):
                show("anomaly_status", "连续规范反常检验", "Continuous gauge anomaly test")
            else:
                show("anomaly_status", "规范反常检验", "Gauge anomaly test")
            show("current_status", "全局流检验", "Global current test")
            show("classical_status", "经典保护", "Classical protection")
            show("rg_status", "固定阶演化", "Fixed-order running")
            show("/reports/quantum.evidence/discrete_status", "离散反常", "Discrete anomalies")
            residues = s.get("discrete_residues", [])
            for i, row in enumerate(residues):
                path = f"discrete_residues/{i}"
                channel = f"{row['kind']} ({', '.join(row['factors'])})"
                role = "规范" if row["role"] == "gauge" else "全局"
                label = f"{row['role'].capitalize()} {channel}"
                if row["value"] is None:
                    show(path + "/status", f"{role} {channel} 检验", label + " check")
                else:
                    show(path + "/value", f"{role} {channel} 余数", label + " residue", f"mod {row['modulus']}")
                if row["status"] == "failed":
                    show(path + "/phase_turns", f"{role} {channel} 相位（圈）", label + " phase in turns")
            count = s.get("discrete_channel_count", 0)
            if count > len(residues):
                limit(f"只列出 {len(residues)}/{count} 个离散通道，完整数据见回执。",
                      f"Showing {len(residues)}/{count} discrete channels. See the full receipt for all checks.")
            if residues:
                limit("逐因子检验不覆盖联合离散背景。即便覆盖不完整，非零余数仍能否定对应检验。"
                      "全局因子的反常可能阻碍将该对称性规范化。",
                      "Individual checks exclude joint discrete backgrounds. A nonzero residue remains a failed "
                      "check even with partial coverage. A global anomaly can obstruct gauging that symmetry.")
            current = reports.get("quantum.evidence", {}).get("currents") or {}
            selected = "/reports/quantum.evidence/currents" + ("/selected" if "selected" in current else "")
            show(selected + "/coefficients", "流的线性组合", "Current coefficients")
            show(selected + "/target_charge", "目标荷", "Target charge")
            channels(selected + "/checks", "全局流", "Global current")
            checks = "/reports/quantum.evidence/anomalies/checks"
        channels(checks, "规范反常", "Gauge anomaly")
        limit("仅限所检通道。全局流的混合反常与原规范群的一致性须分别判断。",
              "Only tested channels are covered. Mixed anomalies of global currents and gauge consistency are separate tests.")
        if task == "evidence":
            limit("候选流未必是经典保护生成元。给定阶的 RG 结果不能推出全阶保护。",
                  "The candidate current need not be the classical protecting generator. Fixed-order RG tests cannot establish all-orders protection.")
    elif task == "rg-stability":
        show("invariant", "参数关系保持", "Invariant relation")
        show("real_status", "实参数域", "Real locus")
        show("counterexample", "反例", "Counterexample")
        show("/reports/rge.rg-stability/loop_order", "圈阶", "Loop order")
        show("/reports/rge.rg-stability/witness", "实解示例", "Real witness")
        show("/reports/rge.rg-stability/missing_beta", "缺失的 β 函数", "Missing beta functions")
        limit("仅限给定基底、有效理论和圈阶，无法确立全阶性质。",
              "Limited to the supplied basis, effective theory and loop order. No all-orders conclusion.")
    elif task in ("gauge", "matter", "ungauged", "export-rge"):
        show("coefficients", "一圈规范系数", "One-loop gauge coefficients")
        show("abelian/b_matrix", "阿贝尔系数矩阵", "Abelian coefficient matrix")
        show("equation_count", "方程数", "Equation count")
        show("projection/unmatched", "未匹配分量数", "Unmatched components")
        show("projection/rank", "投影秩", "Projection rank")
        show("action_id", "作用量标识", "Action identifier")
        if task != "export-rge":
            limit("一圈方程的闭合性与参数关系的不变性须分别检验。",
                  "One-loop operator closure and invariance of a parameter relation require separate checks.")
    elif task in ("evolve", "events", "running", "thresholds"):
        show("/inputs/config/mu_start", "初始尺度", "Starting scale")
        show("final/mu", "实际到达尺度", "Scale reached")
        show("final/values", "终点参数", "Final parameters")
        show("events_count", "事件数", "Event count")
        for i in range(min(8, len(s.get("events", [])))):
            show(f"events/{i}", "数值事件", "Numerical event")
        show("matches", "给定匹配", "Supplied matching steps")
        if s.get("events_count") is not None:
            limit("至多列出前八个事件。采样可能遗漏相切或多次过零。",
                  "At most eight events are shown. Sampling may miss tangencies or multiple crossings.")
        limit("只报告实际覆盖的区间，尺度沿用输入单位。重整化尺度不能用于推断热历史。",
              "Only the reached interval is covered in the input units. RG scales do not determine a thermal history.")
    elif task == "ma-parity":
        show("operator_basis", "一圈算符闭合", "One-loop operator closure")
        show("gauge_anomalies", "规范反常检验", "Gauge anomaly test")
        show("mass_beta", "奇双重态质量平方 β 函数", "Odd doublet mass-squared beta function")
        show("lambda5_zero", "λ₅ 零值条件", "Zero λ₅ condition")
        show("lambda4_zero/one_loop", "λ₄ 零值条件", "Zero λ₄ at one loop")
        show("/inputs/running/mu_start", "初始尺度", "Starting scale", "GeV")
        show("reached/mu", "实际到达尺度", "Scale reached", "GeV")
        show("scan/samples", "采样点数", "Sample count")
        show("scan/broken_samples", "树级破缺样本数", "Broken tree-level samples")
        show("scan/sampled_phases", "树级相", "Sampled tree phases")
        scan = s.get("scan", {})
        for i in range(min(len(scan.get("changes", [])), 8)):
            show(f"scan/changes/{i}/bracket", "相邻变化区间", "Sampled change bracket", "GeV")
        show("scan/event_count", "过零事件数", "Zero-crossing event count")
        for i, event in enumerate(scan.get("events", [])[:6]):
            if event.get("physical_branch_exists") and event.get("status") == "located":
                name = event["name"]
                show(f"scan/events/{i}/mu", f"{name} 过零尺度", f"{name} crossing scale", "GeV")
                show(f"scan/events/{i}/min_inert_odd_m2", "最轻奇模质量平方", "Lightest odd mass squared", "GeV²")
                show(f"scan/events/{i}/tree_phase_at_estimate", "过零估计处树级相", "Tree phase near crossing")
        if scan.get("event_count", 0):
            limit("只展示前六个事件中已定位且物理分支存在的过零点，采样可能遗漏相切或多次过零。",
                  "Only located crossings on valid branches among the first six events are shown. Sampling may miss tangencies or multiple crossings.")
        show("scan/cw_requested", "已请求一圈比较", "Loop comparison requested")
        for i in range(min(4, len(scan.get("cw", [])))):
            show(f"scan/cw/{i}", "固定背景一圈诊断", "Fixed-background loop diagnostic")
        if len(scan.get("cw", [])) > 4:
            limit("只列出前四个一圈诊断。", "Only the first four loop diagnostics are shown.")
        limit("单个活跃 N 的实参数模型。质量变号不能判定宇称破缺。树级最低点与固定背景一圈比较均未确定物理真空或热历史。",
              "Real parameters with one active N. Mass sign changes cannot establish parity breaking. Sampled tree minima do not determine the physical vacuum or thermal history.")
    elif task in ("vacuum-study", "component-vacuum", "radiative-vacuum", "background-spectrum", "coleman-weinberg"):
        unit = "GeV" if receipt.get("example") in ("st-vacuum", "st-tree", "st-loop", "st-spectrum") else None
        if unit is None:
            limit("所有有量纲的量沿用输入单位。", "Dimensionful results use the units of the inputs.")
        if task in ("vacuum-study", "component-vacuum"):
            tree = "tree/" if task == "vacuum-study" else ""
            show(tree + "best/background", "树级候选", "Tree candidate", unit)
            show(tree + "best/parity", "树级标量宇称", "Tree scalar parity")
            show(tree + "best/parity_witness", "树级宇称判据", "Tree parity witness")
            show(tree + "best/non_gauge_zero_modes", "非规范零模数", "Non-gauge zero modes")
            show("/reports/model.component_vacuum/best/scalar_m2", "树级候选的全空间曲率", "Full tree curvatures", "GeV²" if unit else None)
            show("global_certified", "全局证明", "Global certificate")
            limit("数值树级搜索只给局部候选，零模需另检验。", "Numerical tree searches find local candidates. Zero modes require separate checks.")
        if task == "background-spectrum":
            show("background", "标量背景", "Background", unit)
            show("scalar_m2", "标量质量平方", "Scalar squared masses", "GeV²" if unit else None)
            show("weyl_m2", "外尔费米子质量平方", "Weyl squared masses", "GeV²" if unit else None)
            show("vector_m2", "矢量玻色子质量平方", "Vector squared masses", "GeV²" if unit else None)
            limit("单点质量谱不能证明背景为真空。", "A spectrum at one point cannot establish a vacuum.")
        if task == "coleman-weinberg":
            show("/reports/quantum.cw/mu", "固定尺度", "Fixed scale", unit)
            show("comparison", "固定背景比较", "Fixed-background comparisons")
            limit("只比较给定背景，未重新极小化。", "Fixed backgrounds only. No minimization was performed.")
        if task in ("vacuum-study", "radiative-vacuum"):
            loop = "loop/" if task == "vacuum-study" else ""
            show(loop + "scale", "一圈尺度", "Loop scale", unit)
            show(loop + "varied_indices", "变化坐标", "Varied coordinates")
            show(loop + "best/background", "一圈局部候选", "Local one-loop candidate", unit)
            show(loop + "best/curvature_eigenvalues", "变化方向的一圈曲率", "Loop curvatures in varied coordinates", "GeV²" if unit else None)
            show(loop + "real_part_only/tachyonic", "仅实部诊断的负模", "Negative modes in real-part diagnostics")
            show("precision_check/agreed", "精度复核一致", "Precision check agreement")
            show("loop_parity", "一圈宇称", "One-loop parity")
            show("running_applied", "已应用参数演化", "Running applied")
            show("fixed_input_scale/scale", "固定参数对照尺度", "Fixed-input comparison scale", unit)
            show("fixed_input_scale/real_part_only/tachyonic", "对照点负模", "Comparison negative modes")
            limit("固定输入的一圈局部搜索只检验变化方向，未确定全局真空或一圈宇称。改变固定输入下的尺度不包含 RG 演化。",
                  "Local one-loop tests cover only the varied coordinates. Global minima and one-loop parity remain open. Changing scale at fixed inputs applies no RG running.")
    elif task in ("contract", "real-solve", "quadratic-box", "differential"):
        show("result", "缩并结果", "Contraction")
        show("real_status", "实解状态", "Real solutions")
        show("solutions", "实解", "Real solutions")
        show("best/value", "候选值", "Candidate value")
        show("certificate/global", "已证明全局最优", "Certified global optimum")
        show("/reports/core.analyze_differential/ideal_closed", "理想闭合", "Ideal closure")
        show("counterexample", "反例", "Counterexample")

    if task in ("ma-parity", "vacuum-study", "radiative-vacuum", "coleman-weinberg"):
        limit("零温一圈比较采用 Landau 规范和 MS-bar 方案。有负模的背景不能按实势能排序。",
              "Zero-temperature one-loop comparisons use Landau gauge and MS-bar. Exclude backgrounds with negative modes from real-potential rankings.")
    if not observations:
        show("/status", "原始任务状态", "Raw task status")
    return dict(execution=execution, verdict=verdict, observations=observations,
                limits=limits, diagnostics=list(dict.fromkeys(diagnostics)))
