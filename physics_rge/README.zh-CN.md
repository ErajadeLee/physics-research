# Physics RGE 0.3.0

[English](README.md)

[thresholds](THRESHOLDS.zh-CN.md) 支持用户指定阈值、不同参数表和显式匹配映射。多代复 Yukawa 的一圈生成示例见 [MATTER](MATTER.zh-CN.md)。

新增 [events](EVENTS.zh-CN.md)，可在已到达的对数尺度区间中定位监测多项式的零点。

独立的一圈重整化群计算引擎。只依赖 Physics Core 0.7.0 的模型、群论和代数接口。Python 3.10+，符号生成和积分另需 SymPy 1.13 或 1.14。无需安装另两个分析程序、Wolfram、PyR@TE 或 RGBeta。

| 命令 | 输入与产物 | 说明 |
| --- | --- | --- |
| `gauge` | 场表 → 规范耦合、逐场贡献、多个 U(1) 的混合矩阵 | [表示、指标和基底](GAUGE.zh-CN.md) |
| `matter` | 作用量 → 标量、Weyl 质量、Yukawa 和规范耦合的联合方程 | [假设、公式和投影](MATTER.zh-CN.md) |
| `rg-stability` | 生成或提供的多项式流与指定等式 → 闭合证明、反例或未判定 | [稳定性检验](RG_STABILITY.zh-CN.md) |
| `evolve` | 完整实变量流与有边界的初值问题 → 轨迹、误差控制和终止原因 | [数值算法](EVOLUTION.zh-CN.md) |

在源码根目录使用以下命令。无编译器时可用 `--backend python`，放在子命令前面。

```powershell
python -m physics_rge gauge --model physics_rge/examples/gauge_sm.json
python -m physics_rge matter --config physics_rge/examples/matter_yukawa.json
$a = python -m model_analysis export-rge --model model_analysis/examples/sm_fields.json --config model_analysis/examples/rg_sm_top.json | ConvertFrom-Json
$b = python -m physics_rge matter --action $a.report_json | ConvertFrom-Json
python -m physics_rge evolve --config physics_rge/examples/run_sm_top.json --system $b.report_json
```

`--system` 接收生成报告的 JSON。引擎检查摘要和重复字段，拒绝冲突参数、部分方程和已修改的方程。摘要用于检测内容错配，请自行确认上游来源可信。直接提供方程时，已有给定流接口仍可用。微分算子默认采用 $D=(4\pi)^2 d/d\ln\mu$，自动生成限一圈，每段的活跃场固定。跨阈值演化用 thresholds 接收给定的匹配关系。

Python 用 `generate_gauge(model, config)` 或 `generate_matter(config, action=report)` 得到报告。`attach_system(options, report)` 的返回值可直接交给 `evolve` 或 `analyze_rg_stability`。只有规范任务支持多 U(1)。完整联合方程的覆盖范围取决于组件作用量、投影和资源预算。
