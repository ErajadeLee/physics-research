# Physics Research

[English](README.md) · [科学基准](docs/benchmarks.md) · [报告接口](physics_dispatch/REPORTING.md) · [发布清单](docs/release.md)

Physics Research 从粒子物理模型的场表出发，在本地推导相互作用、检验反常、计算质量谱、生成一圈重整化群方程并分析真空。研究者可以独立使用 Python 命令行，也可以由 AI 规划检验、解释结果并提出后续问题。

**当前为本地候选版 1.1.0rc1，项目许可证待定。** 请在考虑分发前阅读[许可说明](LICENSING.md)和[第三方依赖说明](THIRD_PARTY.md)。

## 第一次运行

请在仓库根目录使用 Python 3.10 或更高版本。建议使用独立的虚拟环境，避免与旧版独立模块混装。

```sh
python -m venv .venv
```

Windows PowerShell 使用 `.\.venv\Scripts\Activate.ps1` 激活，Linux 和 macOS 使用 `. .venv/bin/activate`。以下命令安装全部五个模块以及 NumPy、SymPy 和 mpmath。安装可能需要访问软件源，之后计算与报告校验可以离线执行，无需 API 密钥。

```sh
python -m pip install .
python -I -B -X utf8 skills/physics-research/scripts/physics.py doctor
python -m physics_dispatch plan gauge --example sm-gauge
python -m physics_dispatch run gauge --example sm-gauge --full
```

在三代标准模型示例中，取 $Y_H=1/2$ 和 $16\pi^2\,dg_i/d\ln\mu=b_i g_i^3$，应得到 $(b_3,b_2,b_Y)=(-7,-19/6,41/6)$。`gauge` 生成方程。数值演化需要 `running`、初值和尺度区间。运行 `python -m physics_dispatch catalog` 可查看 33 项任务与 18 个示例。

[有限群目录](physics_core/data/PROVENANCE.md)是可选外部输入，候选版没有附带这份数据。快速入门、基本循环群和四项科学基准均可独立运行。

## 从计划到报告

随附的[研究约定](examples/sm-check.json)只检验规范反常和一圈规范系数。预览计划不会调用物理求解器。每次导出请使用新的目录。

```sh
python -m physics_dispatch report --inputs examples/sm-check.json --plan-only
python -m physics_dispatch report --inputs examples/sm-check.json --out research/sm-check
python -m physics_dispatch report-verify research/sm-check
```

在输出目录打开 `report.html` 或 `report.md`。`report.json` 给出问题覆盖和物理判断，`evidence/E*.json` 保存完整输入与各阶段计算。`replay.json` 可用于重新计算。`environment.json` 记录版本、依赖、平台和计算代码摘要。

校验通过说明文件与证据记录一致。仍需检查物理判据、对照是否充分及数值是否收敛。例如，符号质量矩阵可以推导完成，但驻点条件仍未确定。出现负模时不能直接用实一圈势排序。RG 尺度不能直接解释为温度。

## 模块与适用范围

| 研究问题 | 入口 | 还需注意 |
| --- | --- | --- |
| 模型允许哪些相互作用 | [经典模型](model_analysis/README.md) | 允许的耦合仍可为零 |
| 规范反常是否抵消 | [量子分析](quantum_analysis/README.md) | 只对已检验通道下结论 |
| 怎样得到质量谱和混合矩阵 | [树级谱](model_analysis/SPECTRUM.md) | 需要破缺背景，数值旋转还需参数点 |
| 怎样演化耦合 | [一圈 RGE](physics_rge/README.md) | 需参数绑定和初值，阈值映射由用户提供 |
| 真空是否稳定 | [真空研究算例](model_analysis/ST_POINT.md) | 区分局部候选、受限方向和全局证明 |
| 怎样复用与核对输入 | [数学核心](physics_core/README.md)、[计算调度](physics_dispatch/README.md) | 核对同一场表、参数点、基底、单位和尺度 |

这些计算可以为唯象学提供上游信息。当前没有一般振幅、衰变率、自动 Wilson 系数匹配、实验似然或经过验证的事件生成器模型。

## AI 辅助与开发验证

参阅 [Codex 技能和 MCP 配置](docs/skill.md)。报告会话默认使用严格模式，建议显式列出 `tasks` 和 `required_controls`。省略 `tasks` 时，场表和已提供的任务输入共同决定必答问题。执行前检查 `planned_actions`。只有用户明确授权时才使用探索模式。普通四工具接口不绑定研究约定。

本地计算无需模型服务。使用外部 AI 客户端前，先核对其数据处理设置。研究建议应与实际证据分开呈现。

```sh
python -B benchmarks/check.py
python -B -m unittest discover -s tests
```

完整测试中的 C99 加速核检验需要 GCC 或 Clang，常规计算可以回退到 Python。未配置外部数据时，仅跳过依赖该目录的测试。详见[科学基准和中英 AI 评测](docs/benchmarks.md)与[开发说明](CONTRIBUTING.md)。
