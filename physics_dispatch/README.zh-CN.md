# Physics Dispatch

[English](README.md)

本目录是独立应用层。四个计算包保持各自的 Python API 与命令行。调度层负责分配任务、检查输入、传递结果、追加计算和记录证据。离线命令不选择实验约束，也不上传模型参数。外部客户端接入另见下文。

## 快速开始

### 使用 Codex 技能 ZIP

`SKILL.md` 指导 Codex 规划和解释结果。`PhysicsResearch-Codex-1.1.0rc7.zip` 中的 `scripts/suite/` 包含调度器和四个计算模块，`scripts/vendor/` 包含 SymPy 1.14.0 和 mpmath 1.3.0。宿主环境提供 Python 3.10+ 和 NumPy `>=1.24,<3`。

将 ZIP 解压到空目录，保留完整的 `physics-research/` 文件夹。若已安装旧版，请先将其移到所有技能搜索目录之外备份，不要合并。确认新版的指令文件位于 Windows 的 `$HOME\.codex\skills\physics-research\SKILL.md` 或 macOS 和 Linux 的 `$HOME/.agents/skills/physics-research/SKILL.md`，然后重启 Codex。若 Codex 运行环境兼容，即可直接使用，无需输入 Python 命令、使用 pip、安装 wheel 或从源码构建。计算可离线执行，AI 客户端本身可能需要联网。

如需自检，在 Windows PowerShell 中运行

```powershell
& "$HOME\.codex\skills\physics-research\scripts\physics.ps1" doctor
```

在 macOS 或 Linux 中运行

```sh
sh "$HOME/.agents/skills/physics-research/scripts/physics.sh" doctor
```

若没有找到兼容环境，可用 `PHYSICS_PYTHON` 指定已有且包含 NumPy 的解释器，或单独准备 Python 和 NumPy。要通过技能运行下方示例，请将自检命令中的 `doctor` 换成示例中 `python -m physics_dispatch` 后面的参数。

### 独立运行 Python 计算包

在 Python 3.10+ 虚拟环境中安装下载的 wheel，或在源码仓库根目录执行 `python -m pip install .`。安装程序会处理 NumPy、SymPy 和 mpmath。以下示例无需 AI 客户端或密钥。

```sh
python -m physics_dispatch catalog
python -m physics_dispatch plan gauge --example sm-gauge
python -m physics_dispatch run gauge --example sm-gauge --full
```

研究报告默认导出英文页面，中文使用 `report --language zh`，双语使用 `report --language both`。详见[报告说明](REPORTING.zh-CN.md)。

### 三种输入文件

`report --model fields.json` 直接读取场表。`plan gauge --inputs gauge.json` 和 `run gauge --inputs gauge.json` 读取以 `model` 为键、场表为值的任务输入。`report --inputs` 读取含模型及约定任务的研究约定。预检通过后仍需独立核对场表示。

离散反常任务 `evidence` 使用 `config.discrete` 指定单个因子 ID 的列表。部分覆盖、余数和独立联合检验命令见[离散反常检验](REPORTING.zh-CN.md#离散反常检验)。

## 如何在对话中使用

安装技能后，在 Codex 中打开自己的研究项目并使用自然语言提出问题。也可选择 [本地 MCP](MCP.zh-CN.md) 或为有 API 的应用使用 [GPT Responses 接口](RESPONSES.zh-CN.md)。普通网页对话需要工作区访问权或相应的工具连接才能实际执行本地代码。应用端的 GPT 模式只在显式调用后才会联系远端。

> 用随包 Ma 示例检验 Z₂。区分质量参数过零与真空破缺。分别关闭 yN 和 MN 做对照，如果发生相位变化请加密采样并检查一圈势能能否比较。

> 读取我给的 SU(5) 场表，先规范化模型，再检查连续规范反常和一圈规范耦合。缺参数时列出可以先完成的部分。

## 从模型定义到研究报告 · From a model to a research report

[报告规划器](REPORTING.zh-CN.md)根据场表和任务清单列出必答问题、可选分支与缺失输入。报告会话默认采用严格模式，Agent 只能规划和执行约定任务及列明的对照。研究者可要求双语物理解读，也可明确授权探索模式。主程序根据本地计算记录生成证据表，单独列出仍需审阅的推断。

The [report planner](REPORTING.zh-CN.md) identifies required questions, optional studies and missing inputs from the field table and task list. Report sessions default to strict mode, which permits planning and execution only for required tasks and declared controls. Researchers can require bilingual interpretations or explicitly authorize exploratory mode. The host derives the evidence tables from local records and separates interpretations for review.

## 工具合同

| 工具 | 关键输入 | 作用 |
| --- | --- | --- |
| `physics_catalog` | 空对象 | 33 个任务、所需字段、示例名 |
| `physics_example` | `name` | 展开演示输入，可修改副本后重新规划 |
| `physics_plan` | `goal, inputs` | 列出计划与缺少的字段，返回 ready 或 needs_input |
| `physics_run` | `task, inputs, detail` | 默认返回摘要，full 包含原始输入和逐步报告 |

`inputs` 始终为内联 JSON 对象。可以在终端用 `--inputs` 从文件读取，模型工具自身不接受任意路径或程序名。示例通过固定名称加载。手工修改基准点时应先展开示例，完整替换字段并去掉 example 标签。对同一份计算比较 input_id 和模型标识。每一阶段 trace 中的 result_id 等于 Core 对该阶段报告计算的摘要。receipt_id 还记录调度器版本、模块版本、执行记录与结论。摘要检查内容一致性，不能认证来源身份。

```python
from physics_dispatch import invoke
request = invoke("physics_example", {"name": "ma-demo"})["inputs"]
request["running"]["samples"] = 241
request["refine"] = 16
plan = invoke("physics_plan", {"goal":"ma-parity","inputs":request})
if plan["status"] == "ready":
    receipt = invoke("physics_run", {"task":"ma-parity","inputs":request,"detail":"full"})
    print(receipt["status"], receipt["summary"]["scan"]["changes"])
```

## 任务输入

| 任务 | 输入对象的键 |
| --- | --- |
| inspect、lagrangian、anomalies、gauge | model 为 Core 场表，gauge 另可给 config |
| contract、real-solve、differential、orthant2、quadratic-box、thresholds | config 为独立数学问题 |
| break、classify-cp、vacuum-stability、export-rge、protection、spurions、parameter-count | model 和相应的 config |
| chains、spectrum | model 与 ir 或 breaking，可另给 config |
| matter | model 和 binding 为场表及经典参数族，可另给规范 config |
| ungauged、inert-vacuum、coleman-weinberg | config 为独立无规范作用量、指定双重态势或指定一圈背景 |
| evolve、events、rg-stability | config 配置，另可传入生成报告 system |
| running | model 与 config，给出 binding 时自动推导物质 β 函数，给出 config.monitors 时自动找根 |
| evidence | model 与 config，按需给 classical、system |
| background-spectrum、component-vacuum、radiative-vacuum、vacuum-study | model、binding 和 config，可选 cache。vacuum-study 另可给 precision、check_scale |
| ma-parity | running、可选 cw 与 refine，限定为下述专用参数族 |

## Ma 工作流的判断边界

`ma-parity` 固定使用模型包中的 ma_symmetry_fields、rg_ma_one 和 protection_ma_one。一个活跃的中性 Yukawa 与对应 Majorana 质量、顶 Yukawa、实双重态势。初值必须给齐 13 项。额外的 Ω、Σ、更多非零味分量或新的势项不能用同一套公式直接替换。一般模型请用 running 等通用任务。这里的 initial 和 mu 采用 GeV 制，质量平方用 GeV²。

调度器核对模型和参数族，检验完整的一圈投影、反常和零耦合关系，再演化指定初值。`lambda5_zero` 是关于零超平面的命题，`satisfied_at_start` 单列本例是否处在该平面。投影不闭合时停止。演化提前终止时只检查已到达区间。树级采样发现相位、宇称或有界性变化后，最多选 16 个区间重新积分，每个区间增加 refine 个对数均匀内点，默认 8，范围 0–16。

报告中的过零事件标注相应驻点是否存在。额外的自定义多项式不带内置物理解读。`min_inert_odd_m2` 对应惯性驻点最小奇标量曲率。在数值根处的相位很敏感，应优先解释两侧的分类及区间。对两个端点和前八处变化的左右采样点，默认检查同尺度的中性背景及惯性驻点。存在负质量平方时不按一圈实部排名。`cw=false` 可只运行树级跟踪。`partial` 需查看诊断，不能当作排除该模型或证明物理破缺。报告未进行阈值匹配、完整一圈再极小化、有限温度或全阶判断。

## 多场模型的入口

在项目里可以说

> $physics-research 请用随包单态–三重态示例检查树级暗宇称，再用 Quantum Analysis 比较 μ=90、180 GeV 两个固定输入的一圈候选点。对照真实演化，分解负模的宇称，区分局部证据与全局结论。

同一进程可调用以下接口。precision 为 checked 时在主尺度以更紧的容差重复一圈搜索。若只算一次可用 standard。cache 默认为 false，显式启用后在同一进程内最多复用四份已验证的规范化作用量，调用 physics_dispatch.vacua.clear_action_cache() 可清空。

```python
from physics_dispatch import invoke
opts = dict(example="st-vacuum", check_scale=180, precision="checked", cache=True)
plan = invoke("physics_plan", dict(goal="vacuum-study", inputs=opts))
if plan["status"] == "ready":
    r = invoke("physics_run", dict(task="vacuum-study", inputs=opts, detail="full"))
    print(r["status"], r["summary"]["precision_check"])
    print(r["summary"]["fixed_input_scale"]["diagnostics"])
```

自定义模型请先调用 physics_example 读取 st-vacuum 的 inputs 副本，重建 model、binding、config。系数编号依赖场表。相同维数的坐标仍可能属于不同的作用量。内置示例为演示用途。
