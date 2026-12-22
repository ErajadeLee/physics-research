# Physics Research

[GitHub 下载](https://github.com/ErajadeLee/physics-research/releases) · [示例报告](examples/eta-report.md) · [English](README.md) · [技能和 MCP](docs/skill.md) · [计算任务目录](physics_dispatch/README.zh-CN.md) · [科学基准](docs/benchmarks.md)

**候选版 1.1.0rc7** · [自有内容 Apache-2.0](LICENSE) · [数据条款](LicenseRef-UVBuilder-Snapshot.txt) · [学术引用](CITATION.cff)

Physics Research 是 Shi-Yu Li 与 OpenAI 的编程智能体 Codex 协作开发的物理计算包。**开发这个包的主要目的是让 Codex 在分析粒子物理模型时，能方便地调用本地物理计算模块。**

从场表可以开始推导相互作用、检验规范反常或计算一圈规范系数。根据任务补充对称性破缺方案、耦合及数值输入后，还可以分析质量谱、物质场演化和真空候选。

**你也可以通过 Python 或命令行独立运行同一套计算。** 安装好计算包及其依赖后，所有符号和数值计算都可以在本地离线完成，无需大语言模型或 API 密钥。

## 三步安装 Codex 技能

如果 Codex 自带 Python 3.10 或更高版本和 NumPy `>=1.24,<3`，**无需手动安装 Python、运行 pip 或安装 wheel**。技能 ZIP 已包含五个计算模块、SymPy 1.14.0 和 mpmath 1.3.0。

1. RC7 发布后，在 [GitHub Releases](https://github.com/ErajadeLee/physics-research/releases) 的附件中**下载并解压** `PhysicsResearch-Codex-1.1.0rc7.zip`，找到直接包含 `SKILL.md` 的 `physics-research` 文件夹。GitHub 自动生成的源码 ZIP 需要[自行构建](#开发验证)。
2. **复制整个 `physics-research` 文件夹**。Windows 用户可在资源管理器地址栏输入 `%USERPROFILE%\.codex\skills\`，将文件夹放到这里。macOS 和 Linux 用户放到 `~/.agents/skills/`。如果已有旧版，请先将旧版移到技能目录外备份。
3. **重启 Codex**，在研究项目中新建对话，输入 `$physics-research` 或在技能菜单中选择 **Physics Research**，然后描述你的模型。也可以先试用下面的示例。

> $physics-research 请用中文回答。只规划并运行 sm-gauge 示例，给出三个一圈规范系数并解释归一化约定。

[Codex Skill 使用指南](skills/physics-research/README.md#ask-codex)位于 `skills/physics-research/README.md`，提供了两种输入示例。你可以直接在提示词中用自然语言描述场及其表示，也可以让 Codex 读取已有的场表文件。

## 该下载哪个包？

项目提供 **一个 Codex 技能**和**一个含五个模块的 Python 计算包**。两种用法调用同一套计算代码，选择其中一条路径即可。

| 目标 | 选择的文件 | 内容和用途 |
| --- | --- | --- |
| 在 Codex 中用自然语言研究模型 | `PhysicsResearch-Codex-1.1.0rc7.zip` | 含技能、启动脚本、五个模块、SymPy 和 mpmath，兼容的 Codex 运行环境提供 Python 和 NumPy |
| 在终端、Notebook 或 Python 程序中独立计算 | `physics_research_suite-1.1.0rc7-py3-none-any.whl` | 安装五个 Python 模块及 `physics-research` 命令，不要求安装 Codex |
| 看源码、跑测试或自己打包 | Git 仓库或 `PhysicsResearch-1.1.0rc7-source.zip` | 含技能源码、计算模块、示例、文档、测试与构建工具 |

从 GitHub 下载源码后，[skills/physics-research](skills/physics-research/README.md) 是技能源码目录。[SKILL.md](skills/physics-research/SKILL.md) 指导 Codex 如何规划研究、核对假设和解释证据。计算程序位于仓库根目录下的五个 Python 模块中。单独复制技能源码目录会缺少计算模块。自己构建技能 ZIP 时请看[开发验证](#开发验证)。下载了 Codex ZIP 的用户直接解压即可。

## 1. 在 Codex 中使用技能

如果重启后找不到技能，请核对 `SKILL.md` 的完整路径，检查解压时是否多套了一层文件夹。

| 系统 | 安装后的文件位置 |
| --- | --- |
| Windows | `$HOME\.codex\skills\physics-research\SKILL.md` |
| macOS 或 Linux | `$HOME/.agents/skills/physics-research/SKILL.md` |

如果已有场表文件，可以告诉 Codex 文件路径，请它先规划计算。

> $physics-research 请用中文读取我的 fields.json，列出必做检验和缺少的输入。只做规划，不执行计算。

### 可选自检

在 Windows PowerShell 中运行

```powershell
& "$HOME\.codex\skills\physics-research\scripts\physics.ps1" doctor
```

在 macOS 或 Linux 中运行

```sh
sh "$HOME/.agents/skills/physics-research/scripts/physics.sh" doctor
```

如果 Windows 阻止脚本执行，可按[技能指南](docs/skill.md#中文使用说明)中的说明直接调用 Codex Python。

正常应看到 `status=ready` 和 `finite_group_count=312`。若未找到兼容环境，可用 `PHYSICS_PYTHON` 指定已有的 Python 解释器，或另行准备 Python 和 NumPy。解释器选择、故障排查和可选 MCP 设置见[技能指南](docs/skill.md)。

请把模型和报告保存在自己的项目中。计算程序在本地运行，Codex 等 AI 客户端可能需要联网，并可能把提示词或输入发送到服务端。使用未发表的研究数据前，请先核对客户端的数据处理设置。

## 2. 独立运行 Python 计算包

使用 Python 3.10 或更高版本运行 `python -m venv .venv`。PowerShell 用 `.\.venv\Scripts\Activate.ps1` 激活，Linux 和 macOS 用 `. .venv/bin/activate` 激活。

如果下载了 **wheel**，进入文件所在目录，运行

```sh
python -m pip install ./physics_research_suite-1.1.0rc7-py3-none-any.whl
```

如果使用**源码**，改在仓库根目录运行 `python -m pip install .`。两种方式都会安装 NumPy、SymPy 和 mpmath。安装可能需要访问软件源，之后计算可离线执行，无需 API 密钥。

```sh
physics-research catalog
physics-research plan gauge --example sm-gauge
physics-research run gauge --example sm-gauge
```

也可将 `physics-research` 换成 `python -m physics_dispatch`。三代标准模型示例中，取 $Y_H=1/2$ 和 $16\pi^2 dg_i/d\ln\mu=b_i g_i^3$，应在 `summary.coefficients` 中看到 `color = -7`、`weak = -19/6`、`Y = 41/6`。做数值演化还需使用 `running` 并指定初值和尺度区间。

在 Notebook 中可以直接使用 Python 接口。

```python
from physics_dispatch import invoke

inputs = {"example": "sm-gauge"}
plan = invoke("physics_plan", {"goal": "gauge", "inputs": inputs})
if plan["status"] == "ready":
    result = invoke("physics_run", {"task": "gauge", "inputs": inputs})
    print(result["summary"]["coefficients"])
```

## 五个计算模块分别负责什么？

技能将研究请求整理成结构化输入。你也可以从 Python 或命令行把同样的输入交给调度器。各计算模块共用 Physics Core。

```mermaid
flowchart TD
    A["Codex 与 Physics Research 技能"] --> D["physics_dispatch"]
    B["Python 接口或命令行"] --> D
    D --> M["model_analysis"]
    D --> Q["quantum_analysis"]
    D --> R["physics_rge"]
    D --> C["physics_core"]
    M --> C
    Q --> C
    R --> C
```

| Python 模块 | 主要功能 | 入口或任务 |
| --- | --- | --- |
| [physics_dispatch](physics_dispatch/README.zh-CN.md) | 统一规划任务、调度其他模块、导出和校验报告，可提供 MCP 服务 | `python -m physics_dispatch catalog` |
| [physics_core](physics_core/README.zh-CN.md) | 校验模型，计算群表示、张量积和不变量 | `python -m physics_core scope` |
| [model_analysis](model_analysis/README.zh-CN.md) | 构造经典相互作用、对称性破缺链和树级质量谱 | `lagrangian`、`spectrum` |
| [quantum_analysis](quantum_analysis/README.zh-CN.md) | 检验规范反常、候选流并计算量子修正 | `anomalies`、`coleman-weinberg` |
| [physics_rge](physics_rge/README.zh-CN.md) | 推导一圈方程并按指定尺度演化参数 | `gauge`、`running`、`thresholds` |

五个模块共享 [UVBuilder 0.23.0 有限群目录](physics_core/data/PROVENANCE.md)。无需额外配置即可离线使用 312 个群。运行 `python -m model_analysis finite 12 3 --tensor 4 4` 可将两个 A₄ 三重态的张量积分解为三个单态和两个三重态。

## 仅凭场表能算什么？

| 研究目标 | 在适用的场表之外还需要什么 |
| --- | --- |
| 查看表示、构造经典相互作用、检验连续规范反常、计算一圈规范系数 | 基础任务 `inspect`、`lagrangian`、`anomalies`、`gauge` 可以从场表开始。需核对适用的群因子和实际检验范围。 |
| 检验单个循环群因子 | 使用 `evidence` 时，在 `config.discrete` 中列出因子 ID。逐因子检验可能漏掉联合反常，详见[离散反常说明](physics_dispatch/REPORTING.zh-CN.md#离散反常检验)。 |
| 推导树级质量谱 | `spectrum` 还需要对称性破缺方案 `breaking`。求数值质量还需参数值。 |
| 推导物质场 β 函数或演化耦合 | `matter` 需要参数绑定 `binding`。`running` 的 `config` 需要初值和能标区间，涉及物质场演化时还需参数绑定。 |
| 比较树级和固定能标一圈真空候选 | `vacuum-study` 还需参数绑定和数值配置，包括所选模型的背景与搜索设置。 |

计划显示 `ready` 只代表满足了预检条件。解读结果前，请核对规范化后的场表和约定。完整任务见[调度器说明](physics_dispatch/README.zh-CN.md)。

## 从场表示到研究报告的完整示例

在三代标准模型上增加一个复标量二重态 η。按 `SU(3)c × SU(2)L × U(1)Y` 排列，其表示为 `(1, 2, +1/2)`，采用 $Q=T_3+Y$。在全局 Z₂ 下仅 η 为奇。[输入文件](examples/eta-study.json)只要求计算一圈规范系数。你可以直接阅读[实际生成的英文报告](examples/eta-report.md)，也可以安装命令行工具后，从源码根目录按以下步骤生成中文报告。

```sh
physics-research report --inputs examples/eta-study.json --plan-only
physics-research report --inputs examples/eta-study.json --out research/eta-study --language zh
physics-research report-verify research/eta-study
```

预检只列出一项 `gauge` 任务，实际执行次数为零。生成报告后，先在场表中核对 η 对应的 `Y = 1/2` 和 `Z2 = 1`（奇）。证据 E1 给出 `color = -7`、`weak = -3` 和 `Y = 7`。与标准模型相比，弱耦合与超荷的一圈系数各增加 1/6。反转超荷符号或改变奇偶性不会改变这三个系数，因此仍需独立核对场表。

## 导出研究报告

以下命令从源码根目录执行。[示例约定](examples/sm-check.json)只检验规范反常和一圈规范系数。技能包中的示例位于 `scripts/suite/examples/sm-check.json`，wheel 安装后位于 Python 环境的 `share/physics-research/examples/` 下。请按实际路径调用，每次导出使用新目录。

```sh
physics-research report --inputs examples/sm-check.json --plan-only
physics-research report --inputs examples/sm-check.json --out research/sm-check --language zh
physics-research report-verify research/sm-check
```

打开 `report.html` 或 `report.md` 阅读。报告默认使用英文。示例中的 `--language zh` 切换为中文，`--language both` 生成双语视图。用户输入和结构化双语证据保留原文。严格研究范围、对照、证据及复算方法见[报告指南](physics_dispatch/REPORTING.zh-CN.md)。

校验通过说明记录一致。完成计算仍可能否定原假设。出现负模时不能直接用实一圈势排序，RG 尺度也不能直接解释为温度或真空选择。计算结果可为唯象学提供前置信息，目前不提供一般散射振幅、衰变率或实验似然。

## 开发验证

若要**从源码构建技能包**，在独立的 Python 3.10+ 构建环境中进入仓库根目录，依次运行两条命令。第一条命令会安装锁定版本的构建依赖，可能需要访问软件源或本地缓存。

```sh
python -m pip install --only-binary=:all: --require-hashes --no-deps -r tools/skill-requirements.txt
python -B tools/package_physics_skill.py
```

生成文件为 `dist/PhysicsResearch-Codex-1.1.0rc7.zip`。已下载技能 ZIP 的用户可跳过构建。独立使用 wheel 或源码计算时，依赖安装方式保持不变。

在源码根目录运行 `python -B benchmarks/check.py` 和 `python -B -m unittest discover -s tests`。C99 加速核的测试需要 GCC 或 Clang，常规计算可以回退到 Python。详见[开发说明](CONTRIBUTING.md)和[发布清单](docs/release.md)。

## 许可与学术引用

Copyright 2026 Shi-Yu Li。Physics Research 的自有内容采用 [Apache License 2.0](LICENSE)。[UVBuilder 快照声明](LicenseRef-UVBuilder-Snapshot.txt)不另行授予下游用户再分发该数据的权利。有关随包数据和依赖的说明，详见[许可范围](LICENSING.md)、[版权声明](NOTICE)和[第三方说明](THIRD_PARTY.md)。

如果研究成果使用了 Physics Research，欢迎在论文中引用实际使用的版本。引用信息见 [CITATION.cff](CITATION.cff)。学术引用遵循自愿原则。
