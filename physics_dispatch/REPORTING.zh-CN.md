# 从模型定义到研究报告 · From a model definition to a research report

[English](REPORTING.md)

研究者先明确物理问题和判断依据。例如，要检验某个对称性在改变能标后能否保护一项参数关系，需要区分经典对称性、算符基底的闭合性和指定圈阶的参数演化。还要判断真空是否保持该对称性时，应另列真空问题并提供相应输入。

Start with the physics question and the evidence needed to answer it. To test whether a symmetry protects a parameter relation across scales, distinguish classical symmetry, closure of the operator basis and running at the specified loop order. If the vacuum realization also matters, add a separate vacuum question with its own inputs.

| 层次 / Layer | 负责内容 / Responsibility | 接口 / Interface |
| --- | --- | --- |
| 研究约定 / Research Contract | 用户确定目标、模型、必答问题和证据要求 / The owner fixes the model, objectives, questions and evidence requirements | `ReportSession`, `physics_report_plan` |
| 自主研究 / Autonomous Research | Agent 在授权范围内选择检验次序和对照方案 / The agent orders tests and designs comparisons within the authorized scope | `physics_plan`, `physics_run`, `physics_report_review` |
| 科学验证 / Scientific Validation | 程序核对证据、限定结论，研究者审阅物理解释 / The host checks evidence and limits claims. Researchers review the interpretation | `physics_report_validate`, `physics_report_generate`, `report-verify` |

## 1. 研究约定 · Research contract

从项目根目录运行以下命令。将 `fields.json` 换成研究者的场表。只规划时不会执行物理任务或联系模型服务。返回的 `questions` 列出所需输入、可变字段和任务范围。未提供数值参数的分支会列明缺口。

Run the following commands from the project root, substituting the researcher's field table for `fields.json`. Planning runs no physics tasks and makes no model service requests. Each entry in `questions` identifies missing inputs, adjustable fields and scope. Branches lacking numerical parameters remain visible.

```powershell
& .\run_physics.ps1 report --model .\fields.json --plan-only
```

在其他平台上可将 `& .\run_physics.ps1` 替换为 `python -B -m physics_dispatch`。默认检验规范化场表和经典相互作用。存在连续规范群时加入 `gauge`，推导一圈规范耦合 β 函数。若要数值演化，还需选择 `running`，提供初值和能标。存在连续规范群和费米子时加入反常检验。标量、味和离散对称性可触发其他建议。

On other platforms, replace `& .\run_physics.ps1` with `python -B -m physics_dispatch`. The default scope covers the normalized model and classical interactions. Continuous gauge factors add `gauge` for one-loop gauge beta functions and, with fermions, anomaly checks. For numerical evolution, add `running` with initial conditions and scales. Scalar, flavor and discrete structure can suggest further questions.

### 离散反常检验

若场表有费米子和显式循环**规范**因子，且未自行指定任务清单或 `evidence` 配置，默认约定会为每个因子发起单独检验。显式约定中可指定 `evidence` 任务，并设置 `"inputs": {"evidence": {"config": {"discrete": ["Z3"]}}}`。

请分开看检验覆盖和物理结论。连续规范反常检验不能判断离散对称性是否无反常。[三个 Z₃ 荷为 1 的 Weyl 费米子示例](../quantum_analysis/examples/spin_z3_triplet.json)中，整体执行状态为 `partial`，但 `discrete_status.Z3` 为 `failed`，三次反常余数为 6（模 18）。这已否定所检验的无反常条件。对全局对称性，非零余数可以阻止将其规范化，但不必然否定保留全局对称性的理论。摘要优先显示失败的检验，最多列出 12 项余数，完整通道见计算回执。

`evidence` 只接受单独的循环因子。即使每个因子分别通过检验，乘积群仍可能出现混合反常。联合检验使用独立的 Quantum Analysis 命令，结果不会自动写入研究报告。在源码根目录运行

```sh
python -m quantum_analysis joint --model quantum_analysis/examples/joint_z3.json --factors A B
```

适用假设和覆盖范围见 [Quantum Analysis 文档](../quantum_analysis/README.zh-CN.md)。

下例只定义通用研究约定。将研究者提供的场表和演化配置分别保存为 `fields.json`、`running.json`。后者是 [running 任务](README.zh-CN.md)的输入对象，包含 `config`，需要物质演化时再提供 `binding`。不在场表中重复填写模型参数。可在创建会话前调整问题和预算。

This example defines a general research contract. Supply the owner's field table in `fields.json` and [running task](README.zh-CN.md) inputs in `running.json`. The latter contains `config` and, for matter running, `binding`. Keep numerical parameters separate from the field table. Adjust questions and budgets before creating the session.

```python
import json
from physics_core import read_model_document
from physics_dispatch.reporting import ReportSession

settings = {
    "model": read_model_document("fields.json"),
    "scope_mode": "strict",
    "objective": "初始条件怎样影响可达尺度？ / How do initial conditions affect the scale reached?",
    "tasks": ["inspect", "running"],
    "inputs": {"running": read_model_document("running.json")},
    "required_controls": ["running"],
    "require_interpretation": True,
    "budget": {"max_runs": 12, "max_controls": 4, "max_notes": 24, "max_seconds": 600},
}
session = ReportSession(**settings)
plan = session.invoke("physics_report_plan", {})
print(plan["questions"])
with open("contract.json", "x", encoding="utf-8") as stream:
    json.dump(settings, stream, ensure_ascii=False, indent=2)
```

`objective` 记录动机。研究者用 `tasks` 指定能回答问题的任务。省略 `tasks` 时，场表推导出的默认任务与 `inputs` 中的所有任务均为必答。默认的 `scope_mode="strict"` 只允许规划和执行必答任务，显式列表之外的输入会被拒绝。`questions` 中 `authorized=false` 的建议仅供参考，即使状态为 `ready` 也不能执行。

`objective` records the motivation. The researcher chooses the required `tasks` to address it. Omitting `tasks` makes the field-derived defaults and all tasks in `inputs` required. The default `scope_mode="strict"` permits planning and running only required tasks. Inputs outside an explicit task list are rejected. Suggestions in `questions` marked `authorized=false` remain unavailable even when their status is `ready`.

严格模式只允许对 `required_controls` 列出的任务做对照。只有研究者明确授权自主扩展时才选择 `scope_mode="exploratory"`。探索模式允许在预算内追加同一模型的任务和对照，独立计算仍须列入 `tasks` 或 `inputs`。更换模式、场表、基准点或研究范围需另开会话。

Strict mode permits controls only for tasks in `required_controls`. Use `scope_mode="exploratory"` only with the researcher's permission to add follow-ups. Within the budget this permits additional tasks and controls for the same model. Independent calculations still require an entry in `tasks` or `inputs`. Start a new session to change the mode, field table, baseline or scope.

`required_controls` 默认为空。列出的必答任务还需至少一个完成且可判断的对照。`require_interpretation` 默认关闭，开启后每个必答问题都需一段引用其基准证据的中英文解读，有必需对照时须在同一段解读中引用相应对照。证据不足时保留 `needs_control` 或 `needs_interpretation`。

`required_controls` defaults to an empty list. Each listed task needs at least one completed control with an interpretable outcome. The optional `require_interpretation` flag defaults to false. When enabled, each required question needs a bilingual interpretation citing its baseline and any required control together. Gaps remain visible as `needs_control` or `needs_interpretation`.

## 2. 自主决策 · Autonomous research

将已配置的会话接入[支持工具调用的 Responses 客户端](RESPONSES.zh-CN.md)，或用[本地 MCP](MCP.zh-CN.md) 的 `--report-contract contract.json` 启动独立会话。未启用报告模式时仍保留原来的四个工具。只有经用户授权才能把问题、输入或结果交给外部模型。配置了外部客户端时，以下调用可能产生费用。

Pass a preconfigured session to the [Responses client](RESPONSES.zh-CN.md), or start an independent [local MCP](MCP.zh-CN.md) session with `--report-contract contract.json`. Ordinary mode retains its four tools. Obtain user authorization before sharing questions, inputs or results with an external model. The following call can incur costs when configured with an external client.

```python
from physics_dispatch.responses import run_responses

# client and model_name are supplied by the authorized host.
answer = run_responses(client, model=model_name, prompt=settings["objective"],
                       report_session=session)
print(answer["status"], answer["report"]["research_status"])
if answer["report"]["report_status"] == "complete":
    session.export("new-study", stop_reason=answer["reason"])
```

Agent 按研究需要调用以下工具。没有预定的计算次序。每次追加计算或对照都应说明物理依据 `reason` 和检验目标 `test`，如区分两个机制、检验极限或排查数值误差。报告只保存可公开的研究说明和证据。

The agent chooses tools in response to evidence. There is no prescribed execution order. Each additional calculation or control records a public motivation in `reason` and a physical test in `test`, such as distinguishing mechanisms, checking a limit or testing numerical sensitivity. The report retains public research notes and evidence.

| 工具 / Tool | 用法 / Use |
| --- | --- |
| `physics_report_plan` | 读取固定约定、预算和缺口 / Read the fixed contract, limits and gaps |
| `physics_plan` | 用 `goal` 和 `inputs` 检查计算能否开始 / Check prerequisites with `goal` and `inputs` |
| `physics_run` | 使用 `task` 和 `inputs` 执行，取得 `evidence_id` / Run a task and receive its local evidence ID |
| `physics_report_review` | 查看 `open_tasks`，或用 `note` 记录研究意见 / List unresolved tasks or append a note |
| `physics_report_validate` | 核对回执、覆盖范围和科学审阅要求 / Verify receipts, coverage and review requirements |
| `physics_report_generate` | 返回当前结构化报告 / Return the current structured report |

基准计算用 `inputs={}`。对照在规划和执行时均传 `control_of`，引用同一任务的基准编号。只提交变动的顶层对象，如完整的 `config`，其内部未变字段必须保留。允许的调整见 `questions[].control_fields`。不能借对照更换模型、作用量绑定、演化方程或阈值匹配映射。固定预设只能在研究约定中选择，报告会标明其演示性质。

Use `inputs={}` for the baseline. For a control, pass `control_of` to both planning and execution, referencing the same task's baseline ID. Supply only changed top-level objects, such as a full replacement `config` retaining its unchanged entries. See `questions[].control_fields` for permitted changes. Controls cannot replace the model, action binding, flow equations or threshold maps. Presets can only be selected in the contract and are marked as illustrative.

研究意见分为 `hypothesis`、`interpretation` 和 `next_step`，均含 `zh` 和 `en`。解读必须用 `evidence` 数组引用已有计算编号。可说明假设为何成立或失效、还有哪种竞争机制，以及哪项追加计算或测量能区分它们。尚未计算的实验量只能作为后续建议。

Notes use `hypothesis`, `interpretation` or `next_step`, each with `zh` and `en`. Interpretations need an `evidence` array of existing calculation IDs. Discuss why a mechanism succeeds or fails, plausible alternatives and what calculation or measurement could discriminate between them. Uncomputed observables belong in proposals for future work.

| 预算 / Budget | 默认值 / Default | 范围 / Range |
| --- | ---: | ---: |
| `max_runs`，含对照 / Runs including controls | 12 | 1–64 |
| `max_controls`，对照次数 / Controls | 4 | 0–32 |
| `max_notes`，研究意见 / Notes | 24 | 0–100 |
| `max_seconds`，会话秒数 / Session seconds | 600 | 1–86400 |

时间在新计算和添加说明前检查。正在运行的求解器遵循自身资源限制。预算耗尽后仍可查看和导出已有记录。模型 API 的轮数、调用次数及费用另行管理。

Elapsed time is checked before a calculation or a new note. An active solver proceeds under its own resource limits. Existing records can still be inspected and exported after exhaustion. Model turns, API calls and cost limits are managed separately.

## 3. 科学验证与复算 · Scientific validation and replay

命令行只做离线规划、执行和复算。省略 `actions` 时按约定执行基准任务。也可在约定 JSON 中加入 `actions` 列表，每项是一次 `physics_run` 的参数或一个 `{"note": ...}` 对象。没有明确动作时，命令行不会自行补造对照点和科学解释。输出目录必须是新目录。

The CLI performs offline planning, execution and replay. Omit `actions` to run required baseline tasks. Alternatively add an `actions` array to the contract JSON, with entries containing arguments to `physics_run` or a `{"note": ...}` object. The CLI leaves unspecified controls and interpretations open. Each output must use a new directory.

命令行先检查整组动作的权限、输入格式和证据引用。越界的后续动作会在第一次计算前被拒绝。`--plan-only` 返回 `planned_actions`，不运行求解器，也不请求模型服务。缺输入的动作不占用证据编号。规划时的证据引用只是预估，执行时会根据实际回执重新校验，预算也在执行时检查。

The CLI checks permissions, input structure and references for the entire sequence before starting a calculation. An out-of-scope action anywhere in the sequence stops execution before the first run. `--plan-only` returns `planned_actions` without invoking solvers or a model service. Tasks with missing inputs receive no evidence ID. Execution rechecks projected references against actual receipts and enforces budgets.

```powershell
& .\run_physics.ps1 report --inputs .\contract.json --plan-only
& .\run_physics.ps1 report --inputs .\contract.json --out .\baseline
& .\run_physics.ps1 report-verify .\baseline
& .\run_physics.ps1 report --inputs .\baseline\replay.json --out .\recomputed
```

默认导出英文 `report.md` 和离线 `report.html`。如需中文或中英双语，可在 `report` 命令中加 `--language zh` 或 `--language both`。Python 的 `ReportSession.export`、`export_report`、`render_html` 和 `render_markdown` 接受对应的 `language` 参数，默认值为 `"en"`。这些设置只影响可读视图，证据与研究意见仍保留双语字段，研究者提供的原始文本不会自动翻译。

```sh
python -m physics_dispatch report --inputs contract.json --language zh --out study-zh
python -m physics_dispatch report-verify study-zh
```

`report.json` 保留约定、规范化场表、覆盖范围、结论和限制。`evidence/E1.json` 等保存完整输入和分步回执。`replay.json` 保存重做计算所需的动作和研究意见。复算不会重放原始模型对话。版本、运行环境和停止原因均可能影响结果或报告标识。

HTML and Markdown views default to English. Use `--language zh` for Chinese or `--language both` for bilingual output. `report.json` contains the contract, normalized model, coverage, findings and limits. Files such as `evidence/E1.json` hold full inputs and stage receipts. `replay.json` contains calculation actions and notes for local re-execution. Replay does not repeat the model conversation. Versions, environment and stopping reason can affect results or the report ID.

新报告的 `environment.json` 记录视图语言、程序与依赖版本、平台信息及代码摘要。`report-verify` 会检查清单与报告的关联及清单摘要。旧报告可按原约定校验。重新执行旧的 `replay.json` 时，缺少 `scope_mode` 将默认使用严格模式。请先核对任务和对照并使用 `--plan-only` 检查。

New reports include `environment.json` with package, dependency and platform information and a code digest. `report-verify` checks the manifest's digest and link to the report. Earlier reports can be verified under their original contracts. Re-executing a legacy `replay.json` without `scope_mode` defaults to strict mode. Review the tasks and controls and run `--plan-only` first.

| 字段 / Field | 含义 / Meaning |
| --- | --- |
| `execution_status` | 已运行的计算是否完成 / Did the attempted calculations finish? |
| `research_status` | 约定问题和证据要求是否满足 / Were the required questions and evidence obligations covered? |
| `report_status` | 记录能否完整生成并复核 / Are the records complete and internally consistent? |
| `findings[].verdict` | 在已检查范围内支持、否定、混合、条件性、仅计算、未定或未评估 / Supported, refuted, mixed, conditional, computed, undetermined or not evaluated within scope |
| `review_required`, `review_reasons` | 需人工复核的解释、对照、混合结果、独立计算或缺口 / Interpretations, comparisons, mixed results, independent calculations or gaps needing review |

一次否定检验也能完整回答研究问题。独立任务只说明其自身输入。跑动质量变号不确定真空，RG 尺度不能当作温度，有限方向的局部极小值不能证明全局稳定。有负模时不能按实一圈势排序。报告中的 `completed` 只表示列明的研究义务已满足。

A negative result can fully answer a question. Independent tasks apply to their own inputs. A running mass sign change cannot select a vacuum. An RG scale is not a temperature. A local minimum in selected directions cannot prove global stability. Negative modes invalidate a real one-loop ranking. A `completed` study covers only its declared obligations.

`report-verify` 根据完整回执重建报告，核对输入、阶段、观测值引用、摘要和两种视图。该操作只检查记录的一致性，不能认证来源，也不能证明自然语言解读正确。物理机制、对照的判别力以及对未计算区域的外推仍需科学审阅。

`report-verify` reconstructs the report from full receipts, checking inputs, stages, observation references, digests and both views. Internal consistency cannot authenticate the source or establish the truth of a prose interpretation. Physical mechanisms, the discriminatory power of controls and extrapolations beyond computed regions still need scientific review.
