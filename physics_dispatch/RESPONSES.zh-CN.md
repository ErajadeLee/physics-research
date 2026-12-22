# 在 GPT 对话中调度本地物理计算

[English](RESPONSES.md)

在项目根目录运行 `python -m pip install .`，一次安装计算模块、调度器及其依赖。此接口接收调用者提供的 Responses 客户端。只有显式调用 `run_responses` 才会通过客户端发出请求。

Run `python -m pip install .` at the repository root to install the local calculation modules, dispatcher and dependencies. The optional Responses interface uses a caller-supplied client. Only an explicit call to `run_responses` sends model requests.

## 选择接入方式

- 在 Codex 中可使用 [MCP 配置](MCP.zh-CN.md)，直接向当前对话提供本地工具。
- 自建 GPT 应用可使用下面的 Python 接口。需要支持函数调用的模型、可用的 API 账户和兼容 Responses 的 OpenAI Python SDK。模型请求可能计费。
- 在没有模型凭据的环境中，可直接导入 `physics_dispatch.api.invoke` 做本地计算或复算。单元测试使用模拟客户端。

## 最小示例

如需实际 API 访问，先安装 `openai` 包并在调用环境中设置 `OPENAI_API_KEY` 和 `OPENAI_MODEL`。下面的程序把用户问题、工具定义和需要回传的计算结果交给配置的模型服务。不要把密钥写入问题、工具输入或共享报告。`store=False` 控制 Responses 的服务端会话存储，不能代替本地数据管理和访问政策。

```python
import os
from openai import OpenAI
from physics_dispatch.responses import run_responses

client = OpenAI(timeout=90.0, max_retries=0)
report = run_responses(
    client,
    model=os.environ["OPENAI_MODEL"],
    prompt=(
        "请用 ma-demo 示例先规划再计算。"
        "区分惰性双重态质量平方变号、树级全局最低点的宇称和一圈背景比较。"
        "说明哪些结论不能从尺度演化得到。"
    ),
)
print(report["status"], report["reason"])
print(report["text"])
for step in report["trace"]:
    print(step)
```

若只需规划，可设置 `allowed_tools=["physics_catalog", "physics_example", "physics_plan"]`。任何不在白名单中的调用均不会传给本地执行器。

For planning only, set `allowed_tools=["physics_catalog", "physics_example", "physics_plan"]`. Calls to functions outside this list never reach the local dispatcher.

## 模型如何参与

模型可先调用 `physics_catalog` 查阅任务，再调用 `physics_example` 展开示例，或用 `physics_plan` 检查缺失输入。获得充分信息后，模型可选择 `physics_run` 计算、阅读结果并决定是否追加任务。程序没有强制模型执行全部步骤。若用户未提供参数，模型可直接请求补充。

接口按原顺序向客户端回传各轮的完整输出项，使用每个调用的 `call_id` 关联工具结果。推理项只在当前 API 会话的内存中回放。最终报告不保存原始会话记录、请求 ID、推理项或凭据。`trace` 记录工具名称、已知任务或示例名、调用次序、状态及 SHA-256 摘要。若要独立复算，请另存具体的物理输入和本地工具报告。

`status=complete` 表示收到模型的最终文本。工具是否执行、是否警告或失败应查看 `trace`。如果 `trace` 为空，模型没有调用计算程序。物理结论以数值或符号报告的适用范围为限。

## 可选的研究报告 · Optional research report

`allowed_tools` 限制函数名。若还要限制 `physics_run` 和 `physics_plan` 的具体任务，请由宿主程序提供预先配置的 `ReportSession`。默认的 `scope_mode="strict"` 只允许约定任务和 `required_controls` 中的对照。`authorized=false` 的建议不可执行。只有研究者明确授权追加检验时才选择 `scope_mode="exploratory"`。模型不能在会话中修改约定。

`allowed_tools` filters function names. To restrict the tasks available to `physics_run` and `physics_plan`, pass a preconfigured `ReportSession` from the host. The default `scope_mode="strict"` permits required tasks and only those controls listed in `required_controls`. Suggestions marked `authorized=false` cannot run. Select `scope_mode="exploratory"` only with the researcher's permission to add follow-ups. The model cannot change a bound contract.

[研究约定](REPORTING.zh-CN.md)中的 `require_interpretation=True` 可将双语解释设为完成条件。要求对照时，解释须同时引用基准和相应对照证据。

Set `require_interpretation=True` in the [research contract](REPORTING.zh-CN.md) to require bilingual interpretations for completion. Each required comparison needs a note that cites both the baseline and its control.

调用方可以预先用模型定义和研究目标创建 `ReportSession`，再通过 `report_session` 传入。模型在会话允许的范围内选择任务、对照和复核步骤。它可用 `physics_report_plan` 查看既定目标，通过 `physics_report_review` 检查缺口或记录有证据编号的双语说明，并用 `physics_report_validate` 检查报告。未传入会话时沿用原有工具和返回格式。

The caller can configure a `ReportSession` with the model and objectives, then pass it as `report_session`. The model chooses tasks, controls and follow-up checks within that scope. It can inspect the contract with `physics_report_plan`, check gaps or record bilingual notes citing evidence IDs with `physics_report_review`, and check the report with `physics_report_validate`. Omitting the session preserves the original tools and return format.

约定任务可使用 `inputs={}` 调用已绑定的基准输入。调用方可用 `required_controls` 列出必须完成对照的任务。每项都需要基准计算和独立的对照计算。Agent 根据物理问题选择检验方式，可调整的字段见研究计划各问题的 `control_fields`。

For a required baseline task, `inputs={}` uses the configured inputs. The caller can list tasks in `required_controls` to require a baseline and a separate control for each. The agent chooses a physically relevant comparison within the `control_fields` listed for that question in the plan.

追加或对照计算需要在 `physics_run` 中写明研究依据 `reason` 和检验目标 `test`。`needs_control` 表示已完成基准计算，仍需有效对照。对照时在 `physics_plan` 和 `physics_run` 中用 `control_of` 引用同一任务最近的基准证据编号。只传入有变化的顶层字段。若替换 `config` 等对象，需保留其中未变的设置。

Every additional calculation or control requires a public motivation (`reason`) and a physical question (`test`) in `physics_run`. A `needs_control` status means a completed baseline still needs a valid comparison. Pass the same task's latest baseline evidence ID as `control_of` to both `physics_plan` and `physics_run`. Supply only changed top-level fields. Preserve unchanged settings inside a replacement object such as `config`.

撰写完整报告时，指令要求 Agent 在取得结果后通过 `physics_report_review` 提交 `kind="interpretation"` 的说明。用 `zh` 和 `en` 分别解释物理意义、适用边界和对照差异，用 `evidence` 引用相关证据编号。有竞争解释时，宜记录可检验的 `hypothesis`，比较各解释与证据是否相符，并用 `next_step` 提出能区分它们的检验。报告只收录可公开的科学说明。程序校验证据引用，解释本身仍需科学审阅。

For a full report, the instructions ask the agent to submit a `kind="interpretation"` note through `physics_report_review` once results are available. Use `zh` and `en` to explain physical significance, limits and differences between runs. Cite the relevant IDs in `evidence`. Where competing explanations matter, state a testable `hypothesis`, compare predictions against the evidence and propose a discriminating test in `next_step`. Keep notes public and scientific. The software checks references. The interpretation still needs scientific review.

下面的示意代码假定调用方已提供 `field_table`、`question`、`client` 和 `model_name`。仅在允许将问题和工具结果发送给所配置服务时调用。获准使用的报告工具可能返回模型定义、研究目标和计算证据。

The example assumes the caller has supplied `field_table`, `question`, `client` and `model_name`. Use this client only with permission to send the question and tool outputs to the configured service. Permitted report tools may disclose the model definition, objectives and calculation evidence.

```python
from physics_dispatch.reporting import ReportSession
from physics_dispatch.responses import run_responses

session = ReportSession(field_table, tasks=["anomalies", "gauge"], objective=question)
result = run_responses(client, model=model_name, prompt=question, report_session=session)
print(result["status"], result["reason"])
print(result["report"]["research_status"], result["report"]["report_status"])
```

无论对话正常结束、超出工具预算或客户端失败，主程序都会依据会话内的本地证据生成 `result["report"]`。此步骤不额外请求模型服务。最终答复文本不会自动计入证据。请分别检查对话状态、研究进度和报告校验结果。

The host builds `result["report"]` from local session evidence on normal completion, budget exhaustion or client failure. This step makes no additional model request. The final answer does not count as evidence. Check conversation status, research progress and report validation separately.

宿主程序可用 `session.export("new-study", language="zh")` 导出中文视图。省略 `language` 时默认英文，`language="both"` 生成双语视图。

## 调用预算与异常

启用研究报告后，默认允许 14 轮模型请求和 32 次工具调用，为规划、对照和复核留出空间。调用方可以单独指定任一上限。研究约定中的计算、对照、说明和时间预算仍独立生效。更多模型请求可能增加费用。

Report mode defaults to 14 model turns and 32 tool calls to allow for planning, controls and review. Explicit limits override each default independently. The contract's separate limits on runs, controls, notes and elapsed time still apply. Additional model requests may incur additional costs.

| 参数 | 默认值 | 行为 |
| --- | ---: | --- |
| `max_turns` | 常规 6，报告 14 | 包含最终答复的 API 轮次。末轮再请求工具则返回 `turn_limit` |
| `max_calls` | 常规 8，报告 32 | 全部轮次的本地工具总调用数。超额批次整批拒绝 |
| `max_output_tokens` | 4096 | 每轮向模型请求的输出 token 上限 |
| `max_tool_bytes` | 65536 | 每个本地结果回传的 UTF-8 字节上限。超出时给模型明确错误，不截断数据 |

输入问题和每个工具参数各限制为 65536 个 UTF-8 字节。工具参数须为有限数值组成的合法 JSON 对象，禁止重复键。函数名限定于本地目录，参数再由具体任务审核。重复调用标识、模型响应未完成、超额批次均可终止循环。客户端失败只返回 `client_request_failed`，避免将异常中的敏感信息发给模型。网络超时、自动重试和总费用由调用方配置。物理计算仍受各模块自己的资源预算约束。

接口依据 OpenAI 的[函数调用](https://developers.openai.com/api/docs/guides/function-calling)和[推理模型状态管理](https://developers.openai.com/api/docs/guides/reasoning)说明实现。离线测试未产生真实模型请求。
