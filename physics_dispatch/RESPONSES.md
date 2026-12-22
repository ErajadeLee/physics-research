# Connect an application through the Responses API

[简体中文](RESPONSES.zh-CN.md) · [Task reference](README.md) · [Research contracts](REPORTING.md) · [Local MCP](MCP.md)

Run `python -m pip install .` at the repository root to install the local calculation modules, dispatcher and dependencies. The optional Responses interface uses a caller-supplied client. Only an explicit call to `run_responses` sends model requests.

## Choose an interface

- For a local calculation without a model service, call `physics_dispatch.invoke` or use `python -m physics_dispatch`.
- For a Codex session, use the skill or connect a [local MCP server](MCP.md).
- For an application that calls the Responses API, supply a compatible client and a model that supports function calling. These calls may incur charges.

## Example with an external client

Use this example only with authorization to send the prompt, tool descriptions and returned calculation data to the configured service. Install the optional SDK with `python -m pip install openai`. Provide `OPENAI_API_KEY` and `OPENAI_MODEL` through the calling environment. Keep credentials out of prompts, tool inputs and shared reports. The adapter sets `store=False` for Responses storage. Review the service's data handling policies separately.

```python
import os
from openai import OpenAI
from physics_dispatch.responses import run_responses

client = OpenAI(timeout=90.0, max_retries=0)
report = run_responses(
    client,
    model=os.environ["OPENAI_MODEL"],
    prompt=(
        "Plan and run the supplied ma-demo example. Distinguish a sign change "
        "in the inert doublet mass squared, parity at the tree-level global "
        "minimum and a one-loop background comparison. What remains "
        "undetermined by the scale evolution?"
    ),
)
print(report["status"], report["reason"])
print(report["text"])
for step in report["trace"]:
    print(step)
```

For planning only, set `allowed_tools=["physics_catalog", "physics_example", "physics_plan"]`. Calls to functions outside this list never reach the local dispatcher.

## Read the result

The model can inspect `physics_catalog`, expand an example using `physics_example` and check missing inputs with `physics_plan`. It can ask the user for missing parameters or call `physics_run` and decide whether a follow-up is needed. A conversation can end without invoking a solver.

Inspect `trace` for tool names, sequence numbers, recognized tasks or examples, status and SHA-256 digests. The adapter returns each round's output items in order and links tool results using `call_id`. It keeps intermediate model history in memory. The final trace omits raw conversation history, model reasoning, credentials and request IDs. Preserve the exact physics inputs and local receipts separately for independent replay.

`status="complete"` means the model returned final text. An empty `trace` means it invoked no tools. Check individual tool statuses, diagnostics and scientific limits before using any result.

## Attach a research session

`allowed_tools` filters function names. To restrict the tasks available to `physics_run` and `physics_plan`, pass a preconfigured `ReportSession` from the host. The default `scope_mode="strict"` permits required tasks and only those controls listed in `required_controls`. Suggestions marked `authorized=false` cannot run. Select `scope_mode="exploratory"` only with the researcher's permission to add follow-ups. The model cannot change a bound contract.

Set `require_interpretation=True` in the [research contract](REPORTING.md) to require bilingual interpretations for completion. Each required comparison needs a note that cites both the baseline and its control.

The caller can configure a `ReportSession` with the model and objectives, then pass it as `report_session`. The model chooses tasks, controls and follow-up checks within that scope. It can inspect the contract with `physics_report_plan`, check gaps or record bilingual notes citing evidence IDs with `physics_report_review`, and check the report with `physics_report_validate`. Omitting the session preserves the original tools and return format.

For a required baseline task, `inputs={}` uses the configured inputs. The caller can list tasks in `required_controls` to require a baseline and a separate control for each. The agent chooses a physically relevant comparison within the `control_fields` listed for that question in the plan.

Every additional calculation or control requires a public motivation (`reason`) and a physical question (`test`) in `physics_run`. A `needs_control` status means a completed baseline still needs a valid comparison. Pass the same task's latest baseline evidence ID as `control_of` to both `physics_plan` and `physics_run`. Supply only changed top-level fields. Preserve unchanged settings inside a replacement object such as `config`.

For a full report, the instructions ask the agent to submit a `kind="interpretation"` note through `physics_report_review` once results are available. Use `zh` and `en` to explain physical significance, limits and differences between runs. Cite the relevant IDs in `evidence`. Where competing explanations matter, state a testable `hypothesis`, compare predictions against the evidence and propose a discriminating test in `next_step`. Keep notes public and scientific. The software checks references. The interpretation still needs scientific review.

The example assumes the caller has supplied `field_table`, `question`, `client` and `model_name`. Use this client only with permission to send the question and tool outputs to the configured service. Permitted report tools may disclose the model definition, objectives and calculation evidence.

```python
from physics_dispatch.reporting import ReportSession
from physics_dispatch.responses import run_responses

session = ReportSession(field_table, tasks=["anomalies", "gauge"], objective=question)
result = run_responses(client, model=model_name, prompt=question, report_session=session)
print(result["status"], result["reason"])
print(result["report"]["research_status"], result["report"]["report_status"])
```

The host builds `result["report"]` from local session evidence on normal completion, budget exhaustion or client failure. This step makes no additional model request. The final answer does not count as evidence. Check conversation status, research progress and report validation separately.

After inspecting the report, the host can call `session.export("new-study", stop_reason=result["reason"])` to write a new local bundle. HTML and Markdown use English by default. Set `language="zh"` or `language="both"` on the export call to choose Chinese or bilingual views. Evidence and notes keep their bilingual fields.

## Budgets and error handling

Report mode defaults to 14 model turns and 32 tool calls to allow for planning, controls and review. Explicit limits override each default independently. The contract's separate limits on runs, controls, notes and elapsed time still apply. Additional model requests may incur additional costs.

| Argument | Standard default | Report default | Behavior |
| --- | ---: | ---: | --- |
| `max_turns` | 6 | 14 | Counts API turns including the final answer. A request for tools on the last turn yields `turn_limit`. |
| `max_calls` | 8 | 32 | Limits tool calls across all turns. The host rejects the entire batch if it exceeds the remaining budget. |
| `max_output_tokens` | 4096 | 4096 | Maximum requested model output per turn |
| `max_tool_bytes` | 65536 | 65536 | Maximum UTF-8 bytes for each tool response. Larger results yield an error without sending truncated scientific data. |

The prompt and each tool argument object have a separate 65,536-byte UTF-8 limit. Argument objects must be valid JSON with unique keys and finite numbers. A repeated call ID, incomplete response or oversized batch can end the loop. Client errors return `client_request_failed` without exposing the exception. The caller configures timeouts, retries and total costs. Each physics solver has its own resource limits.

## Offline tests

These tests use simulated clients and require no API credentials.

```sh
python -B -m unittest discover -s tests -p test_dispatch_responses.py -v
python -B -m unittest discover -s tests -p test_report_responses.py -v
```

See the OpenAI guides to [function calling](https://developers.openai.com/api/docs/guides/function-calling) and [reasoning model state](https://developers.openai.com/api/docs/guides/reasoning).
