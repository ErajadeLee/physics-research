# From a model definition to a research report

[简体中文](REPORTING.zh-CN.md) · [Task reference](README.md) · [Local MCP](MCP.md) · [Responses client](RESPONSES.md)

Start with the physics question and the evidence needed to answer it. To test whether a symmetry protects a parameter relation across scales, distinguish classical symmetry, closure of the operator basis and running at the specified loop order. If the vacuum realization also matters, add a separate vacuum question with its own inputs.

| Layer | Responsibility | Interface |
| --- | --- | --- |
| Research Contract | The owner fixes the model, objectives, questions and evidence requirements | `ReportSession`, `physics_report_plan` |
| Autonomous Research | The agent orders tests and designs comparisons within the authorized scope | `physics_plan`, `physics_run`, `physics_report_review` |
| Scientific Validation | The host checks evidence and limits claims. Researchers review the interpretation | `physics_report_validate`, `physics_report_generate`, `report-verify` |

## Plan a task before execution

With Physics Research installed, run the following command from the directory containing your field table. Replace `fields.json` with its path. Planning runs no physics solver and makes no model service requests. The `questions` array lists missing inputs, scope and fields that can vary in a control.

```sh
python -m physics_dispatch report --model fields.json --plan-only
```

On Windows in the source checkout you can substitute `& .\run_physics.ps1` for `python -m physics_dispatch`. The default scope covers the normalized model and classical interactions. Continuous gauge factors add `gauge` for one-loop gauge beta functions and, with fermions, anomaly checks. For numerical evolution, add `running` with initial conditions and scales. Scalar, flavor and discrete structure can suggest further questions.

### Discrete anomaly checks

For a field table with fermions and explicit cyclic **gauge** factors, the default contract supplies one check per factor when you have not supplied your own `evidence` configuration or a task list. For an explicit contract, request `evidence` and use e.g. `"inputs": {"evidence": {"config": {"discrete": ["Z3"]}}}`. To reproduce the single-factor case in this repository, use [the Z₃ triplet](../quantum_analysis/examples/spin_z3_triplet.json).

Keep coverage and physical conclusions separate. The continuous test does not establish discrete consistency. In the triplet example the aggregate execution is `partial`, but `discrete_status.Z3` is `failed` and the cubic residue is 6 modulo 18. This refutes the tested anomaly-free condition. A global anomaly can obstruct gauging the symmetry without invalidating a theory that treats it as global. Summaries show up to 12 residue checks, with failures first. Inspect the full receipt for every channel.

The `evidence` configuration accepts individual cyclic factors only. A product can have a mixed anomaly even if each factor passes. Use the standalone Quantum Analysis command for a joint test. Its output is separate from the report contract. From the source root, run

```sh
python -m quantum_analysis joint --model quantum_analysis/examples/joint_z3.json --factors A B
```

See the [Quantum Analysis guide](../quantum_analysis/README.md) for assumptions and coverage.

## Define a research contract

This example defines a general research contract. Supply the owner's field table in `fields.json` and [running task](README.md) inputs in `running.json`. The latter contains `config` and, for matter running, `binding`. Keep numerical parameters separate from the field table. Adjust questions and budgets before creating the session.

```python
import json
from physics_core import read_model_document
from physics_dispatch.reporting import ReportSession

settings = {
    "model": read_model_document("fields.json"),
    "scope_mode": "strict",
    "objective": "How do initial conditions affect the scale reached?",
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

`objective` records the motivation. The researcher chooses the required `tasks` to address it. Omitting `tasks` makes the field-derived defaults and all tasks in `inputs` required. The default `scope_mode="strict"` permits planning and running only required tasks. Inputs outside an explicit task list are rejected. Suggestions in `questions` marked `authorized=false` remain unavailable even when their status is `ready`.

Strict mode permits controls only for tasks in `required_controls`. Use `scope_mode="exploratory"` only with the researcher's permission to add follow-ups. Within the budget this permits additional tasks and controls for the same model. Independent calculations still require an entry in `tasks` or `inputs`. Start a new session to change the mode, field table, baseline or scope.

`required_controls` defaults to an empty list. Each listed task needs at least one completed control with an interpretable outcome. The optional `require_interpretation` flag defaults to false. When enabled, each required question needs a bilingual interpretation citing its baseline and any required control together. Gaps remain visible as `needs_control` or `needs_interpretation`.

## Choose tasks and controls

The agent chooses tools in response to evidence. There is no prescribed execution order. Each additional calculation or control records a public motivation in `reason` and a physical test in `test`, such as distinguishing mechanisms, checking a limit or testing numerical sensitivity. The report retains public research notes and evidence.

| Tool | Use |
| --- | --- |
| `physics_report_plan` | Read the fixed contract, limits and gaps |
| `physics_plan` | Check prerequisites with `goal` and `inputs` |
| `physics_run` | Run a task and receive its local evidence ID |
| `physics_report_review` | List unresolved tasks or append a note |
| `physics_report_validate` | Verify receipts, coverage and review requirements |
| `physics_report_generate` | Return the current structured report |

Use `inputs={}` for the baseline. For a control, pass `control_of` to both planning and execution, referencing the same task's baseline ID. Supply only changed top-level objects, such as a full replacement `config` retaining its unchanged entries. See `questions[].control_fields` for permitted changes. Controls cannot replace the model, action binding, flow equations or threshold maps. Presets can only be selected in the contract and are marked as illustrative.

Notes use `hypothesis`, `interpretation` or `next_step`, each with `zh` and `en`. Interpretations need an `evidence` array of existing calculation IDs. Discuss why a mechanism succeeds or fails, plausible alternatives and what calculation or measurement could discriminate between them. Uncomputed observables belong in proposals for future work.

| Limit | Meaning | Default | Range |
| --- | --- | ---: | ---: |
| `max_runs` | Runs including controls | 12 | 1–64 |
| `max_controls` | Controls | 4 | 0–32 |
| `max_notes` | Notes | 24 | 0–100 |
| `max_seconds` | Session duration in seconds | 600 | 1–86400 |

Elapsed time is checked before a calculation or a new note. An active solver proceeds under its own resource limits. Existing records can still be inspected and exported after exhaustion. Model turns, API calls and cost limits are managed separately.

### Optional AI assistance

Pass a preconfigured session to the [Responses client](RESPONSES.md), or start an independent [local MCP](MCP.md) session with `--report-contract contract.json`. Ordinary mode retains its four tools. Obtain user authorization before sharing questions, inputs or results with an external model. The following call can incur costs when configured with an external client.

```python
from physics_dispatch.responses import run_responses

# client and model_name are supplied by the authorized host.
answer = run_responses(client, model=model_name, prompt=settings["objective"],
                       report_session=session)
print(answer["status"], answer["report"]["research_status"])
if answer["report"]["report_status"] == "complete":
    session.export("new-study", stop_reason=answer["reason"])
```

## Export, verify and replay

The CLI performs offline planning, execution and replay. Omit `actions` to run required baseline tasks. Alternatively add an `actions` array to the contract JSON, with entries containing arguments to `physics_run` or a `{"note": ...}` object. The CLI leaves unspecified controls and interpretations open. Each output must use a new directory.

The CLI checks permissions, input structure and references for the entire sequence before starting a calculation. An out-of-scope action anywhere in the sequence stops execution before the first run. `--plan-only` returns `planned_actions` without invoking solvers or a model service. Tasks with missing inputs receive no evidence ID. Execution rechecks projected references against actual receipts and enforces budgets.

```sh
python -m physics_dispatch report --inputs contract.json --plan-only
python -m physics_dispatch report --inputs contract.json --out baseline
python -m physics_dispatch report-verify baseline
python -m physics_dispatch report --inputs baseline/replay.json --plan-only
python -m physics_dispatch report --inputs baseline/replay.json --out recomputed
python -m physics_dispatch report-verify recomputed
```

### Choose the display language

Markdown and HTML default to English. Pass `--language en` for English, `--language zh` for Chinese or `--language both` for both languages. For example, the next command replays the baseline and writes Chinese views into a fresh directory.

```sh
python -m physics_dispatch report --inputs baseline/replay.json --language zh --out replay-zh
```

In Python, pass `language="en"`, `language="zh"` or `language="both"` to `ReportSession.export`, `render_html`, `render_markdown` or `physics_dispatch.reporting.bundle.export_report`. Rendering an existing structured report lets you read it in another language without recalculating.

```python
from physics_core import read_model_document
from physics_dispatch.reporting import render_markdown

report = read_model_document("baseline/report.json")
print(render_markdown(report, language="both"))
```

The language setting applies to the two readable views only. Structured evidence and notes retain both `en` and `zh` fields. The renderer preserves user-supplied names, objectives and free text without machine translation. Leave the files in a verified bundle intact and save additional views elsewhere.

### Interpret the evidence

`report.json` contains the contract, normalized model, coverage, findings and limits. Files such as `evidence/E1.json` hold full inputs and stage receipts. `replay.json` contains calculation actions and notes for local re-execution. Replay does not repeat the model conversation. Versions, environment and stopping reason can affect results or the report ID.

New reports include `environment.json` with the display language, package and dependency versions, platform information and a code digest. `report-verify` checks the manifest's digest and link to the report. Earlier reports can be verified under their original contracts. Re-executing a legacy `replay.json` without `scope_mode` defaults to strict mode. Review the tasks and controls and run `--plan-only` first.

| Field | Meaning |
| --- | --- |
| `execution_status` | Did the attempted calculations finish? |
| `research_status` | Were the required questions and evidence obligations covered? |
| `report_status` | Are the records complete and internally consistent? |
| `findings[].verdict` | Supported, refuted, mixed, conditional, computed, undetermined or not evaluated within scope |
| `review_required`, `review_reasons` | Interpretations, comparisons, mixed results, independent calculations or gaps needing review |

A negative result can fully answer a question. Independent tasks apply to their own inputs. A running mass sign change cannot select a vacuum. RG scales and temperatures are separate quantities. A local minimum in selected directions cannot prove global stability. Negative modes invalidate a real one-loop ranking. A `completed` study covers only its declared obligations.

`report-verify` reconstructs the report from full receipts, checking inputs, stages, observation references, digests and both views. Internal consistency cannot authenticate the source or establish the truth of a prose interpretation. Physical mechanisms, the discriminatory power of controls and extrapolations beyond computed regions still need scientific review.
