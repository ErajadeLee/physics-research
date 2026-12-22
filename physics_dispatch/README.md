# Physics Dispatch

[简体中文](README.zh-CN.md) · [Research reports](REPORTING.md) · [Local MCP](MCP.md) · [Responses client](RESPONSES.md)

Physics Dispatch is the Python entry point for the four calculation modules. It checks inputs, coordinates the requested steps and records the results. Run it directly from Python or a terminal, or let a client call its tools. Local commands require no AI account or API key.

The **Codex skill** uses `SKILL.md` to guide the agent through planning and interpretation. The **Python suite** performs the calculations. Both the Codex ZIP and the independent Python wheel include this dispatcher and the four calculation modules.

## First calculation

### With the Codex ZIP

Extract the complete `physics-research/` folder from `PhysicsResearch-Codex-1.1.0rc7.zip`. If upgrading, move the previous version outside all skill search directories before placing the new folder. Do not merge versions. Check for `$HOME\.codex\skills\physics-research\SKILL.md` on Windows or `$HOME/.agents/skills/physics-research/SKILL.md` on macOS and Linux. Restart Codex.

The ZIP includes the five modules in `scripts/suite/` and SymPy 1.14.0 and mpmath 1.3.0 in `scripts/vendor/`. If the host supplies Python 3.10+ and NumPy `>=1.24,<3` through a compatible Codex runtime, you can use the skill immediately without Python commands, pip, a wheel or a source build. Local calculations run offline. An AI client may connect to an external service.

For an optional check in Windows PowerShell, run

```powershell
& "$HOME\.codex\skills\physics-research\scripts\physics.ps1" doctor
```

On macOS or Linux, run

```sh
sh "$HOME/.agents/skills/physics-research/scripts/physics.sh" doctor
```

If no compatible runtime is found, set `PHYSICS_PYTHON` to an existing interpreter with NumPy or prepare a separate Python and NumPy environment. To use the skill launcher in the examples below, replace `doctor` with the arguments that follow `python -m physics_dispatch`.

### With the standalone Python suite

In a Python 3.10+ virtual environment, install the downloaded wheel or run `python -m pip install .` from the source root. The installer handles NumPy, SymPy and mpmath.

```sh
python -m physics_dispatch catalog
python -m physics_dispatch plan gauge --example sm-gauge
python -m physics_dispatch run gauge --example sm-gauge --full
```

The Standard Model example gives the one-loop coefficients $(-7,-19/6,41/6)$ in the order $(SU(3), SU(2), U(1)_Y)$ with $Y_H=1/2$. To obtain a trajectory, use `running` and supply initial conditions and scales. For a complete receipt on disk, add `--out gauge.json` to `run`. Choose a new path for each run.

## Modules and tools

| Python module | Responsibility |
| --- | --- |
| `physics_core` | Field tables, group theory, invariant tensors, real algebra and numerical primitives |
| `model_analysis` | Classical operators, symmetry breaking, spectra and tree-level vacuum searches |
| `quantum_analysis` | Anomaly checks, quantum evidence and one-loop effective potentials |
| `physics_rge` | Beta functions, flow integration, event detection and threshold matching |
| `physics_dispatch` | Task selection, input checks, orchestration, evidence and report export |

| Tool | CLI command | Arguments for the tool | Result |
| --- | --- | --- | --- |
| `physics_catalog` | `catalog` | `{}` | 33 tasks, required and optional inputs, 18 named examples |
| `physics_example` | `example NAME` | `name` | A copy of an illustrative input |
| `physics_plan` | `plan TASK` | `goal` and `inputs` | Steps, missing fields and readiness |
| `physics_run` | `run TASK` | `task`, `inputs` and optional `detail` | Summary by default, or inputs and stage reports with `detail="full"` |

Tool calls use inline JSON objects. CLI users can pass `--inputs file.json` instead of a preset. To modify a preset, fetch its `inputs` and edit the copy. Do not include the `example` tag in the edited object. Compare the model identifier and `input_id` across the plan and execution. Each stage has a `result_id` computed from its report. The `receipt_id` also covers versions, execution records and conclusions. Digests detect inconsistencies but cannot authenticate the author.

```python
from physics_dispatch import invoke

request = invoke("physics_example", {"name": "ma-demo"})["inputs"]
request["running"]["samples"] = 241
request["refine"] = 16
plan = invoke("physics_plan", {"goal": "ma-parity", "inputs": request})
if plan["status"] == "ready":
    receipt = invoke("physics_run", {"task": "ma-parity", "inputs": request, "detail": "full"})
    print(receipt["status"], receipt["summary"]["scan"]["changes"])
else:
    print(plan["missing"])
```

## Task inputs

Use a raw field table with `report --model fields.json`. For `plan gauge --inputs gauge.json` and `run gauge --inputs gauge.json`, wrap the table as the value of `model`. For `report --inputs`, provide a research contract with a model, authorized tasks and optional actions. Planning checks prerequisites. Verify the field assignments independently.

For discrete anomalies, `evidence` accepts an array of individual factor IDs in `config.discrete`. See [discrete anomaly checks](REPORTING.md#discrete-anomaly-checks) for partial results, residues and the standalone joint command.

`model` is a field table. `binding` selects a parameter family associated with that table. `config` carries task-specific settings. Request the current `catalog` for the exact input keys. A `ready` plan means that the required top-level inputs are available. Solvers check the detailed assumptions during execution.

| Tasks | Required keys | Optional keys or constraints |
| --- | --- | --- |
| `inspect`, `lagrangian`, `anomalies` | `model` | Normalization, classical interactions or gauge checks |
| `gauge` | `model` | `config` |
| `contract`, `real-solve`, `differential`, `orthant2`, `quadratic-box` | `config` | Independent mathematical problems |
| `break`, `classify-cp`, `vacuum-stability`, `export-rge`, `protection`, `spurions`, `parameter-count` | `model`, `config` | The configuration must match the model |
| `chains` | `model`, `ir` | `config` |
| `spectrum` | `model`, `breaking` | `config` |
| `matter` | `model`, `binding` | `config` for gauge settings |
| `ungauged`, `inert-vacuum`, `coleman-weinberg` | `config` | Independent action, doublet potential or fixed backgrounds |
| `evolve`, `events`, `rg-stability` | `config` | `system` for a previously generated flow |
| `running` | `model`, `config` | Add `binding` for matter beta functions or `config.monitors` for event detection |
| `thresholds` | `config` | Supply the directed sequence of regimes and matching maps |
| `evidence` | `model`, `config` | `classical`, `system` |
| `ma-parity` | `running` | `cw`, `refine`. See the model restrictions below |
| `background-spectrum`, `component-vacuum`, `radiative-vacuum`, `vacuum-study` | `model`, `binding`, `config` | `cache`. The combined study also accepts `precision` and `check_scale` |

## Ma parity study

`ma-parity` uses the bundled `ma_symmetry_fields`, `rg_ma_one` and `protection_ma_one` conventions. It assumes one active neutral Yukawa entry and its Majorana mass, a top Yukawa and a real two-doublet potential. Supply all 13 initial values. Use GeV for masses and scales and GeV² for squared masses. Adding Ω or Σ, more active flavor entries or new potential terms requires different equations. Use general tasks for the parts that apply.

The dispatcher checks the model, one-loop projection, anomalies and zero-coupling relations before evolving the supplied point. `lambda5_zero` concerns the invariant hyperplane. `satisfied_at_start` identifies whether the point starts on it. A projection that fails closure stops the study. Interpret prematurely terminated flows only over the interval reached.

The tree-level scan looks for changes in phase, parity or boundedness. After a complete evolution it can refine up to 16 brackets by reintegration. `refine` sets the number of interior points, equally spaced on a logarithmic scale, from 0 to 16 with a default of 8.

A zero crossing and a change of vacuum are distinct observations. Check whether the corresponding stationary point exists. `min_inert_odd_m2` is the smallest odd scalar curvature at the inert stationary point. Compare the classifications on both sides of a numerical root. Custom polynomial events carry no built-in interpretation.

The default loop comparison checks neutral backgrounds and the inert stationary point at the endpoints and on either side of up to eight changes. A negative squared mass invalidates a naive ranking by the real one-loop energy. Use `cw=false` for tree-level tracking only. Read diagnostics for `partial` results. This study omits threshold matching, full one-loop reminimization, finite-temperature dynamics and all-orders conclusions.

## Coupled scalar models

Choose `background-spectrum` for one point, `component-vacuum` for a classical search, `radiative-vacuum` for a fixed-scale loop search, or `vacuum-study` for the combined workflow. The illustrative singlet–triplet study below compares the supplied parameters at a second scale of 180 GeV. A fixed-input comparison is distinct from RG evolution.

```python
from physics_dispatch import invoke

opts = dict(example="st-vacuum", check_scale=180, precision="checked", cache=True)
plan = invoke("physics_plan", dict(goal="vacuum-study", inputs=opts))
if plan["status"] == "ready":
    result = invoke("physics_run", dict(task="vacuum-study", inputs=opts, detail="full"))
    print(result["status"], result["summary"]["precision_check"])
    print(result["summary"]["fixed_input_scale"]["diagnostics"])
```

`precision="checked"` repeats the primary loop search with tighter tolerances. Use `standard` for a single search. Caching is off by default. With `cache=True` one process can reuse up to four validated actions. Call `physics_dispatch.vacua.clear_action_cache()` to clear them.

For your own model, inspect the `st-vacuum` inputs, then rebuild `model`, `binding` and `config` together. A coefficient index depends on the field table. Matching coordinate counts alone cannot establish that the actions agree.

## AI and research reports

To use an agent, start Codex with the skill installed or connect a [local MCP server](MCP.md). An application can also use the optional [Responses integration](RESPONSES.md) with explicit consent for remote requests. For a user-supplied field table, try this prompt.

> Inspect my SU(5) field table, then plan continuous gauge anomaly checks and one-loop gauge beta functions. Identify missing inputs and stop before running the checks.

For a reproducible investigation, use a [research contract](REPORTING.md). The contract fixes the model, required tasks and permitted controls. Review the planned actions and missing inputs before executing. The ordinary four-tool interface runs independently of a contract. The Markdown and HTML reports default to English. Use `report --language zh` or `report --language both` for Chinese or bilingual views.
