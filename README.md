# Physics Research

[GitHub Releases](https://github.com/ErajadeLee/physics-research/releases) · [Sample report](examples/eta-report.md) · [简体中文](README.zh-CN.md) · [Skill and MCP](docs/skill.md) · [Calculation catalog](physics_dispatch/README.md) · [Scientific benchmarks](docs/benchmarks.md)

**1.1.0rc7** · [Apache-2.0 for original work](LICENSE) · [Data terms](LicenseRef-UVBuilder-Snapshot.txt) · [Cite the software](CITATION.cff)

Shi-Yu Li developed Physics Research in collaboration with Codex, OpenAI’s coding agent. **The main goal is to make it easy for Codex to call local physics modules when analyzing particle physics models.**

Start with a field table to enumerate interactions, check gauge anomalies or derive one-loop gauge coefficients. With the required breaking pattern, couplings and numerical inputs, you can also study mass spectra, matter running and vacuum candidates.

**You can also run the same calculations directly from Python or the command line.** Once the package and its dependencies are installed, all symbolic and numerical calculations can run locally without an LLM, an API key or an internet connection.

## Install the Codex skill in three steps

If Codex already provides Python 3.10+ and NumPy `>=1.24,<3`, **you can skip installing Python, running pip and installing the wheel**. The skill ZIP includes all five modules, SymPy 1.14.0 and mpmath 1.3.0.

1. **Download and extract** `PhysicsResearch-Codex-1.1.0rc7.zip` from the RC7 assets on [GitHub Releases](https://github.com/ErajadeLee/physics-research/releases) once published. GitHub’s automatic source ZIP requires a [build](#development). Open the extracted folder and locate the `physics-research` folder that contains `SKILL.md`.
2. **Copy the entire `physics-research` folder** into `%USERPROFILE%\.codex\skills\` on Windows or `~/.agents/skills/` on macOS and Linux. If upgrading, move the old copy outside the skill directories first.
3. **Restart Codex** and open a new chat in your project. Type `$physics-research` or select **Physics Research** from the skills menu, then describe your model or try this prompt.

> $physics-research Plan and run only the sm-gauge example. Give the one-loop gauge coefficients and explain the normalization.

The [Codex skill README](skills/physics-research/README.md#ask-codex) shows how to use the skill with your own model. You can describe the fields and their representations directly in the prompt or give Codex an existing field table.

## Which files do I need?

There is **one Codex skill** and **one Python distribution with five modules**. Choose the workflow you want. Both use the same local calculation code.

| I want to… | Use | What it contains |
| --- | --- | --- |
| Ask Codex to study a model | `PhysicsResearch-Codex-1.1.0rc7.zip` | One skill, launchers, all five modules, SymPy and mpmath. A compatible Codex runtime supplies Python and NumPy. |
| Compute from a terminal, notebook or Python application | `physics_research_suite-1.1.0rc7-py3-none-any.whl` | Five importable modules and the `physics-research` command. Works without Codex. |
| Inspect the code, run tests or build either package | Git checkout or `PhysicsResearch-1.1.0rc7-source.zip` | All sources, examples, tests, documentation and build scripts. |

**Starting from a GitHub clone or source ZIP?** The skill source lives in [skills/physics-research](skills/physics-research/README.md). Its [SKILL.md](skills/physics-research/SKILL.md) tells Codex how to plan, check assumptions and present results. The five top-level Python directories perform the work. To build a portable ZIP from this checkout, see [Development](#development). The released Codex ZIP is ready to extract.

## 1. Use the Codex skill

If the skill does not appear after restarting Codex, check the path to `SKILL.md`. An extra folder created during extraction can prevent discovery.

| Platform | Installed file |
| --- | --- |
| Windows | `$HOME\.codex\skills\physics-research\SKILL.md` |
| macOS or Linux | `$HOME/.agents/skills/physics-research/SKILL.md` |

If you already have a field table, give Codex its path and ask for a plan.

> $physics-research Read my fields.json. List the required checks and missing inputs. Stop after planning.

### Optional check

In Windows PowerShell, run

```powershell
& "$HOME\.codex\skills\physics-research\scripts\physics.ps1" doctor
```

On macOS or Linux, run

```sh
sh "$HOME/.agents/skills/physics-research/scripts/physics.sh" doctor
```

If Windows blocks the script, use the [direct Python command](skills/physics-research/README.md#if-the-launcher-cannot-find-python-or-numpy).

Look for `status=ready` and `finite_group_count=312`. If no compatible runtime is found, point `PHYSICS_PYTHON` to an existing Python executable with NumPy, or set up Python and NumPy separately. See the [skill guide](docs/skill.md) for interpreter selection, troubleshooting and optional MCP setup.

Keep models and reports in your project. The calculation code runs locally. Codex or another AI client may need network access and may transmit prompts or inputs to its service. Review the client’s data settings before sharing unpublished work.

## 2. Run the Python suite directly

Create a Python 3.10+ environment with `python -m venv .venv`. Activate it with `.\.venv\Scripts\Activate.ps1` in PowerShell or `. .venv/bin/activate` on Linux and macOS.

From the folder containing the downloaded **wheel**, install it with

```sh
python -m pip install ./physics_research_suite-1.1.0rc7-py3-none-any.whl
```

For a **source checkout** use `python -m pip install .` from the repository root instead. Both methods install NumPy, SymPy and mpmath. Installation may need access to a package index. The calculations below run offline without an API key.

```sh
physics-research catalog
physics-research plan gauge --example sm-gauge
physics-research run gauge --example sm-gauge
```

The equivalent Python entry point is `python -m physics_dispatch`. In `summary.coefficients` expect `color = -7`, `weak = -19/6` and `Y = 41/6` for the three-generation Standard Model with $Y_H=1/2$ and $16\pi^2 dg_i/d\ln\mu=b_i g_i^3$. This example derives the coefficients. Use `running` with initial values and a scale interval to evolve the couplings.

In a notebook, use the same dispatcher directly.

```python
from physics_dispatch import invoke

inputs = {"example": "sm-gauge"}
plan = invoke("physics_plan", {"goal": "gauge", "inputs": inputs})
if plan["status"] == "ready":
    result = invoke("physics_run", {"task": "gauge", "inputs": inputs})
    print(result["summary"]["coefficients"])
```

## What each Python module does

The skill translates a research request into structured inputs. The dispatcher accepts those same inputs from Python and the CLI. The computational modules share Physics Core.

```mermaid
flowchart TD
    A["Codex + Physics Research skill"] --> D["physics_dispatch"]
    B["Python API or CLI"] --> D
    D --> M["model_analysis"]
    D --> Q["quantum_analysis"]
    D --> R["physics_rge"]
    D --> C["physics_core"]
    M --> C
    Q --> C
    R --> C
```

| Module | Role | First command or task |
| --- | --- | --- |
| [physics_dispatch](physics_dispatch/README.md) | Connects the other modules, checks inputs and exports verifiable reports. Also provides the optional MCP server. | `python -m physics_dispatch catalog` |
| [physics_core](physics_core/README.md) | Validates field tables and computes representations, tensor products and invariants. | `python -m physics_core scope` |
| [model_analysis](model_analysis/README.md) | Builds classical interactions, symmetry-breaking chains and tree-level spectra. | `lagrangian`, `spectrum` |
| [quantum_analysis](quantum_analysis/README.md) | Checks gauge anomalies and candidate currents and computes loop potentials. | `anomalies`, `coleman-weinberg` |
| [physics_rge](physics_rge/README.md) | Derives one-loop equations and evolves parameters across specified scales. | `gauge`, `running`, `thresholds` |

The modules share the [UVBuilder 0.23.0 catalog](physics_core/data/PROVENANCE.md). Try `python -m model_analysis finite 12 3 --tensor 4 4` to decompose two A₄ triplets into three singlets and two triplets. All 312 groups are available offline.

## What can I compute from a field table?

| Goal | Inputs beyond a supported field table |
| --- | --- |
| Inspect representations, construct classical interactions, check continuous gauge anomalies or derive one-loop gauge coefficients | None for the basic `inspect`, `lagrangian`, `anomalies` and `gauge` tasks. Check the applicable gauge factors and the reported coverage. |
| Test one cyclic factor | For `evidence`, supply `config.discrete` with its ID. A check of each factor alone can miss a joint anomaly. See [discrete checks](physics_dispatch/REPORTING.md#discrete-anomaly-checks). |
| Derive a tree-level spectrum | `spectrum` needs a symmetry-breaking specification (`breaking`). Numerical masses also need parameter values. |
| Derive matter beta functions or run couplings | `matter` needs a parameter binding. `running` needs initial conditions and a scale interval in `config`, plus a binding for matter running. |
| Compare classical and fixed-scale one-loop vacuum candidates | `vacuum-study` needs a parameter binding and a numerical configuration, including the background and search settings for the chosen model. |

A ready plan checks prerequisites. Confirm the normalized fields and conventions before interpreting the results. See the [input catalog](physics_dispatch/README.md#task-inputs) for the full task list.

## Worked example from fields to a report

Take the three-generation Standard Model and add one complex scalar doublet η in `(1, 2, +1/2)` under `SU(3)c × SU(2)L × U(1)Y`. Use $Q=T_3+Y$. Only η is odd under a global Z₂. The [input contract](examples/eta-study.json) requests just the one-loop gauge coefficients. [Read the computed report](examples/eta-report.md) or reproduce it from the source root with the installed CLI.

```sh
physics-research report --inputs examples/eta-study.json --plan-only
physics-research report --inputs examples/eta-study.json --out research/eta-study
physics-research report-verify research/eta-study
```

The plan lists one `gauge` action with zero executions. In the report, check the η row for `Y = 1/2` and `Z2 = 1` (odd). Finding E1 gives `color = -7`, `weak = -3` and `Y = 7`. At one loop the extra doublet shifts the weak and hypercharge coefficients by +1/6 each. Reversing the hypercharge sign or changing the parity leaves these three coefficients unchanged, so check the field table independently.

## Export a research report

From the source root, the [example contract](examples/sm-check.json) requests only the gauge anomaly checks and one-loop gauge coefficients. In the skill ZIP use `scripts/suite/examples/sm-check.json` with the skill launcher. The wheel installs a copy under `share/physics-research/examples/` in the environment. Always choose a new output directory.

```sh
physics-research report --inputs examples/sm-check.json --plan-only
physics-research report --inputs examples/sm-check.json --out research/sm-check
physics-research report-verify research/sm-check
```

Read `report.html` or `report.md` first. English is the default. Add `--language zh` or `--language both` to the export command for Chinese or bilingual views. User input and bilingual evidence remain intact in JSON. See the [report guide](physics_dispatch/REPORTING.md) for strict task scope, controls, evidence files and replay.

Verification checks the records. A completed calculation can still refute a hypothesis. A negative scalar mode prevents a naive real one-loop vacuum ranking. RG scale alone does not establish temperature or vacuum selection. The suite prepares theoretical inputs for phenomenology. It does not compute general scattering amplitudes, decay rates or experimental likelihoods.

## Development

To **build the skill from source**, run both commands from the repository root in a dedicated Python 3.10+ build environment. The first command installs the pinned dependencies for the builder and may need a package index or local cache.

```sh
python -m pip install --only-binary=:all: --require-hashes --no-deps -r tools/skill-requirements.txt
python -B tools/package_physics_skill.py
```

The result is `dist/PhysicsResearch-Codex-1.1.0rc7.zip`. Users who downloaded the Codex ZIP can skip the build. The wheel and regular source installation use their usual Python dependencies.

From the source root run `python -B benchmarks/check.py` and `python -B -m unittest discover -s tests`. The full tests need GCC or Clang for the C99 accelerator. Regular calculations can fall back to Python. See [contributing](CONTRIBUTING.md) and the [release checklist](docs/release.md).

## License and citation

Copyright 2026 Shi-Yu Li. The project's original work is licensed under the [Apache License, Version 2.0](LICENSE). The [UVBuilder snapshot notice](LicenseRef-UVBuilder-Snapshot.txt) grants no additional downstream redistribution rights for the data. See the [licensing guide](LICENSING.md), [NOTICE](NOTICE) and [third-party information](THIRD_PARTY.md) for the bundled data and dependencies.

If you use Physics Research in a publication, please cite the version you used. [CITATION.cff](CITATION.cff) provides the citation details. Citation is voluntary.
