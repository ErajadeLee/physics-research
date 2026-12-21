# Physics Research

[简体中文](README.zh-CN.md) · [Scientific benchmarks](docs/benchmarks.md) · [Report format](physics_dispatch/REPORTING.md) · [Release checklist](docs/release.md)

Physics Research turns a particle-physics field table into local calculations with inspectable inputs, equations and evidence. Use the Python CLI independently, connect an MCP client, or use the Codex skill to plan and interpret a study.

**Local release candidate 1.1.0rc1.** Project licensing is pending. See [Licensing status](LICENSING.md) and [Third-party software and data](THIRD_PARTY.md) before considering redistribution.

## First calculation

From a source checkout, create a fresh Python 3.10+ virtual environment. The combined package supplies all five modules. It installs NumPy, SymPy and mpmath. Installation may require a package index. Calculations and report verification then work offline. No API key is required.

```sh
python -m venv .venv
```

Activate it with `. .venv/bin/activate` on Linux or macOS, or `.\.venv\Scripts\Activate.ps1` in Windows PowerShell. Run from the checkout root.

```sh
python -m pip install .
python -I -B -X utf8 skills/physics-research/scripts/physics.py doctor
python -m physics_dispatch plan gauge --example sm-gauge
python -m physics_dispatch run gauge --example sm-gauge --full
```

The illustrative three-generation Standard Model returns $(b_3,b_2,b_Y)=(-7,-19/6,41/6)$ for $16\pi^2\,dg_i/d\ln\mu=b_i g_i^3$ and $Y_H=1/2$. The `gauge` task generates the equations. To integrate them use `running` with initial values and a scale interval. List all tasks and examples with `python -m physics_dispatch catalog`.

The optional finite-group catalog is excluded. See [external data](physics_core/data/PROVENANCE.md) to configure a copy you are authorized to use. The quickstart and scientific benchmarks run without it.

## Reproduce a report

[This small contract](examples/sm-check.json) asks for gauge anomaly checks and one-loop gauge coefficients. It uses the built-in SM field definitions. Previewing the plan invokes no physics solver. Choose a fresh output directory for each run.

```sh
python -m physics_dispatch report --inputs examples/sm-check.json --plan-only
python -m physics_dispatch report --inputs examples/sm-check.json --out research/sm-check
python -m physics_dispatch report-verify research/sm-check
```

Read `report.html` or `report.md`, then check `report.json` and the full `evidence/E*.json` records. `replay.json` holds the inputs for a fresh run. `environment.json` records the distribution and module versions, dependency versions, platform and a digest of calculation code and packaged input resources. Verification checks internal consistency. Physical interpretation, adequacy of controls and numerical convergence still need review.

**Check the physical verdict.** A completed run can refute a hypothesis. A symbolic spectrum can leave stationarity conditional. A negative scalar mode prevents a naive real one-loop energy ranking. An RG scale alone does not give a temperature or select a physical vacuum.

## Choose a calculation

| Question | Start here | Additional input or limitation |
| --- | --- | --- |
| Which interactions are allowed? | [Model Analysis](model_analysis/README.md) · `lagrangian` | A field table fixes representations. Allowed couplings can still vanish. |
| Are the gauge checks satisfied? | [Quantum Analysis](quantum_analysis/README.md) · `anomalies`, `evidence` | Inspect which channels were checked. |
| What is the broken-phase tree spectrum? | [Spectrum](model_analysis/SPECTRUM.md) · `spectrum` | Supply a breaking pattern and, for numerical rotations, parameters. |
| How do couplings evolve? | [Physics RGE](physics_rge/README.md) · `matter`, `running` | Supply bindings and initial data. Threshold maps must be explicit. |
| Is a chosen configuration stable? | [Vacuum study](model_analysis/ST_POINT.md) · `vacuum-study` | Specify backgrounds, bounds, gauge couplings and scale. A local search gives no general global proof. |
| How are results connected? | [Physics Core](physics_core/README.md) and [Dispatch](physics_dispatch/README.md) | Check model, parameter, basis and scale conventions across stages. |

The suite supports theoretical preparation for phenomenology. It does not supply general scattering amplitudes, decay rates, automatic Wilson matching, experimental likelihoods or a validated event-generator model.

## AI-assisted studies

Follow the [skill and MCP guide](docs/skill.md). A report session defaults to `scope_mode="strict"`. List authorized tasks and required controls explicitly. When `tasks` is omitted, a field table and configured inputs determine the required tasks. Review `planned_actions` before executing. Use `exploratory` only with explicit authorization. The ordinary four-tool interface has no research contract.

All computational examples above are local. A connected AI host may send conversation data and outputs to a provider. Review its settings before providing unpublished models. Keep proposed research separate from computed findings.

## Verification and development

```sh
python -B benchmarks/check.py
python -B -m unittest discover -s tests
```

The full test suite exercises the C99 accelerator and needs GCC or Clang. Regular calculations can fall back to Python. Tests that need the external catalog skip when it is absent. Read the [benchmark derivations and bilingual AI evaluation rubric](docs/benchmarks.md) and [development guide](CONTRIBUTING.md).
