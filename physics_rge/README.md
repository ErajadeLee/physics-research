# Physics RGE 0.3.0

[简体中文](README.zh-CN.md)

Physics RGE generates one-loop beta functions, integrates real systems of ordinary differential equations, locates zeros along a trajectory and checks whether parameter relations survive running. It is a Python calculation module. You can use it without an AI client, a skill or an API key.

## First calculation

Use Python 3.10 or later. From the source root, install the suite once in your virtual environment and run the following commands. If the wheel is already installed, skip the installation step. Example paths below are relative to the source root.

```sh
python -m pip install .
python -m physics_rge scope
python -m physics_rge gauge --model physics_rge/examples/gauge_sm.json
```

The three-generation Standard Model example uses ordinary hypercharge with $Y_H=1/2$. For $D=(4\pi)^2 d/d\ln\mu$ and $Dg_i=b_i g_i^3$, expect $(b_3,b_2,b_Y)=(-7,-19/6,41/6)$. This step computes the equations. Integrating them requires boundary conditions and a scale interval.

The CLI prints a JSON summary with `report_json` and `report_markdown`. Each run creates a new subdirectory under `physics_rge_runs/` or your chosen `--output-dir`. Read the English Markdown summary, then inspect the JSON for diagnostics, assumptions and numerical results. The installed command `physics-rge` is equivalent to `python -m physics_rge`. For the Python backend, place `--backend python` before the subcommand.

## Choose a task

| Command | Inputs | Result | Guide |
| --- | --- | --- | --- |
| `gauge` | Field table | Gauge coefficients, contributions by field and mixing matrices for several U(1) factors | [Indices and conventions](GAUGE.md) |
| `matter` | Canonical action or a supported parameterization | Coupled equations for scalars, Weyl masses, Yukawa and gauge couplings | [Equations and projections](MATTER.md) |
| `rg-stability` | Polynomial flow and relations | Closure proof, counterexample or an unresolved verdict | [Stability](RG_STABILITY.md) |
| `evolve` | Real flow, scale interval and initial conditions | Trajectory, error estimates and stopping reason | [Integration](EVOLUTION.md) |
| `events` | Evolution inputs and monitor polynomials | Sampled zeros and brackets for sign changes | [Event search](EVENTS.md) |
| `thresholds` | Directed regimes, threshold scales and explicit maps | Piecewise evolution with matching records | [Thresholds](THRESHOLDS.md) |

## Run the generated equations

The following PowerShell example passes the generated gauge system to the solver. The configuration supplies illustrative boundary values. The shell variable stores the CLI summary, and `--system` receives the full JSON report path.

```powershell
$gauge = python -m physics_rge gauge --model physics_rge/examples/gauge_sm.json | ConvertFrom-Json
python -m physics_rge evolve --config physics_rge/examples/run_sm_scales.json --system $gauge.report_json
```

The same calculation is available from Python.

```python
from physics_core import Model, read_model_document
from physics_rge import generate_gauge, attach_system, evolve

model = Model.from_file("physics_rge/examples/gauge_sm.json")
gauge = generate_gauge(model, {})
options = read_model_document("physics_rge/examples/run_sm_scales.json")
trajectory = evolve(attach_system(options, gauge))
print(trajectory["status"], trajectory["final"])
```

The solver rejects conflicting inputs, partial equations and inconsistent digests. Verify the origin of upstream reports before using them. To supply a complete system directly, use `python -m physics_rge evolve --config physics_rge/examples/run_gauge.json`.

## Include matter couplings

```powershell
python -m physics_rge matter --config physics_rge/examples/matter_yukawa.json
$action = python -m model_analysis export-rge --model model_analysis/examples/sm_fields.json --config model_analysis/examples/rg_sm_top.json | ConvertFrom-Json
$system = python -m physics_rge matter --action $action.report_json | ConvertFrom-Json
python -m physics_rge evolve --config physics_rge/examples/run_sm_top.json --system $system.report_json
```

The first command uses a standalone Yukawa example. The remaining commands form a separate workflow, starting from a canonical action exported by Model Analysis. In Python, use `generate_matter(config, action=report)` and pass the result through `attach_system` to `evolve` or `analyze_rg_stability`.

## Assumptions and limits

Physics RGE uses Physics Core for models and algebra. Symbolic generation and integration use SymPy 1.13 or 1.14. The gauge task supports several U(1) factors. Coverage of the coupled system depends on the action, the chosen basis and the available resources. Inspect projection residuals before interpreting a generated system.

Each regime has fixed active fields. Threshold matching requires explicit maps. The RG scale is not a temperature, and a sign change along an RG trajectory alone cannot establish vacuum symmetry breaking.
