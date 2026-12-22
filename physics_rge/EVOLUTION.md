# Numerical RG evolution in a fixed effective theory

[简体中文](EVOLUTION.zh-CN.md) · [Module guide](README.md)

The solver integrates real polynomial equations using $t=\ln(\mu/\mu_0)$ in either direction. SymPy 1.13 or 1.14 parses the equations into sparse terms. Integration uses double precision.

## Example

Run from the source root.

~~~powershell
python -m physics_rge evolve --config physics_rge/examples/run_gauge.json
~~~

For an installed wheel, you can generate equations first and attach the boundary conditions.

~~~python
import json
from importlib.resources import files
from physics_rge import generate_gauge, attach_system, evolve

def read(name):
    p = files("physics_rge").joinpath("examples", name+".json")
    return json.loads(p.read_text(encoding="utf-8"))

system = generate_gauge(read("gauge_sm"))
config = attach_system(read("run_sm_scales"), system)
result = evolve(config)
print(result["status"], result["final"])
~~~

The example sets $(g_3,g_2,g_Y)=(1.2,0.65,0.36)$ at $\mu=100$. With all fields active, the values at $10^6$ in the same units are approximately $(0.8135200121,0.6045351942,0.3801721109)$. These illustrative boundary values omit threshold corrections and experimental fitting.

For a nonzero, finite solution of $(4\pi)^2 dg/dt=b g^3$ the analytic check is

$$
\frac{1}{g^2(\mu)}=\frac{1}{g^2(\mu_0)}-\frac{2 b}{(4\pi)^2}\ln\frac{\mu}{\mu_0}.
$$

The three coefficients are $-7,-19/6,41/6$. Tests compare every sample with this solution and recover the initial values by backward integration.

## Inputs

| Field | Meaning |
| --- | --- |
| `real_symbols` | Ordered list of 1 to 256 distinct real variable names |
| `beta` | Polynomial per variable, as an exact integer or arithmetic string. Specify zero for a fixed spectator. |
| `normalization` | Use `(4 pi)^2 d/d ln mu` to divide the right-hand side by $16\pi^2$, or `d/d ln mu` to use it directly. |
| `loop_order` | Positive integer label. The solver applies no additional loop factors. |
| `initial` | Finite real value for every coordinate |
| `mu_start`, `mu_end` | Positive finite scales in the same units |
| `samples` | Logarithmically spaced samples including endpoints, default 21. Equal endpoints give the initial point alone. |
| `scales` | Alternative to `samples`. Give strictly ordered scales in the integration direction. Missing endpoints are added. |
| `max_abs` | Optional positive bound for all parameters or separate bounds for selected parameters |
| `rtol`, `atol` | Relative and absolute local tolerances, default $10^{-8}$ and $10^{-11}$ |
| `max_step`, `max_steps` | Maximum log step and number of attempted steps, default 0.25 and 100000 |
| `max_operations` | Right-hand-side work budget, default 20000000. Each polynomial parser uses the same limit. |

At most 10001 samples and 500000 coordinate values are allowed. `attach_system` checks the generated equations and IDs against the options.

## Error control and termination

The [Dormand–Prince 5(4) method](https://doi.org/10.1016/0771-050X(80)90013-3) advances with the fifth-order solution. It adapts the step using the largest componentwise difference between the fourth- and fifth-order estimates, divided by $\mathrm{atol}+\mathrm{rtol}\max(|y_n|,|y_{n+1}|)$. This controls a local estimate only.

- `complete` means the solver reached the endpoint. The `trajectory` contains only reached samples. The last accepted state in `final` can fall between samples.
- `stopped` signals a bound, a step limit, lack of progress or a persistent nonfinite value. For a crossing, `event` records the last safe state and a trial beyond the bound.
- `incomplete` indicates missing data, resource exhaustion or a coefficient outside the floating-point range. Missing values remain unspecified.

A nonmonotone trajectory can cross a bound and return in one step. Repeat with a smaller `max_step`. A numerical stopping scale alone does not establish a Landau pole. This solver assumes a smooth, nonstiff system. Supply thresholds through [piecewise evolution](THRESHOLDS.md) and split complex coordinates explicitly. Check mixing-matrix positivity separately.
