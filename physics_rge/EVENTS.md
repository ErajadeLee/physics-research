# Zeros and sign changes on an RG trajectory

[简体中文](EVENTS.zh-CN.md) · [Module guide](README.md)

Monitor real polynomials along a fixed-content trajectory. A zero identifies a scale at which to examine masses, couplings or stability criteria. It does not by itself identify a vacuum change, a transition temperature, a particle threshold or a Landau pole.

## Linear example

```powershell
python -m physics_rge events --config physics_rge/examples/events_linear.json
```

With $dx/d\ln\mu=-1$ and $x(1)=1$, the monitor crosses zero downwards near $\mu=e$.

```python
from physics_rge.events import locate_events
report = locate_events(dict(real_symbols=["x"], beta={"x":-1},
                             normalization="d/d ln mu", loop_order=1, initial={"x":1},
                             mu_start=1, mu_end=10, samples=5, monitors={"root":"x"}))
print(report["status"], report["events"])
```

Start with the [evolution options](EVOLUTION.md) and add `monitors`, a dictionary of 1 to 32 labels and real polynomials. Labels begin with an ASCII letter and contain at most 64 letters, digits, underscores or hyphens. Use declared real variables and exact constants. Supply a complete generated system via `attach_system(options, generated_report)`.

| Option | Default | Meaning |
| --- | ---: | --- |
| `event_log_tol` | $10^{-8}$ | Maximum log bracket width, between $10^{-14}$ and 1 |
| `max_events` | 128 | Candidate limit, at most 2048 |
| `max_refinements` | 2048 | Midpoint integrations across all candidates, at most 20000 |
| `max_event_operations` | 20000000 | Combined monitor and refinement work, at most 500000000 |

## Read the results

- `evolution` stores the original solution. `searched_through` marks the last available scale. A budget or numerical failure during refinement yields `incomplete`.
- A `crossing` brackets opposite signs at consecutive samples. The solver bisects in log scale and reintegrates from the current bracket start. A `located` result satisfies the width target or hits a floating-point zero. An `unresolved` result preserves the last bracket.
- `sample_zero` and `zero_run` denote one or several consecutive floating-point zeros. They do not establish exact vanishing throughout an interval.
- `bracket` and `monitor_values` follow the integration direction. The endpoint with smaller absolute residual supplies `mu` and `values`. The signed `residual` is retained. A run of zeros uses the first sample. The direction is +1 for rising, −1 for falling and 0 for a touch or an unknown direction.

A complete scan can miss tangential zeros and multiple crossings. Refine `samples` or `scales` and tighten `rtol` and `atol`. The event scan uses output samples, while `max_step` controls integration. A narrow numerical bracket cannot prove a rigorous root error bound.

## Ma example

```powershell
$m = "model_analysis/examples/ma_symmetry_fields.json"
$a = python -m model_analysis export-rge --model $m --config model_analysis/examples/rg_ma_one.json | ConvertFrom-Json
$b = python -m physics_rge matter --action $a.report_json | ConvertFrom-Json
python -m physics_rge events --config physics_rge/examples/events_ma_one.json --system $b.report_json
```

The illustrative inputs use GeV. For $m_1^2<0$ and $\lambda_1>0$ the tree inert stationary point satisfies $v^2/2=-m_1^2/\lambda_1$. For real $\lambda_5>0$ and $\lambda_4-\lambda_5<0$, the lighter neutral inert curvature is

$$m_{\eta,I}^2=m_2^2-(\lambda_3+\lambda_4-\lambda_5)m_1^2/\lambda_1.$$

The monitors $m_2^2$ and $\lambda_1 m_{\eta,I}^2$ change sign near 8.73 and 15.90 TeV, respectively. Both values are renormalization scales. Check stationarity and curvature on every relevant branch before comparing competing minima. Thermal history requires a separate finite-temperature analysis.
