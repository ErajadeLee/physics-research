# Piecewise RG evolution with explicit matching

[简体中文](THRESHOLDS.zh-CN.md) · [Module guide](README.md)

Supply an ordered list of effective theories. At each threshold the solver evaluates a matching map on the previous endpoint and starts the next system with the mapped parameters. A reverse trajectory needs its own maps because integrating out heavy fields can lose information.

## Example

From the source root, run `python -m physics_rge thresholds --config physics_rge/examples/thresholds_demo.json`. For the Python API use the packaged example.

```python
import json
from importlib.resources import files
from physics_rge.thresholds import evolve_thresholds

source = files("physics_rge").joinpath("examples", "thresholds_demo.json")
report = evolve_thresholds(json.loads(source.read_text("utf-8")))
print(report["status"], report["final"])
for m in report["matches"]:
    print(m["mu"], m["source"], m["target"], m["before"], m["after"])
```

## Inputs

1. Set `mu_start` and all initial real coordinates in `initial`. Provide 2 to 32 `regimes`. Each needs a unique `name` and a positive `mu_end`. All endpoints must progress strictly in the same direction.
2. For each stage supply `real_symbols`, `beta`, `normalization` and `loop_order` as in [numerical evolution](EVOLUTION.md), or embed a complete gauge or matter report in `system`. Set separate [monitors](EVENTS.md), sampling and integration limits as needed.
3. Every stage after the first requires `match` with exactly its real variables as keys. All right-hand sides use the same previous endpoint. Write even identity maps explicitly. Use integer or real polynomial expressions such as `"(x-y)/sqrt(2)"`.
4. For rational maps, use `{"numerator":"y**2","denominator":"M","min_abs_denominator":1e-10}`. A denominator whose magnitude is at or below the bound stops matching. The default bound is zero. Select it for the units and precision of the problem. Each threshold allows 100000 sparse polynomial operations. No extra loop factors enter.

You supply the field content, units, basis, matching order, scheme and normalization across all stages. The solver does not choose decoupling scales, generate Wilson coefficients or validate the EFT.

## Matrix example

With $D=(4\pi)^2d/d\ln\mu$ the illustrative complex $2\times2$ matrix runs as $DY=YY^\dagger Y$ from $10^5$ GeV. At the first threshold define $h=(Y_1+iY_2)/\sqrt2$ and $\ell=(Y_1-iY_2)/\sqrt2$ from the two columns.

| Scale | Operation |
| --- | --- |
| $10^4$ GeV | Set $M_H=10^4$ GeV and $K=hh^T/M_H$. Continue with $D\ell=(\ell^\dagger\ell)\ell$ and $DK=0$. |
| $10^3$ GeV | Set $M_L=10^3$ GeV and add $\ell\ell^T/M_L$ to $K$. Keep $DK=0$. |
| $10^2$ GeV | Read the six independent real coordinates of the complex symmetric matrix. |

The matching uses a transpose, while the evolution uses a Hermitian conjugate. Gauge terms, other matter couplings and running of $K$ are omitted. The final $K_{12}$ is approximately $(1.14585-1.52602i)\times10^{-4}\,\mathrm{GeV}^{-1}$. A monitor reaches $\mathrm{Re}(Y_{11})=0.398$ near 12960.43 GeV independently of both matching scales.

Inspect `stages`, `matches`, `events` and `final`. Each stage keeps its own events, with no interpolation across jumps. An early stop, exhausted event budget or failed numerical match ends the sequence. Only successful completion of all stages and matches gives `complete=true`. Local integration error estimates exclude theoretical and matching uncertainties.
