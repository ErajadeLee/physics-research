# Search for tree-level scalar vacua

[简体中文 · Detailed reference](COMPONENT_VACUUM.zh-CN.md) · [Model Analysis](README.md)

Use `component-vacuum` to search a canonical scalar potential for local minima. It uses the full component action from [export-rge](EXPORT_RGE.md), analytic derivatives and a multistart optimizer. Install NumPy and SymPy in the same Python environment.

## Singlet–triplet example

```python
from importlib.resources import files
import json
from model_analysis import AnalysisSession
from model_analysis.component_vacuum import component_vacuum

def example(name):
    path = files("model_analysis").joinpath("examples", name + ".json")
    return json.loads(path.read_text("utf8"))

point = example("st_vacuum")
action = AnalysisSession(example("st_symmetry_fields")).export_rge(point.pop("binding"))
point.pop("scale")  # The tree potential takes no loop scale.
result = component_vacuum(action, point)
print(result["status"], result["diagnostics"])
if result["best"]:
    candidate = result["best"]
    print(candidate["background"], candidate["potential"], candidate["parity"])
```

For an action and a separate configuration already on disk, run

```powershell
python -m model_analysis component-vacuum --action action.json --config config.json
```

## Choose the search region

- Give real values for all `components.real_symbols` under `parameters`. Use continuous gauge factor IDs as keys in `gauge`. The orbit dimension depends on generators, independently of gauge coupling magnitudes.
- Provide complete real backgrounds in `starts`, in `components.fields` order. Check the multiplet assignments in `coordinates`. Every start must lie within the finite intervals in `bounds`. Equal endpoints fix a coordinate.
- Optional `parity` assigns each real component a sign. The transformation must preserve the potential at the numerical point and commute with the gauge generators.
- The defaults are `tol=1e-7` and `max_iter=400` per start. Test additional starts, wider intervals and tighter tolerances near degeneracies.

In the example only the three neutral coordinates $h,r,w$ vary among eleven real scalar coordinates. Both starts approach $(246,0,2)$ GeV with $V$ near $-1.1792759\times10^8$ GeV$^4$. Three zero modes match the orbit dimension and nine continuous gauge generators leave the background invariant. Scalar parity is preserved. See the [independent check at this point](ST_POINT.md).

## Read the result

`candidates` retains each endpoint and its start index. Different starts can reach the same orbit. A converged projected gradient is a box-constrained result. `stationary` checks the full gradient, including fixed coordinates. `stable` checks the full Hessian with mode-specific thresholds in `mass_squared_tolerances`. Excess zero modes may require higher-order analysis.

`best` is the lowest passing candidate, or null when none passes. The search always leaves `global_certified` false. Check boundedness separately. For exactly two eligible doublets, compare the [analytic orbit minimization](INERT_VACUUM.md).

A direct or gauge-compensated symmetry gives `preserved`. An odd gauge invariant can witness `broken`. If neither test resolves the question the parity result is `undetermined`. This diagnostic covers the chosen scalar transformation only. Yukawa terms and discrete anomalies require separate tests.
