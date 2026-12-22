# Classical spectra on real scalar backgrounds

[简体中文](BACKGROUND.zh-CN.md) · [Physics Core](README.md)

At a fixed parameter point, Physics Core compiles a canonical component action into reusable numerical functions. This feature uses NumPy and SymPy. An upstream program supplies the model and exported action. Given a complete `export-rge` report, the evaluator can work independently of the exporter.

## Example

Run this example from the Physics Research source root. The Standard Model example keeps only the top Yukawa coupling. Its numerical values test normalization.

```python
import json
from pathlib import Path
from model_analysis import AnalysisSession
from physics_core.background import BackgroundAction, background_spectrum

def example(name):
    path = Path("model_analysis/examples") / (name + ".json")
    return json.loads(path.read_text(encoding="utf-8"))

action = AnalysisSession(example("sm_fields")).export_rge(example("rg_sm_top"))
parameters = {"m2": -25, "lam": 0.25, "yt": 0.8}
gauge = {"color": 1.1, "weak": 0.6, "Y": 0.4}
x = [0, 10, 0, 0]
report = background_spectrum(action, dict(parameters=parameters, gauge=gauge, background=x))
evaluator = BackgroundAction(action, parameters, gauge)
origin = evaluator.spectrum([0, 0, 0, 0])
```

At `x` there are three massless scalar modes and one scalar with squared mass 50. Nine vectors have zero squared mass, two have squared mass 9 and one has squared mass 13. Six of the 45 left-handed Weyl components have squared mass 32, accounting for three top colors and two Weyl components per Dirac fermion. At the origin all four scalar squared masses are −25.

## Inputs and outputs

- The evaluator checks report completeness and consistency of `model_id`, `family_id` and `action_id`. The parameter dictionary must cover every name in `components.real_symbols`. Gauge couplings must cover all factor IDs in `components.scalar_generators`, including factors acting trivially on the scalars. Both dictionaries reject unknown keys. All numerical values must be finite and real.
- Backgrounds follow `components.fields` in canonically normalized real coordinates. Include the normalization of the original complex fields when converting values. Use consistent units. For fields in GeV, the potential, gradient and Hessian have units GeV⁴, GeV³ and GeV².
- `potential(x)`, `gradient(x)` and `hessian(x)` evaluate the tree potential and its first and second derivatives. Differentiating monomial factors avoids division by a coordinate at zero. `scalar_terms` lists nonzero powers and coefficients after fixing the parameters.
- `generators` has shape (generators, coordinates, coordinates). Ordering follows the continuous gauge factors of the normalized model, then each factor's exported basis. The columns of `tangents(x)` are $T_a x$ without coupling factors, so the orbit remains accessible even at vanishing coupling.
- `spectrum(x)` returns three ascending lists of squared masses with multiplicities. `background_spectrum` also returns field names, background, potential, gradient, Hessian and report identifiers.

| Array | Calculation | One entry per |
| --- | --- | --- |
| `scalar_m2` | Signed real eigenvalues of the tree Hessian | Real scalar |
| `weyl_m2` | Squared singular values of the complex symmetric mass matrix $M(x)$ | Left-handed Weyl component |
| `vector_m2` | Squared singular values of $Z$ with columns $g_a T_a x$, padded with zeros to the dimension of $Z^T Z$ | Gauge generator |

## Scope

The evaluator supports 1–24 real scalar coordinates, up to 128 Weyl components, 256 matter parameters and 256 continuous gauge generators. Potential terms have field degree one through four. Weyl mass polynomials can be at most linear in the fields. The bounded real polynomial parser accepts coefficient degree up to six. Computation uses double precision. Assess small eigenvalues relative to the physical scales near degeneracies.

Component and digest checks leave gauge symmetry and dynamical conventions to the caller. The exporter assumes canonical kinetic terms and no kinetic mixing among multiple Abelian factors. The potential omits background-independent vacuum energy. The background may lie away from a stationary point, and the scalar curvature includes gauge-orbit directions. A squared-mass list alone cannot determine physical pole masses, vacuum stability or spontaneous symmetry breaking.
