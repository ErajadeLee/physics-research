# Classical vacuum stability

[简体中文 · Detailed reference](VACUUM_STABILITY.zh-CN.md) · [Model Analysis](README.md)

This calculation expands the scalar potential into independent real coordinates before testing boundedness, stationary points and global minima at an exact parameter point. It allows charged directions. The additive vacuum energy is set to zero. Quantum corrections, temperature and tunneling are outside its scope.

## Reproduce three cases

Use SymPy and run from the source root.

~~~powershell
python -m model_analysis vacuum-stability --model model_analysis/examples/sm_fields.json --vacuum-config model_analysis/examples/vacuum_sm.json
python -m model_analysis vacuum-stability --model model_analysis/examples/vacuum_pair_fields.json --vacuum-config model_analysis/examples/vacuum_pair.json
python -m model_analysis vacuum-stability --model model_analysis/examples/vacuum_pair_fields.json --vacuum-config model_analysis/examples/vacuum_runaway.json
~~~

Follow the [flavour parameter conventions](FLAVOUR.md) for `parameters` and `matrices`, specifying scalar couplings only. Bind every coefficient unless you intend `unspecified="zero"`. If you supply a `point`, omitted coordinates there are zero. Recheck coefficient names after changing the model.

~~~json
{
  "parameters": {"c_V_1": -2, "c_V_2": 1},
  "point": {"s_Phi_0_0": "sqrt(2)"}
}
~~~

The SM example has $V=-2\Phi^\dagger\Phi+(\Phi^\dagger\Phi)^2$. It reaches $-1$ on the sphere $\sum_i x_i^2=2$. The Hessian at the supplied representative has one positive eigenvalue and three zero modes. Check the gauge orbit and kinetic terms before interpreting these modes.

| Potential | Result |
| --- | --- |
| $X^4+Y^4+X^2Y^2-2X^2-2Y^2$ | Minimum $-4/3$ at $X^2=Y^2=2/3$. The supplied point $(1,0)$ is a saddle. |
| $(X^2-Y^2)^2-X^2-Y^2$ | Unbounded along $X=Y$ even though the quartic is nonnegative. |

## Interpret the evidence

For even powers of each coordinate, substitute $t_i=x_i^2$. Identical radial derivatives allow sums of squared coordinates to be merged. The [orthant solver](../physics_core/REAL_ALGEBRA.md) checks copositivity and lower-degree terms on flat directions. See [Kannike](https://arxiv.org/abs/1205.3781). Read `radial_dimension`, `squared_radii` and `angular_dimension` before counting minima. Representatives can share a gauge orbit.

The general polynomial branch covers up to three real variables. It checks the leading homogeneous part on the unit sphere and substitutes stationary solutions into the full gradient. A negative escape direction certifies unboundedness. Flat directions can leave a partial result. For example, $(X-Y^2)^2-X$ grows along every fixed nonzero ray but escapes along $X=Y^2$.

`quartic_status` classifies the quartic term. `bounded_from_below` concerns the full potential and can be null. `global_minimum` lists proven attainable minima only. Zero Hessian modes may leave `degenerate_undetermined`. Inspect diagnostics and resource limits when coverage is partial.

## Reuse the real-coordinate potential

~~~python
import json
from importlib.resources import files
from model_analysis import AnalysisSession
from model_analysis.vacuum_stability import analyze_vacuum_stability, scalar_potential

base = files("model_analysis").joinpath("examples")
def example(name):
    return json.loads(base.joinpath(name + ".json").read_text(encoding="utf8"))

session = AnalysisSession(example("sm_fields"))
report = analyze_vacuum_stability(session, example("vacuum_sm"))
assert report["global_minimum"]["value"] == "-1"
symbolic = scalar_potential(session.lagrangian(), {
    "real_symbols": ["m", "lam"],
    "parameters": {"c_V_1": "m", "c_V_2": "lam"}
})
print(symbolic["potential"])
~~~

`scalar_potential` can retain symbolic couplings and returns the real coordinates, component map and kinetic metric. The stability test requires a fixed exact point. Override the operation, term, degree, point and variable budgets through `limits`.
