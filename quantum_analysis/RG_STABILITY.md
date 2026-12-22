# RG stability of parameter relations

[简体中文](RG_STABILITY.zh-CN.md) · [Module guide](README.md)

Quantum Analysis delegates this calculation to [Physics RGE](../physics_rge/RG_STABILITY.md), which is included in the combined installation. The test checks whether a polynomial flow preserves simultaneous parameter relations in a fixed basis and effective theory. Examples include degenerate masses, vanishing couplings, texture zeros and real or imaginary parts of complex parameters. SymPy 1.13 or 1.14 is required.

## Reproduce two examples

Run from the source root.

```powershell
python -m quantum_analysis rg-stability --config quantum_analysis/examples/rg_ma_lambda5.json
python -m quantum_analysis rg-stability --config quantum_analysis/examples/rg_ma_lambda4.json
```

With the wheel installed, load the supplied configurations directly.

```python
import json
from importlib.resources import files
from quantum_analysis import analyze_rg_stability

for name in ("lambda5", "lambda4"):
    path = files("quantum_analysis").joinpath("examples", f"rg_ma_{name}.json")
    config = json.loads(path.read_text(encoding="utf-8"))
    result = analyze_rg_stability(config)
    print(name, result["status"], result["checks"][0]["remainder"])
    print(result["counterexample"])
```

These examples use [Merle and Platscher, Appendix A, Eqs. (A-4d) and (A-4e)](https://arxiv.org/pdf/1507.06314#page=36), with $D=(4\pi)^2d/d\ln\mu$, real $\lambda_5$ and the paper's hypercharge coupling $g_1$. The Yukawa trace combinations $T$, $T_\nu$ and $T_{\nu e}$ act as spectators.

| Relation | Directional derivative on the relation | Verdict |
| --- | --- | --- |
| $\lambda_5=0$ | $0$ | Preserved by this one-loop flow |
| $\lambda_4=0$ | $8\lambda_5^2+3g_1^2g_2^2+4T_{\nu e}$ | Real counterexample |

At $\lambda_1=\lambda_2=g_1=g_2=1$ with all other coordinates zero, all three traces can come from vanishing Yukawa matrices. The result $D\lambda_4=3$ disproves invariance of the entire $\lambda_4=0$ hyperplane for this flow. This point serves as an algebraic check.

## Define new relations

Write a complex variable as $z=x+iy$. For $\beta_z=(a+ib)z$, setting both real coordinates to zero gives a closed ideal, while $y=0$ alone can fail.

```python
from quantum_analysis import analyze_rg_stability

config = {
    "real_symbols": ["x", "y", "a", "b"],
    "relations": ["x", "y"],
    "beta": {"x": "a*x-b*y", "y": "a*y+b*x"},
    "loop_order": 1,
}
assert analyze_rg_stability(config)["status"] == "closed"
config["relations"] = ["y"]
assert analyze_rg_stability(config)["status"] == "violated"
```

| Input | Meaning |
| --- | --- |
| `real_symbols` | Ordered list of distinct real coordinates |
| `relations` | Nonempty list of polynomials set to zero together. Write $u=v$ as `"u-v"`. |
| `beta` | Map each variable in the relations to its polynomial derivative. Specify zero for a known constant. Variables appearing only in the derivatives may be spectators. |
| `loop_order` | Positive integer label for the single input flow |
| `witnesses` | Optional exact real points containing all coordinates. Each point must satisfy every relation before its directional derivatives count as evidence. |
| `name`, `scheme`, `normalization`, `reference` | Optional provenance and conventions |
| `model_id`, `family_id`, `relations_id` | Optional identifiers for the model, family and relations |
| `max_degree`, `max_terms`, `max_operations`, `max_points` | Default limits of 32, 5000, 200000 and 128, respectively |

Expressions accept integers, declared variables, arithmetic, nonnegative integer powers with `**` and square roots of nonnegative rational constants with `sqrt`. Only nonzero constant denominators are allowed. Use exact fractions such as `"1/2"`. Rescaling all beta functions by a common nonzero constant preserves the verdict and rescales the reported derivatives.

Use `--system` for a complete generated report and `--relations` for a separate constraint record. Conflicting fields or inconsistent identifiers raise errors. Identifier checks establish data consistency only.

## Evidence and limits

For parameters $g_i$ and relations $f_a=0$, Physics Core reduces each directional derivative by a Gröbner basis of the full ideal $I=\langle f_1,\ldots,f_k\rangle$.

$$
D_\beta f_a=\sum_i \beta_i\frac{\partial f_a}{\partial g_i}.
$$

If every remainder vanishes, then $D_\beta f_a=\sum_b h_{ab} f_b$ with polynomial coefficients. Along the flow the relation vector obeys a homogeneous linear system, so zero initial relations remain zero while the solution exists. A nonzero derivative at a real point satisfying all relations disproves invariance.

| `status` | `invariant` | Interpretation |
| --- | --- | --- |
| `closed` | `true` | The ideal is closed and a real solution exists. |
| `violated` | `false` | An exact real counterexample has a nonzero derivative. |
| `empty` | `null` | The constraints have no common real solution. |
| `undetermined` | `null` | Real existence remains open, or a nonzero remainder lacks a real counterexample. |
| `incomplete` | `null` | A required component is missing or a resource limit intervened. |

Read `checks` for derivatives, remainders and membership. Inspect `witness` or `counterexample` for real points. A nonzero remainder alone is inconclusive. For example, $I=\langle x^2,y^2\rangle$ with $\beta_x=y$, $\beta_y=0$ gives remainder $2xy$, yet the origin is invariant. Setting $\beta_x=1$ moves the origin while the first derivative of $x^2$ still vanishes there. Both cases give `undetermined`.

This test excludes numerical evolution, automatic basis changes, threshold matching and claims of protection to all orders.
