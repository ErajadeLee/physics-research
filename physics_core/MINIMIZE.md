# Minimization on a finite box and quadratic certificates

[简体中文](MINIMIZE.zh-CN.md) · [Physics Core](README.md)

Both interfaces use NumPy, loaded only when needed. All results concern the supplied finite coordinate bounds. Vacua outside the box, boundedness in the full domain and quantum corrections require separate analyses.

## A global bound for a quadratic objective

```powershell
python -m physics_core quadratic-box --config physics_core/examples/box_flat.json
```

```json
{
  "matrix": [[2, 0], [0, 0]],
  "linear": [-2, 0],
  "constant": 0,
  "bounds": [[-2, 2], [-2, 2]],
  "starts": [[0, 0], [2, 1]]
}
```

Pass the same dictionary to `physics_core.quadratic_box(config)`. The objective is

$$
Q(x)=\tfrac12 x^T A x + b^T x + c,\qquad l_i\le x_i\le u_i.
$$

Use a symmetric `matrix`, a `linear` vector of length 1–32 and one pair of endpoints per row in `bounds`. Fixed coordinates are allowed. Coefficients and endpoints can be integers, decimals or fractional strings. Floats become rationals via their shortest round-trip decimal representation. `constant` defaults to zero. Omitting `starts` selects the box center, lower corner and upper corner in that order. You can supply up to 256 starts and set `tol` and `max_iter`.

The example has minimum −1 at every $(1,t)$ with $-2\le t\le 2$. The output includes a representative point and an interval along a flat direction.

| Output | Meaning |
| --- | --- |
| `certificate.global` | Exact rational upper and lower bounds agree, proving a global minimum within the box |
| `certificate.x`, `value`, `lower_bound`, `gap` | Certificate point, objective there, global lower bound and difference, as exact rational strings |
| `certificate.psd`, `rank` | Exact Schur elimination checks positive semidefiniteness and reports rank for a positive semidefinite matrix |
| `certificate.flat_directions` | Two-sided flat directions at a certified minimum. Each interval applies to motion along its own direction alone. |
| `flat_dimension` | Two-sided flat dimension within the current face. Degeneracies spanning other faces may have higher dimension. |
| `best`, `solutions` | Floating-point summary and per-start results. When certified, `best` uses the proved point and `best_numeric` retains the original numerical result. |

A projected quasi-Newton search finds candidates. With active bounds fixed, the routine solves the free-coordinate stationarity equations exactly. For positive semidefinite $A$ take $D=0$. Otherwise choose a nonnegative diagonal $D$ such that $A+D$ is diagonally dominant with nonnegative diagonal. Every feasible $y=x+\delta$ satisfies

$$
Q(y)\ge Q(x)+\sum_i\left[(Ax+b)_i\delta_i-\tfrac12 D_{ii}\delta_i^2\right].
$$

For each summand take the smaller endpoint value to obtain an exact lower bound. A nonzero gap gives `partial` even if a numerical run converged. Verify the certificate with `certificate.x` because the floating-point summary may round the solution. Flat directions come from the Hessian kernel on the relevant face.

## Local search for a smooth objective

```python
from physics_core import minimize_box

result = minimize_box(
    lambda x: (x[0]**2 - 1)**2,
    starts=[[-0.5], [0], [0.5]],
    bounds=[[-2, 2]],
    gradient=lambda x: [4*x[0]*(x[0]**2 - 1)],
    max_iter=400,
    tol=1e-7,
)
```

The objective and optional gradient accept NumPy vectors. The search supports 1–512 dimensions and 1–4,096 starts. Without a gradient, the routine uses central differences in the interior and second-order one-sided differences near bounds. Fixed coordinates remain unchanged. Projected inverse BFGS uses a backtracking line search and tests the infinity norm of the projected gradient against the absolute tolerance. For a characteristic scale $s$, consider using $x/s$ and $V/s^4$, with the original gradient divided by $s^3$.

`solutions` is sorted by objective value and includes `start_index`, `x`, `value`, `converged`, `reason`, `projected_gradient`, `iterations` and `evaluations`. Nonfinite initial objectives are skipped with diagnostics. If no start yields a valid objective, `best` is `None`. Invalid numerical derivatives or a stalled search retain the last finite candidate and return `partial`. Check the convergence flag, full gradient and Hessian for each candidate.

In this example $x=0$ is also stationary but has negative curvature. A bound or fixed coordinate can hide a nonzero gradient. General search checks first-order conditions only and always sets `global_search` to false. The separate quadratic routine uses `certificate.global` for a rigorous proof.
