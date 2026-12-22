# Polynomial directional derivatives and ideal closure

[简体中文](DIFFERENTIAL.zh-CN.md) · [Physics Core](README.md)

For real coordinates $x_1,\dots,x_n$, polynomials $f_1,\dots,f_m$ and a vector field $v$, the routine computes

$$
D_v f_a=\sum_i v_i\,\partial_{x_i} f_a,\qquad
r_a=\operatorname{NF}_{I}(D_v f_a),\qquad I=\langle f_1,\dots,f_m\rangle.
$$

Normal forms use a lexicographic Gröbner basis. If every $r_a=0$, the product rule gives $D_v I\subseteq I$. Integral curves starting on the real zero set then preserve all relations throughout their interval of existence. A nonzero remainder disproves ordinary ideal closure. Invariance of the real zero set in that case requires a separate test.

## CLI

Install SymPy 1.13 or 1.14 and save this configuration as `field.json`.

```json
{
  "real_symbols": ["x", "y", "a"],
  "relations": ["x-y"],
  "direction": {"x": "x**2+a", "y": "y**2"},
  "points": [{"x": "1/2", "y": "1/2", "a": 3}]
}
```

```powershell
python -m physics_core differential --config field.json
```

The derivative $D_v(x-y)=x^2-y^2+a$ has remainder $a$. At $(1/2,1/2,3)$ the relation vanishes and its derivative equals 3. This real point witnesses departure from the set. If you add $a$ to `relations`, supply its direction component as well. Choosing `"a": "a*x"` makes both derivative remainders vanish. The diagnostics flag that the original example point violates the new relation.

## Python API

```python
from physics_core.differential import analyze_differential, directional_derivative

d = directional_derivative("x*y", ["x", "y"], {"x": "x", "y": "-y"})
assert d == 0
r = analyze_differential({
    "real_symbols": ["x", "y"],
    "relations": ["x-y"],
    "direction": {"x": "x**2", "y": "y**2"}
})
assert r["ideal_closed"] and r["derivatives"][0]["remainder"] == "0"
```

- `directional_derivative` returns an exact SymPy expression. It raises `ValueError` for a missing required component or `ResourceLimit` on budget exhaustion.
- `analyze_differential` returns a serializable report. Each element of `relations` is a polynomial set equal to zero. Redundant generators and zero polynomials are allowed. An empty list defines the zero ideal.
- Use the [exact arithmetic syntax](ALGEBRA.md) and valid real-symbol names. A coordinate's direction can be omitted only if none of the relations depends on that coordinate. Supply the integer 0 for a known zero component.
- Optional `points` must give exact real constants for all coordinates. Missing entries, floating-point values and expressions containing variables are rejected. The search checks user points in order, then tries dense seeds, linear pivot elimination, small integer grids and real roots of low-degree equations. Every witness is substituted back into the original equations.

## Results

| Field | Meaning |
| --- | --- |
| `status` | `complete` means both the ordinary ideal test and the specified finite search ran. Missing directions or exhausted budgets give `partial`. |
| `missing_direction` | Coordinates appearing in the relations without a supplied direction component |
| `derivatives` | Relations, directional derivatives, normal remainders and membership decisions in input order |
| `ideal_closed` | Ordinary ideal closure, or null if undecided |
| `unit_ideal` | True for basis $[1]$, which certifies inconsistency |
| `real_status` | `empty` proves no real point exists, `witnessed` confirms at least one, `unknown` leaves feasibility open |
| `witness` | First real point satisfying all relations |
| `counterexample` | Real point satisfying all relations with at least one nonzero original derivative. Includes `point`, ordered derivative `values` and `source`. Null if none was found. |

For $I=\langle x^2\rangle$ and $v_x=1$, the remainder $2x$ is nonzero yet the first derivative vanishes at the sole real point. The first-order check finds a failure of ideal closure and leaves real-set invariance undecided. For $I=\langle x^2+y^2\rangle$ and $v=(x,0)$, a remainder is again nonzero yet the only real point is stationary. Neither a nonzero remainder nor failure to find a sampled counterexample decides invariance of general real zero sets.

## Budgets

The configuration accepts `max_degree`, `max_terms`, `max_operations` and `max_points`, defaulting to 32, 5,000, 200,000 and 128 respectively. The Python report function can override these with keywords of the same names. The point budget covers user-supplied and automatically selected points. A truncated search cannot prove emptiness. Polynomial work uses the core algebra accounting rules, which provide no wall-time or peak-memory guarantee.
