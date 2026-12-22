# Real polynomial systems and nonnegative orthants

[简体中文](REAL_ALGEBRA.zh-CN.md) · [Physics Core](README.md)

These exact algebra tools use SymPy 1.13 or 1.14 and follow the [ordinary polynomial ideal and restricted input conventions](ALGEBRA.md).

## Finite real solution sets

Save the following configuration as `real_system.json`.

~~~json
{
  "real_symbols": ["x", "y"],
  "relations": ["x**2-2", "y-x"],
  "nonnegative": ["x"]
}
~~~

~~~powershell
python -m physics_core real-solve --config real_system.json
~~~

The only admissible branch is $x=y=\sqrt{2}$. Set every polynomial in `relations` to zero. The optional `nonnegative` and `positive` lists impose nonnegative and strictly positive values, respectively. Variable names and expressions follow the exact algebra syntax.

| Output | Meaning |
| --- | --- |
| `status` | `complete` covers every admissible real point or proves emptiness. `partial` provides limited evidence. |
| `real_status` | `witnessed` means at least one verified real point, `empty` proves none exists and `unknown` leaves existence open. |
| `zero_dimensional` | Tests whether leading monomials of the equality ideal cover a pure power of each variable. Can be null for the unit ideal or an early stop. |
| `solutions` | Distinct real points ordered by the input variables. Partial results retain verified witnesses without establishing the total count. |
| `groebner_basis` | Lexicographic Gröbner basis for the equalities. Sign inequalities filter candidate points separately. |

Starting with the last variable, the solver chooses univariate eliminants, then substitutes exact real roots one at a time. Every point must satisfy all original equations and inequalities by substitution. Multiplicities do not increase the count. To avoid merging nearby roots through rounding, high-degree rational polynomials can yield `CRootOf` values whose second argument uses SymPy's root numbering. Keep the original Python objects for further calculations. The displayed text is for inspection.

~~~python
import sympy as sp
from physics_core.real_algebra import real_points, orthant_quadratic

x,y = sp.symbols("x y", real=True)
p = real_points([x,y], [x*x-2, y-x], nonnegative=[x])
assert p["solutions"] == [{x:sp.sqrt(2), y:sp.sqrt(2)}]

q = orthant_quadratic([[2,-2],[-2,2]], [-1,-1])
assert q["quadratic_minimum"] == 0
assert q["linear_on_minimizers"] == -1
assert q["bounded"] is False
~~~

For a positive-dimensional equality ideal, the solver can sometimes prove real emptiness or find a common real point. The implementation omits general real radicals, positive-dimensional classification and general cylindrical algebraic decomposition. Defaults are `max_variables=8`, `max_points=256`, `max_degree=32`, `max_terms=5000` and `max_operations=200000`. A hard limit of 32 variables applies. Some univariate eliminants over high-degree algebraic extensions exceed the supported range. Budgets constrain explicit enumeration and polynomial operations, but underlying root finding has no guaranteed runtime.

## Quadratic functions on the nonnegative orthant

`orthant_quadratic` handles $F(t)=t^THt/2+b^Tt$ with $t_i\geq0$ and real symmetric $H$. Use integers, rationals or exact real algebraic numbers. The routine rejects executable string expressions as matrix entries. The default limit is eight variables. Raise `max_variables` to at most 12. Budget exhaustion raises `ResourceLimit`.

First minimize the homogeneous quadratic $Q$ on $\sum t_i=1$. For each nonempty positive support $S$, solve

$$H_{SS}t_S=\mu\mathbf{1},\qquad \mathbf{1}^Tt_S=1.$$

A minimizer is stationary in the relative interior of some face. For a singular system the homogeneous term is constant on the stationary family. The linear term attains its minimum over the closure at a vertex. Such a vertex lies on a smaller support, so recursion down to nonsingular supports covers the minimum. The result records the least $Q$, the least $b^Tt$ among its minimizers and a `direction` attaining both.

- For $\min Q<0$, the reported direction proves unboundedness below.
- For $\min Q>0$, the full function tends to positive infinity in the orthant.
- For $\min Q=0$, inspect $b^Tz$ on each zero direction $z$. A negative value proves unboundedness below. Otherwise $Q(z)=0$ and copositivity imply $Hz\geq0$. Moving along $-z$ to a boundary does not increase the objective. Induction over faces then establishes an attained minimum.

Finally solve $H_{SS}t_S=-b_S$ on each face. For each feasible positive support, retain one interior representative and its affine dimension. In singular cases the routine homogenizes with a positive auxiliary coordinate and enumerates vertices where the kernel intersects the unit simplex. If the union of vertex supports covers every coordinate, averaging the vertices gives a strictly feasible point. The objective is constant within each stationary family. Results include the origin. Additional inequality constraints, field interpretations and vacuum assignments belong to the calling analysis.
