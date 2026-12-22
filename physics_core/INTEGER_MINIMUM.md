# Minimum degree with nonnegative integer variables

[简体中文](INTEGER_MINIMUM.zh-CN.md) · [Physics Core](README.md)

`minimum_degree` solves integer equalities and congruences over the same variables. It uses the standard library and Core's integer routines and requires no SymPy installation.

## Input conventions

For integer target $t$, columns $a_i$ and coordinate moduli $m_j$, the problem is

$$
d_{\min} = \min_{n_i\geq0,\ n_i\in\mathbb Z}\ \sum_i n_i,\qquad
t_j + \sum_i n_i (a_i)_j \equiv 0 \pmod{m_j}.
$$

Use $m_j=0$ for an ordinary integer equality. A row with $m_j=1$ is automatic. Pass columns in variable order. They can repeat or contain negative entries. Include any desired opposite columns explicitly. Inputs must be Python `int` values. The routine rejects booleans, floats and strings.

```python
from physics_core.integer_minimum import minimum_degree

r = minimum_degree(
    target=[-2, 1],
    columns=[[1, 1], [1, 1], [-1, -1], [0, 3]],
    moduli=[0, 3],
)
assert r["minimum_degree"] == 2
assert r["solutions"] == [[2, 0, 0, 0], [1, 1, 0, 0], [0, 2, 0, 0]]
assert r["solutions_complete"]

# Both coordinates must change together. Each row alone has a solution.
s = minimum_degree([1, 0], [[1, 1]], [2, 2])
assert s["status"] == "impossible"
assert s["proof"]["kind"] == "smith_character"

# No solution occurs within the degree bound.
u = minimum_degree([-5], [[1]], [0], max_degree=4)
assert u["status"] == "undetermined"
assert u["proof"]["lower_bound"] == 5
```

## Results and certificates

| `status` | Interpretation |
| --- | --- |
| `found` | `minimum_degree` is proved. Each vector in `solutions` corresponds to the ordered columns. At least one minimizing vector is present. `solutions_complete` indicates whether every tie at that degree was enumerated. |
| `impossible` | No nonnegative degree admits a solution. `solutions_complete` is true. |
| `undetermined` | Search limits or input capacity prevented a decision. `minimum_degree` is null. |

The `kind` field of `proof` records the basis for the decision.

- `zero_target` means the zero vector satisfies every constraint.
- `coordinate_gcd` identifies a conflicting `axis` and the greatest common `divisor` of the row coefficients and modulus. A zero divisor indicates an equality with all coefficients zero.
- `one_sided` identifies an equality where no nonnegative combination of the contributions can move the target toward zero.
- `smith_character` supplies an integer direction $p$ and divisor $d$. Every $p\cdot a_i$ and $p_jm_j$ is divisible by $d$, while $p\cdot t$ fails the test. When $d=0$ the test requires exact zero. Smith reduction uses the lattice spanned by the input columns and nonzero modulus directions. After the lattice test succeeds, nonnegativity still needs checking.
- `shortest_path` proves minimal degree by breadth-first search on an additive graph. A step adds a column, reducing nonzero-modulus coordinates and keeping equality coordinates unchanged. On first reaching $-t$, all lower-degree reachable states are known. Backtracking follows decreasing distances with nondecreasing column indices to avoid permutation duplicates. Identical columns share distance records but remain separate output coordinates.
- `reachable_set_exhausted` means the target lies outside the exhaustively enumerated reachable set.

## Budgets and scope

`max_degree` defaults to 12 and can be zero. `max_solutions` and `max_operations` default to 256 and 2,000,000 and must be positive integers. Integer inputs and limits allow at most 512 bits. With $r$ coordinates and $k$ variables, the input capacity requires $r(k+2)+k\leq250000$. Two further safeguards retain at most $\lfloor10^6/(r+10)\rfloor$ search states and $\lfloor10^6/(k+10)\rfloor$ output solutions. Input or search capacity exhaustion yields `undetermined`. A truncated output list retains the proved degree and known solutions.

`operations_charged` counts work for inputs, lattice tests, search edges and backtracking copies. The optional dense Smith precheck applies to 2–8 coordinates, up to 64 distinct nonzero columns and at most 32-bit moduli and reduced column entries. Its reserved budget `smith_reserved` is charged in full. Exhausting this reservation still permits bounded search. The precheck and output backtracking can each stop early. Input validation, bit-level arithmetic costs and recovery of one known solution from predecessors at truncation incur no separate charges. These limits primarily govern enumeration.

The minimum degree covers the stated constraints only. Whether a particular physical coefficient is nonzero requires a separate calculation.
