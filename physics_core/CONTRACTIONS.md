# Sparse tensor contraction and dummy indices

[简体中文](CONTRACTIONS.zh-CN.md) · [Physics Core](README.md)

## Conventions

Each case-sensitive Latin letter names one axis. Components start at zero. Commas separate tensors and the right side of the arrow lists free indices in output order. Leave the right side empty for a scalar. Declare one positive integer dimension per index in `dimensions`.

The default strict Einstein convention requires each free index to occur once in the input and each summed index twice. Repeated indices on a single tensor select diagonal components. With `strict=false`, all slots sharing a label must have the same coordinate and every index omitted from the output is summed. This allows diagonal extraction, row sums and a free index shared by several factors.

`contract` operates on explicit commuting scalar coefficients. Missing components are zero. Supply any conjugation, metric, Grassmann signs, symmetric permutations or physical normalization explicitly. In a nonorthogonal basis include the required metric. When starting from a model's `TensorIndex`, use `unflatten` to recover axis coordinates from a component offset and map the dimensions in `shape` to the labels of the current expression.

## Python example

~~~python
from fractions import Fraction
from physics_core.contractions import canonicalize_indices, contract

a = {(0, 1): Fraction(1, 3), (1, 1): 5}
b = {(1, 0): 2}
out = contract("ij,jk->ki", [a, b], dimensions={"i": 2, "j": 2, "k": 3})
assert out == {(0, 0): Fraction(2, 3), (0, 1): 10}
assert contract("ii->", [a], dimensions={"i": 2}) == {(): 5}
assert canonicalize_indices("iq,qk->ki") == "ia,ak->ki"
~~~

Python accepts integers, `Fraction` and exact commuting SymPy expressions constructed by the caller. Both zero scalars and zero tensors return empty mappings. Use `out.get((), 0)` to read a scalar. Canonicalization preserves free indices and the order of slots and tensors. It renames dummy indices by first appearance using available letters from a–z, then A–Z. It does not identify equivalences from permuting tensor factors.

## Rank-four tensors

For explicit components $\lambda_{abcd}$, the next example evaluates

$$
C_{abcd} = \sum_{e,f}\lambda_{abef}\lambda_{efcd}.
$$

~~~python
import sympy as sp
from physics_core.contractions import contract

lam = sp.Symbol("lam", real=True)
tensor = {(0, 0, 0, 0): lam, (1, 1, 1, 1): lam}
result = contract("abef,efcd->abcd", [tensor, tensor],
                  dimensions={s: 2 for s in "abcdef"})
assert result == {key: lam**2 for key in tensor}
~~~

This is one contraction. Computing a model's one-loop coefficient also requires the external-leg permutations, weights and other channels prescribed by the physical analysis.

## JSON and CLI

Run these examples from the source root.

~~~powershell
python -m physics_core contract --config physics_core/examples/contract_trace.json
python -m physics_core contract --config physics_core/examples/contract_quartic.json
~~~

The first uses the standard library and returns the scalar $1/2$. The second uses SymPy 1.13 or 1.14. Define tensors in `tensors` and reuse their names, or supply a component list directly in `operands`. Each component pairs a coordinate array with a value. Duplicate coordinates are rejected.

~~~json
{
  "expression": "abef,efcd->abcd",
  "dimensions": {"a": 2, "b": 2, "c": 2, "d": 2, "e": 2, "f": 2},
  "real_symbols": ["lam"],
  "tensors": {
    "quartic": [
      [[0, 0, 0, 0], "lam"],
      [[1, 1, 1, 1], "lam"]
    ]
  },
  "operands": ["quartic", "quartic"]
}
~~~

Without symbols, use integers or rational strings such as `"-3/4"`. Declaring `real_symbols` invokes the [restricted polynomial parser](ALGEBRA.md). It accepts real symbols, rationals, square roots of nonnegative rationals, arithmetic operations and nonnegative integer powers. Denominators must be nonzero constants.

| Field | Meaning |
| --- | --- |
| `canonical_expression`, `index_map`, `canonical_dimensions` | Normalized expression, dummy-index renaming and corresponding dimensions |
| `output`, `shape` | Output index order and axis sizes |
| `result` | Nonzero components ordered by output coordinates. Values are strings. Scalars use an empty index array. |
| `products` | Component products actually evaluated after matching shared indices |
| `peak_entries`, `operations` | Largest input or intermediate component count and work charged to the budget |

## Limits

The routine accepts up to 64 tensors and 1,024 expression characters. Sparse lookup tables match shared indices. An index is summed once every factor using it has entered the product. Contraction favors pairs with shared indices. Runtime depends on the support and coefficient complexity.

The default `max_operations=2000000` covers validation, matching, products and accumulation. `max_entries=500000` limits each sparse input or intermediate mapping. Rational numerators and denominators each allow 8,192 bits. Symbolic JSON inputs also use the polynomial budgets, with `max_degree=32` and `max_terms=5000`. Direct SymPy scalars participate in arithmetic without automatic expansion. Internal simplification has no separate time limit.

When a budget is exhausted, `contract` raises `ResourceLimit`. `analyze_contraction` and the CLI return `status=partial`, `result=null` and diagnostics so a truncated computation remains distinguishable from a zero tensor. Invalid formats or coordinates raise an error.
