# Searching for generalized CP and changes of basis

[Model Analysis](README.md) · [Detailed reference in Chinese](BASIS_SEARCH.zh-CN.md)

Use `search-cp` to find a generalized CP matrix $X$ for a classical action, or `search-equivalence` to find a field map and a basis rotation $U$ between two fixed parameter points. Both commands use exact arithmetic and verify candidate transformations term by term.

## Try the two-scalar examples

From the source root with Physics Research installed, run

```sh
python -m model_analysis search-cp --model model_analysis/examples/cp_pair.json --cp-config model_analysis/examples/search_cp_quartic.json
python -m model_analysis search-equivalence --model model_analysis/examples/cp_pair.json --right-model model_analysis/examples/cp_pair.json --equivalence-config model_analysis/examples/search_equivalence_quartic.json
```

The input contains two complex scalars with identical charges. Neither configuration supplies the answer. One valid CP matrix and one valid change of basis are

$$
X=\frac{1}{25}\begin{pmatrix}7&24i\\24i&7\end{pmatrix},
\qquad U=\frac15\begin{pmatrix}3&4i\\4i&3\end{pmatrix}.
$$

The conventions are $S(x)\mapsto X S^*(x_P)$ and $S_{\rm left}=U S_{\rm right}$. Other matrices may also pass verification.

## Inputs and results

- For CP, use a [CP configuration](CP.md) without `X`. If `vevs` is present, the candidate must also satisfy $Xv^*=v$. This search omits gauge compensation.
- For equivalence, supply `left` and `right` in the [equivalence configuration](EQUIVALENCE.md) and omit `rotations`. The optional `field_map` and `group_map` fix the discrete mapping.
- A `found` verdict includes `witness.X` or `witness.rotations`. Inspect `verification` for the full component check. Matching derivative Gram matrices alone would be insufficient.
- An `inequivalent` verdict requires independent evidence against equivalence. An `undetermined` verdict leaves the question open. A failed candidate cannot establish physical CP violation.

The search tries the identity, phase equations and simultaneous intertwiners. Degenerate eigenspaces, algebraic extensions and phases outside the supported set can hide solutions. Use `--max-candidates`, `--max-trials` and, for equivalence, `--max-mappings` to control the finite search. Read `diagnostics` whenever `status` is `partial`.
