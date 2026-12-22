# Testing a specified generalized CP transformation

[Model Analysis](README.md) · [Detailed reference in Chinese](CP.zh-CN.md)

The `cp` command tests one candidate on a four-dimensional classical action with canonical kinetic terms. It can also test a specified background directly. To look for other candidates, use [search-cp](BASIS_SEARCH.md). For a distinction between explicit and spontaneous breaking, use [classify-cp](CP_CLASSIFICATION.md).

## Reproduce the scalar example

Run from the source root with Physics Research installed.

```sh
python -m model_analysis cp --model model_analysis/examples/cp_pair.json --cp-config model_analysis/examples/cp_pair_config.json
```

The potential is $V=S^\dagger M^2 S$ with all other local couplings set to zero. The example uses

$$
M^2=\begin{pmatrix}2&i\\-i&2\end{pmatrix},\quad
X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\quad
v=\begin{pmatrix}1+i\\1-i\end{pmatrix}.
$$

Canonical conjugation fails in this basis. Exchanging the two fields gives $X^\dagger M^2 X=(M^2)^*$ and $Xv^*=v$. Expect `canonical_cp_invariant=false`, `cp_invariant=true` and `vacuum_invariant=true`. This background tests the transformation only. The positive quadratic potential has its minimum at the origin.

## Conventions and limits

Supply `X` by kinetic block ID in the member order returned by [flavour](FLAVOUR.md). Use unitary matrices for complex blocks and real orthogonal matrices for real blocks. Omitted blocks use the identity. The remaining configuration accepts exact `matrices`, `parameters`, `real_symbols`, `unspecified` and optional `vevs`. Without VEVs, `vacuum_invariant` is null.

The calculation keeps couplings fixed and substitutes the transformed fields into each component monomial. The left- and right-handed Weyl conventions use $+X_L\sigma_2$ and $-X_R\sigma_2$ acting on the conjugated spinor at $x_P$. Inspect `test.first_mismatch` and `cp_square` for evidence.

Topological couplings are assumed zero. The test excludes general finite-group CP automorphisms, group-factor exchanges, gauge compensation and quantum anomalies. A failed candidate only rules out the specified transformation. A partial calculation can leave the verdict unresolved.
