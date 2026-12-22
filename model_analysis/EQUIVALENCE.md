# Comparing two models

[Model Analysis](README.md) · [Detailed reference in Chinese](EQUIVALENCE.zh-CN.md)

Use `equivalence` to compare the structure of two field tables or two classical local actions at exact parameter points. Distinct model IDs can describe equivalent physics under the declared mapping conventions.

## Reproduce both modes

Run from the source root with Physics Research installed.

```sh
python -m model_analysis equivalence --model model_analysis/examples/equivalence_left.json --right-model model_analysis/examples/equivalence_right.json
python -m model_analysis equivalence --model model_analysis/examples/equivalence_left.json --right-model model_analysis/examples/equivalence_right.json --equivalence-config model_analysis/examples/equivalence_config.json
```

Both examples return `verdict=equivalent`. The first compares representations up to relabelling and reordering. The second also verifies a basis transformation between two charged scalar mass matrices. With $S=UT$ the transformation satisfies

$$
U^\dagger\begin{pmatrix}1&0\\0&3\end{pmatrix}U
=\begin{pmatrix}2&-i\\i&2\end{pmatrix},\qquad
U=\frac{1}{\sqrt{2}}\begin{pmatrix}1&i\\i&1\end{pmatrix}.
$$

## Inputs and evidence

- `group_map` and `field_map` optionally specify complete bijections from left IDs to right IDs.
- Supplying both `left` and `right` selects action mode. Bind coefficients in the operator basis of each model using [exact parameter inputs](FLAVOUR.md). Explicitly choose `unspecified="zero"` to set unlisted terms to zero. The default requires all terms.
- `rotations` maps the first field ID of each left kinetic block to a unitary or real orthogonal matrix. The program applies the rotation before relabelling. Use [search-equivalence](BASIS_SEARCH.md) to search for continuous rotations.

Check `mode`, `verdict`, `reason` and `witness`. A structural obstruction or a mismatch of invariant tensor norms can establish inequivalence. Matching norms alone cannot establish equivalence. A finite search may return `undetermined` even when `status=complete`.

The structural comparison preserves the field grouping, group conventions and charge normalization. The action comparison assumes canonical kinetic terms and common gauge parameters and vacuum energy. It excludes quantum corrections, broken-phase vacua and generalized CP.
