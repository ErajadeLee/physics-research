# Continuous flavour symmetries along a real parameter line

[简体中文 · Detailed reference](STRATA.zh-CN.md) · [Model Analysis](README.md)

Use `strata` to find the real values of $t$ at which the dimension of the classical flavour symmetry increases. The command also finds the generators shared by the whole family. The generators at a typical point may depend on $t$, so the common symmetry can be smaller than the generic symmetry.

## Compare four examples

Run from the source root with Physics Research installed. Each command writes `strata.json` and `strata.md` in a new directory under `results`.

```sh
python -m model_analysis strata --model model_analysis/examples/flavour_pair.json --strata-config model_analysis/examples/strata_pair.json --output-dir results
python -m model_analysis strata --model model_analysis/examples/flavour_pair.json --strata-config model_analysis/examples/strata_rotating.json --output-dir results
python -m model_analysis strata --model model_analysis/examples/strata_triplet_model.json --strata-config model_analysis/examples/strata_triplet.json --output-dir results
python -m model_analysis strata --model model_analysis/examples/st_symmetry_fields.json --strata-config model_analysis/examples/strata_st.json --output-dir results
```

All dimensions exclude independent gauge phases acting on the fields.

| Configuration | Common dimension | Generic dimension | Enhanced dimension and location |
| --- | ---: | ---: | --- |
| `strata_pair.json` | 1 | 1 | 3 at $t=1$ |
| `strata_rotating.json` | 0 | 1 | No enhancement |
| `strata_triplet.json` | 2 | 2 | 4 at $t=\pm\sqrt{2}$ |
| `strata_st.json` | 1 | 1 | 2 at $t=0$ |

The first example has a mass-squared matrix $\mathrm{diag}(1,t)$. Equal eigenvalues allow rotations between two charged scalar flavours. In the second example the eigenvalues are $\pm\sqrt{1+t^2}$. A relative phase survives at every real $t$, but its generator rotates with the eigenbasis. No fixed relative phase survives along the entire line.

## Define the family

List one real parameter in `real_symbols`. Bind the local coefficients using [flavour conventions](FLAVOUR.md). For the first example the full configuration is

```json
{
  "real_symbols": ["t"],
  "unspecified": "zero",
  "matrices": [{"factors": ["~S", "S"], "matrix": [[1, 0], [0, "t"]]}]
}
```

Each coefficient must be affine in the parameter. Use exact integers, fractional strings or supported algebraic expressions. The default `unspecified="independent"` leaves other coefficients free. If any remain, explicitly set `independent_mode="common"` to require invariance for every choice of those coefficients at each $t$. Otherwise the calculation returns `partial`. Use [multistrata](MULTISTRATA.md) to vary several parameters together.

## Check the evidence

Infinitesimal invariance of the component action gives a real matrix $A(t)=A_0+tA_1$. The kernel of the stacked constant matrices gives the common generators. A nonzero minor of generic rank supplies candidate roots. The solver checks the rank of the entire matrix at every distinct real root before adding a point to `special_points`.

- Inspect `certificate` for the matrix entries and the chosen minor. The field `rank_drop` gives the increase in symmetry dimension. A root's `multiplicity` refers only to the minor.
- Use `generic.excluded_values` to identify exceptions. Rerun [flavour](FLAVOUR.md) with a special point's `configuration` to check its generators.
- A `complete` result settles the dimensions on the specified line. Equal dimensions do not imply identical Lie algebras. When the result is `partial`, an empty list of special points leaves enhancement unresolved.

The calculation concerns the classical action. Vacuum alignment, disconnected symmetries, anomalies and radiative stability require separate checks.
