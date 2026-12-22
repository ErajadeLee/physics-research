# Continuous flavour symmetries across several parameters

[简体中文 · Detailed reference](MULTISTRATA.zh-CN.md) · [Model Analysis](README.md)

Use `multistrata` to find the conditions under which a family of classical actions has a given continuous flavour symmetry dimension. Couplings may depend affinely on several real parameters. Additional polynomial equations can restrict the family to curves, surfaces or isolated points.

## Explore a two-parameter family

Run from the source root with Physics Research installed.

```sh
python -m model_analysis multistrata --model model_analysis/examples/strata_triplet_model.json --multistrata-config model_analysis/examples/multistrata_triplet.json
python -m model_analysis multistrata --model model_analysis/examples/strata_triplet_model.json --multistrata-config model_analysis/examples/multistrata_curve.json
python -m model_analysis multistrata --model model_analysis/examples/strata_triplet_model.json --multistrata-config model_analysis/examples/multistrata_inconsistent.json
```

Three complex scalars with the same gauge charge have mass-squared matrix $\mathrm{diag}(x,y,0)$. The other local couplings vanish. After removing the common gauge phase, the first run gives the following dimensions.

| Condition | Continuous dimension |
| --- | ---: |
| $xy(x-y)\ne0$ | 2 |
| $xy(x-y)=0$ away from the origin | 4 |
| $x=y=0$ | 8 |

The second run adds $xy=1$. Only $(1,1)$ and $(-1,-1)$ retain dimension 4. The third additionally imposes $x=0$, so `domain_status` is `empty`. Negative mass-squared parameters are allowed in this symmetry calculation. A potential minimum requires a separate analysis.

## Specify the domain

- List two or more distinct names under `real_symbols`. For one parameter use [strata](STRATA.md).
- Specify `parameters` and `matrices` using exact [flavour bindings](FLAVOUR.md). If unassigned coefficients remain free, set `independent_mode="common"` explicitly to retain only generators shared by all choices of those coefficients.
- Each expression in `relations` is a real polynomial set equal to zero. For a coupling proportional to $xy$, bind it to a new symbol $z$ and add `"z-x*y"` as a relation.
- Each entry in `points` must give an exact real value for every parameter and satisfy every relation. Replay the returned `configuration` using `flavour` to check a point's Lie algebra.

## Interpret a stratum

For each entry in `strata`, every expression in `equations` must vanish and at least one expression in `nonzero_any` must be nonzero. The solver derives these conditions from minors of the infinitesimal variation matrix $A$. With $k$ kinetic generators and $g$ independent gauge directions, the resulting dimension is $k-g-\mathrm{rank}(A)$.

A `real_status` of `witnessed` means the program has a real example. An `unknown` stratum could be empty even when the command reports `complete`. The calculation can construct every rank condition without proving that every stratum has a real point. A constrained domain can have branches of different generic ranks.

## Further examples

```sh
python -m model_analysis multistrata --model model_analysis/examples/flavour_pair.json --multistrata-config model_analysis/examples/multistrata_pair.json
python -m model_analysis multistrata --model model_analysis/examples/st_symmetry_fields.json --multistrata-config model_analysis/examples/multistrata_st.json
```

The first has dimension 3 at the origin and 1 elsewhere. The singlet–triplet example varies `c_V_10` as $x+iy$ while keeping 84 other real coefficients independent. The common dimension rises from 1 to 2 at the origin. Additional tuning of the remaining coefficients can reveal further symmetries outside this test.

Check `diagnostics` if the result is `partial`. The reported dimensions concern continuous classical flavour transformations. To test whether they enforce chosen parameter relations, use [protection](PROTECTION.md).
