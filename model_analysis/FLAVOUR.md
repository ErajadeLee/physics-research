# Flavour rotations and continuous symmetries

[Model Analysis](README.md) · [Detailed reference in Chinese](FLAVOUR.zh-CN.md)

The `flavour` command computes the continuous transformations that preserve a classical scalar and Weyl action. It also tests a supplied background and can rotate coefficients, generators and VEVs into another basis.

## Compare two parameter points

Run from the source root with Physics Research installed.

```sh
python -m model_analysis flavour --model model_analysis/examples/flavour_pair.json --flavour-config model_analysis/examples/flavour_pair_config.json
python -m model_analysis flavour --model model_analysis/examples/flavour_pair.json --flavour-config model_analysis/examples/flavour_pair_su2_config.json
```

The two charged scalars have potential $m^2 R+\lambda R^2+\kappa B^2$, with $R=S^\dagger S$ and $B=S_1^*S_2+S_2^*S_1$. In the first example the additional action symmetry has algebra $\mathfrak u(1)$. The second sets $\kappa=0$, restoring $\mathfrak{su}(2)$. Check `action` and `vacuum` separately in `flavour.json`. The run also writes an English `flavour.md` summary.

## Choosing the input

With only a field table, the calculation finds fixed generators preserving **every** independent coupling. A specific point can have a larger stabilizer. A list of `interactions` in the model validates those products without truncating the general action.

| Configuration | Convention |
| --- | --- |
| `unspecified` | `independent` leaves unlisted local coefficients free, `zero` removes them, and `error` requires all coefficients. |
| `parameters`, `real_symbols` | Assign exact coefficients by their compiled IDs. Declare real symbols for affine combinations. Use `"1/10"` instead of a floating-point value. |
| `matrices` | Each entry supplies `factors` and `matrix`. Rows and columns follow the first two field flavours. Use individual coefficients for ambiguous contractions. |
| `rotations` | Key each unitary or real orthogonal matrix by the first field ID in its kinetic block. The convention is $\phi_{\rm old}=U\phi_{\rm new}$. |
| `vevs` | Give exact component values using zero-based flavour and internal indices. Omitted components vanish. An empty array specifies zero background. Omitting the key leaves the vacuum untested. |

The solver allows mixing within blocks of equal Lorentz and internal representations, reality and canonical dimension. It subtracts independent gauge phases and retains declared global phases. The background test permits supported compensating gauge transformations. It does not test stationarity or minimality.

Check `diagnostics` and `coverage` for a partial result. The solver excludes extra real-linear mixing with conjugates, disconnected transformations and quantum corrections. See [rephasing symmetries](SYMMETRIES.md) for discrete phases, [generalized CP](CP.md) for conjugating transformations and [parameter counting](PARAMETER_COUNT.md) for generic orbit dimensions.
