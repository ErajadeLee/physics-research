# Export a canonical component action

[简体中文 · Detailed reference](EXPORT_RGE.zh-CN.md) · [Model Analysis](README.md)

The `export-rge` command translates a field table and coupling assignments into canonically normalized real scalar coordinates, the potential, the left-handed Weyl mass matrix and gauge generators. Model Analysis uses Physics Core and SymPy for this step. [Physics RGE](../physics_rge/README.md) derives the evolution equations separately.

## Run from the source root

```powershell
python -m model_analysis export-rge --model model_analysis/examples/rg_scalar_fields.json --config model_analysis/examples/rg_scalar.json
python -m model_analysis export-rge --model model_analysis/examples/sm_fields.json --config model_analysis/examples/rg_sm_top.json
python -m model_analysis export-rge --model model_analysis/examples/ma_symmetry_fields.json --config model_analysis/examples/rg_ma_one.json
```

## Bind coefficients

First run `lagrangian` for the same model and version. Match each coefficient to its invariant. Internal coefficient numbers depend on the field table and basis. Supply the family with `real_symbols`, `parameters`, `matrices` and `unspecified`. Choosing `unspecified="zero"` turns off every omitted term. The downstream equations must still be checked for closure.

| Configuration | Convention |
| --- | --- |
| `rg_scalar.json` | Real singlet with $V=m^2s^2/2+\lambda s^4/24$ |
| `rg_sm_top.json` | Standard Model with the top Yukawa coupling retained |
| `rg_ma_doublets.json` | Two doublets with self-couplings $\lambda_{1,2}/2$ and mixed terms $\lambda_3,\lambda_4,\lambda_5/2+\mathrm{h.c.}$, with Yukawa and fermion masses off |
| `rg_ma_one.json` | Adds the indicated $y_t,y_N,M_N$ entries. In this basis $c_{V,5}=\lambda_3$ and $c_{V,6}=\lambda_3+\lambda_4$ |

The exporter normalizes scalar kinetic terms by Cholesky decomposition and uses the real embedding of complex fields. Dynkin indices fix the gauge metric with long roots of length squared two. The symmetric Weyl matrix follows the mass module's field order and multiplicity conventions. Use the gauge calculation separately for kinetic mixing among multiple U(1) factors.

## Check the exported action

`status=complete` confirms export of the local action. Inspect `components.fields`, the powers and coefficients in `scalar_terms`, and the upper-triangular real and imaginary entries in `weyl_entries`. Use `weyl_fields`, `scalar_generators`, `bindings` and `coordinates` to check conventions. The `action_id` ties the components to the model and parameter family.
