# Minimum spurion degree under Abelian rephasing

[Model Analysis](README.md) · [Detailed reference in Chinese](SPURIONS.zh-CN.md)

The `spurions` command finds the lowest total degree in selected couplings that can multiply a target field product under the classical rephasing selection rules. It assumes an expansion in nonnegative powers around the point where all selected couplings vanish together.

## Run the scalar example

Run from the source root with Physics Research installed.

```sh
python -m model_analysis spurions --model model_analysis/examples/st_symmetry_fields.json --spurion-config model_analysis/examples/st_spurion_config.json
```

The target is $(\eta^\dagger\Phi)^2(\Phi^\dagger\Phi)$. With $q(\eta)=-1$ and $q(\Phi)=0$, the product has charge 2. The spurion $\lambda_5$ multiplying $(\Phi^\dagger\eta)^2$ has formal charge 2. The lowest allowed coefficient is therefore $\lambda_5^*$, recorded as `{"~lambda5": 1}` in the vacuum result.

## Input conventions

- `couplings` maps each name to a product $P_a$ in the convention $c_aP_a+\mathrm{h.c.}$. Use `~` for conjugation. Each name refers to a whole block of contractions and flavour components.
- `spurions` lists the adjustable couplings. The optional `set_to_zero` fixes other blocks to zero throughout the expansion.
- `targets` lists the field products to test. The solver checks derivative-free contractions including Lorentz representations and statistics. A target with more than eight fields can remain unresolved.
- `vev_fields` fixes the phases of selected scalar multiplets. If omitted, the vacuum and action tests coincide.

For each continuous generator the solver requires

$$
q(O)+\sum_a(n_a-\bar n_a)q(c_a)=0,\qquad q(c_a)=-q(P_a).
$$

Finite generators impose the corresponding congruences. The solver minimizes $\sum_a(n_a+\bar n_a)$ over nonnegative integer powers. For self-conjugate blocks it uses one column only.

Read `targets[i].action` and `targets[i].vacuum` separately. A `found` result gives the minimum degree. Check `solutions_complete` before treating the listed solutions as exhaustive. An `impossible` result excludes the chosen insertions under these phase constraints. An `invalid_target` lacks a compatible invariant contraction. An `undetermined` result remains open.

The minimum is a selection-rule bound. Allowed contributions can cancel. This calculation determines neither a nonzero loop order nor a Wilson coefficient. It does not minimize the potential or search for nondiagonal gauge compensation.
