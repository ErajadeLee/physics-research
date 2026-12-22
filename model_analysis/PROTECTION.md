# Do classical symmetries enforce parameter relations?

[Model Analysis](README.md) · [Detailed reference in Chinese](PROTECTION.zh-CN.md)

The `protection` command asks which relations follow from the continuous generators shared by a constrained family of local classical actions. Couplings fixed to zero stay zero throughout the test.

## Reproduce partial protection

Run from the source root with Physics Research installed.

```sh
python -m model_analysis protection --model model_analysis/examples/strata_triplet_model.json --protection-config model_analysis/examples/protection_partial.json
```

Three equally charged complex scalars have a quadratic matrix $\mathrm{diag}(x,y,0)$. The input imposes $x=y$ and $x=2$. The common $U(2)$ rotations require equal masses while allowing the common mass to vary. Expect `partly_protected`. Inspect `checks` and `enforced_relations` to see which constraints survive.

## Configure and interpret the test

Use the affine parameters and relation syntax of [multistrata](MULTISTRATA.md). If couplings remain independent, explicitly select `independent_mode="common"`. The solver finds fixed generators on the constrained family and then reapplies them to the unconstrained family. A gain in symmetry dimension alone does not prove every relation.

| Verdict | Meaning |
| --- | --- |
| `protected` | The generators enforce every nontrivial relation tested. |
| `partly_protected` | At least one nontrivial relation is established and another remains unproven. |
| `not_established` | This method did not establish protection of the requested relations. |
| `empty` or `identity` | The domain is empty or the input contains only identities. |
| `undetermined` | A real point is unverified or the calculation is incomplete. |

The verdict concerns the chosen family. A different set of generators for the same constraint ideal can alter individual checks. The calculation omits discrete transformations, vacuum conditions, anomalies and radiative corrections.

To test supplied beta functions separately, pass the generated `relations.json` to `python -m quantum_analysis rg-stability` using `--relations` and the matching `--config`. The `relations_id` binds the model, parameter family, variable ordering and relations. Recompute the record when any of these inputs change. A consistent identifier alone cannot establish the physical validity of external equations.
