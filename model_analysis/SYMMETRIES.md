# Gauge anomalies and rephasing selection rules

[简体中文 · Detailed reference](SYMMETRIES.zh-CN.md) · [Model Analysis](README.md)

Use `anomalies` for chiral gauge consistency checks and `symmetries` for classical selection rules. A classical symmetry can have a mixed anomaly. Inspect each result independently.

## Run the anomaly controls

From the source root with Physics Research installed, run

```sh
python -m model_analysis anomalies --model model_analysis/examples/sm_fields.json
python -m model_analysis anomalies --model model_analysis/examples/witten_doublet.json
```

The Standard Model passes. A single Weyl doublet fails the ordinary SU(2) Witten check. Both commands exit normally because both calculations finish successfully. Read `status` in the JSON. A known nonzero anomaly gives `failed` even if `complete` is false. A `partial` result leaves at least one test unresolved.

[Quantum Analysis](../quantum_analysis/README.md) computes the chiral contributions from the field table. For a simple factor $G$ the mixed coefficient is

$$
A_{G^2U(1)_a}=\sum_f \epsilon_f n_f T_G(R_f) Y_{fa}.
$$

The chirality sign is positive for left-handed Weyl fields and negative for right-handed fields. The multiplicity $n_f$ counts flavours and spectator representations. The SU(N) fundamental has $T=1/2$. Inspect `contributions` to trace individual terms. The checks omit discrete gauge anomalies, general global group topology and non-spin manifolds.

## Compare selection rules

```sh
python -m model_analysis symmetries --model model_analysis/examples/sm_fields.json
python -m model_analysis symmetries --model model_analysis/examples/st_symmetry_fields.json --symmetry-config model_analysis/examples/st_symmetry_config.json
python -m model_analysis symmetries --model model_analysis/examples/ma_symmetry_fields.json --symmetry-config model_analysis/examples/ma_symmetry_config.json
python -m model_analysis symmetries --model model_analysis/examples/real_sign_fields.json --symmetry-config model_analysis/examples/real_sign_config.json
```

Each command writes English Markdown and JSON under `model_analysis_runs` unless `--output-dir` selects another location. The default `--quantum auto` checks anomalies when the compatible module is available. Use `--quantum off` to skip those checks or `--quantum required` to require them.

| Input | Expected result |
| --- | --- |
| Standard Model | Independent classical baryon and lepton number directions |
| Singlet–triplet and Ma configurations | Removing `lambda5` alone restores a continuous phase that forbids $(\eta^\dagger\Phi)^2(\Phi^\dagger\Phi)$. Removing `portal` alone does not suffice. |
| Real scalar | Removing both `linear` and `cubic` restores a sign symmetry. |

In the singlet–triplet example the selected continuous current passes the mixed gauge checks and fails the gravitational check. This result concerns the global current. The separate `gauge_anomalies` result for the model is `passed`.

## Specify the search

Start from the [singlet–triplet configuration](examples/st_symmetry_config.json). The solver enumerates the renormalizable derivative-free scalar and Weyl terms allowed by the field table. A model's `interactions` list does not restrict that enumeration.

- `couplings` assigns names to whole field products and their conjugates. A single name can cover several independent contractions.
- `vev_fields` fixes the overall phases of selected scalar multiplets. This background test omits minimization and general gauge compensation.
- `set_to_zero` removes blocks before the search. `search_blocks` limits the additional blocks that may be removed. `probe` selects individual blocks for symmetry enhancement tests.
- Each item in `targets` needs a unique `id` and a list of `factors`. Use `~` for conjugation.

## Interpret the output

The solver assigns one phase $\theta_i$ in turns to each multiplet and solves $D\theta=0\bmod 1$ for the integer matrix of net field powers. Real fields satisfy $2\theta_i=0\bmod 1$, allowing a sign flip. The `action` and `vacuum` entries distinguish all solutions (`total`), known transformations (`known`) and the quotient (`additional`).

For each target, `protection` records the smallest number of additional blocks to remove and the charge evidence. Inspect `minimum_layer_complete` before treating the list as exhaustive. An inconclusive search leaves other possibilities open. Check `declared_invariant_count` separately for the Lorentz, statistics and internal representation constraints.

A phase selection rule alone cannot predict a nonzero amplitude or guarantee radiative stability. Use [flavour](FLAVOUR.md) for continuous mixing, [CP](CP.md) for conjugating transformations and [spurions](SPURIONS.md) for minimum coupling powers.

For background, see [Ivanov and Nishi on Smith reduction](https://arxiv.org/abs/1309.3682) and [Wang, Wen and Witten on SU(2) anomalies](https://arxiv.org/abs/1810.00844).
