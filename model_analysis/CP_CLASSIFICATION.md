# Classifying classical CP breaking

[Model Analysis](README.md) · [Detailed reference in Chinese](CP_CLASSIFICATION.zh-CN.md)

Use `classify-cp` to ask three questions at a fixed point. Does the action admit a generalized CP symmetry? Does any such symmetry preserve the chosen background up to the supported gauge transformations? Is a CP-breaking background a proven global minimum?

## Run an example

Run from the source root with Physics Research installed.

```sh
python -m model_analysis classify-cp --model model_analysis/examples/cp_pair.json --cp-config model_analysis/examples/classify_cp_spontaneous.json --output-dir runs
```

The example gives `spontaneous_cp_violation` with a certified minimum of $-4$ in the example units. The [explicit breaking](examples/classify_cp_explicit.json) and [gauge compensation](examples/classify_cp_gauge.json) configurations use the same field table at different points.

## Configuration

Use exact [flavour bindings](FLAVOUR.md) for the local couplings. A supplied `X` is the first candidate. Use [cp](CP.md) to test only that matrix. Omit `vevs` to study the action alone. An empty array specifies the zero background. Setting `unspecified` to `zero` removes every unlisted local coupling.

| Verdict | Interpretation |
| --- | --- |
| `explicit_cp_violation` | No CP transformation preserves the action within the declared scope. |
| `action_cp_conserving` | The action admits CP. No background was supplied. |
| `cp_conserving` | A common CP preserves the action and the background gauge orbit. Inspect `minimum.status` independently. |
| `spontaneous_cp_violation` | The background breaks every allowed CP of a CP-invariant action and has a global-minimum certificate. |
| `cp_breaking_background` | The background breaks all allowed CP symmetries, but it lacks a global-minimum certificate or fails the minimum test. |
| `undetermined` | Available evidence cannot settle the question. |

Read `certificate`, `candidate`, `witness_scope` and `search` separately. A bounded [matrix search](BASIS_SEARCH.md) can miss a CP transformation. The calculation assumes canonical kinetic terms and zero topological couplings. It excludes general group-factor exchanges, arbitrary gauge-orbit searches, quantum effects and predictions for observables.
