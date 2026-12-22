# Quantum evidence for one model

[简体中文](EVIDENCE.zh-CN.md) · [Module guide](README.md)

Use `evidence` to collect separate results for gauge anomalies, a global current, cyclic factors, classical protection and RG stability at a specified loop order. The default empty configuration requests continuous gauge anomalies and the supported Witten tests. Only an RG request loads the separate Physics RGE engine and symbolic dependencies.

## Standard Model examples

From the source root, check the gauge spectrum and a candidate global current.

~~~powershell
python -m quantum_analysis evidence --model quantum_analysis/examples/sm_fields.json --config quantum_analysis/examples/evidence_sm.json
~~~

The search selects a rational combination of $B$ and $L$ that charges $(u^c d^c d^c)^2$. The mixed gauge coefficients vanish but the mixed gravitational term survives. Expect `anomaly_status=passed`, `current_status=failed` and `rg_status=not_requested`.

The following PowerShell commands generate a one-loop gauge system and test whether the flow preserves zero hypercharge coupling.

~~~powershell
$g = python -m physics_rge gauge --model physics_rge/examples/gauge_sm.json | ConvertFrom-Json
python -m quantum_analysis evidence --model physics_rge/examples/gauge_sm.json --config quantum_analysis/examples/evidence_gauge.json --system $g.report_json
~~~

The derivative is proportional to $g_Y^3$, giving `rg_status=closed` at $g_Y=0$ in this gauge subsystem.

## Classical protection and RG stability

Use the classical protection report for real $\lambda_5=0$ and the supplied one-loop equations from [Merle and Platscher, Appendix A](https://arxiv.org/abs/1507.06314).

~~~powershell
$c = python -m model_analysis protection --model model_analysis/examples/ma_symmetry_fields.json --protection-config model_analysis/examples/protection_ma.json | ConvertFrom-Json
python -m quantum_analysis evidence --model model_analysis/examples/ma_symmetry_fields.json --config quantum_analysis/examples/evidence_ma.json --classical $c.report_json
~~~

Expect `classical_status=protected` and `rg_status=closed`. This example requests no separate global current. Neither finding establishes protection to all orders.

For an end-to-end check with a generated action, the next example retains the top Yukawa and one active neutral Yukawa with its Majorana mass. Both the classical report and the component action describe the same parameter family.

~~~powershell
$m = "model_analysis/examples/ma_symmetry_fields.json"
$a = python -m model_analysis export-rge --model $m --config model_analysis/examples/rg_ma_one.json | ConvertFrom-Json
$b = python -m physics_rge matter --action $a.report_json | ConvertFrom-Json
$c = python -m model_analysis protection --model $m --protection-config model_analysis/examples/protection_ma_one.json | ConvertFrom-Json
python -m quantum_analysis evidence --model $m --config quantum_analysis/examples/evidence_ma_one.json --system $b.report_json --classical $c.report_json
~~~

Expect `anomaly_status=passed`, `classical_status=protected` and `rg_status=closed`.

## Configuration and interpretation

Call `quantum_analysis.analyze_evidence(model, config, classical=None, system=None)` from Python.

| Field | Purpose |
| --- | --- |
| `currents` | One current or a candidate space with a target field product |
| `discrete` | Cyclic factor IDs to check individually. Use `joint` for subgroup restrictions of a product. |
| `rg` | A [stability configuration](RG_STABILITY.md) or relations and witnesses with a separate generated system |
| `max_weights`, `max_operations` | Gauge and current search limits. Set RG budgets inside `rg`. |

Supply a complete `protection` report with its relations record via `--classical`. The optional `--system` must identify the same model and provide a complete generated system. When both are supplied, the parameter family must also agree.

Read `status` for completion and the individual status fields for physical findings. A complete calculation may include counterexamples. A partial result preserves completed checks. A search that finds no charged direction returns `current_status=no_direction`. The classical protecting generator and the tested current require an independent comparison even for identical field tables.

The `rg` record preserves equations and any counterexample. `rg_status` distinguishes `closed`, `violated`, `undetermined`, `empty`, `incomplete`, `unavailable` and `not_requested`. The supplied order does not cover higher loops, finite corrections or threshold matching. The `all_orders` verdict remains `not_established`.
