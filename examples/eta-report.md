# Physics research report

| Execution | Research | Report | Stop reason |
| --- | --- | --- | --- |
| complete | completed | complete | requested |

Report completeness concerns the records. Physical conclusions depend on each test and its limits.

## Objective and model

| Item | Specification |
| --- | --- |
| Objective | Derive only the one-loop gauge coefficients of the Standard Model with one extra complex scalar doublet eta (Y = +1/2, odd under global Z2). |
| Model | Field model |
| Budget | \{"max_controls": 4, "max_notes": 24, "max_runs": 12, "max_seconds": 600\} |
| Usage | \{"controls": 0, "notes": 0, "runs": 1\} |

The normalized model below expands shorthand fields and groups. The original input is in report.json.

| Model assumptions | Definition |
| --- | --- |
| Spacetime | \{"dimension": 4, "signature": \[1, 3\]\} |

| Group | Definition |
| --- | --- |
| color | \{"family": "A", "kind": "lie", "rank": 2, "role": "gauge"\} |
| weak | \{"family": "A", "kind": "lie", "rank": 1, "role": "gauge"\} |
| Y | \{"charge_unit": "1/6", "kind": "u1", "role": "gauge"\} |
| Z2 | \{"kind": "cyclic", "order": 2, "role": "global"\} |

| Field | Definition |
| --- | --- |
| Phi | \{"canonical_dimension": "1", "flavours": 1, "lorentz": \["0", "0"\], "reality": "complex", "representations": \{"Y": "1/2", "Z2": 0, "color": \[0, 0\], "weak": \[1\]\}, "statistics": "boson"\} |
| L | \{"canonical_dimension": "3/2", "flavours": 3, "lorentz": \["1/2", "0"\], "reality": "complex", "representations": \{"Y": "-1/2", "Z2": 0, "color": \[0, 0\], "weak": \[1\]\}, "statistics": "fermion"\} |
| ec | \{"canonical_dimension": "3/2", "flavours": 3, "lorentz": \["1/2", "0"\], "reality": "complex", "representations": \{"Y": "1", "Z2": 0, "color": \[0, 0\], "weak": \[0\]\}, "statistics": "fermion"\} |
| Q | \{"canonical_dimension": "3/2", "flavours": 3, "lorentz": \["1/2", "0"\], "reality": "complex", "representations": \{"Y": "1/6", "Z2": 0, "color": \[1, 0\], "weak": \[1\]\}, "statistics": "fermion"\} |
| uc | \{"canonical_dimension": "3/2", "flavours": 3, "lorentz": \["1/2", "0"\], "reality": "complex", "representations": \{"Y": "-2/3", "Z2": 0, "color": \[0, 1\], "weak": \[0\]\}, "statistics": "fermion"\} |
| dc | \{"canonical_dimension": "3/2", "flavours": 3, "lorentz": \["1/2", "0"\], "reality": "complex", "representations": \{"Y": "1/3", "Z2": 0, "color": \[0, 1\], "weak": \[0\]\}, "statistics": "fermion"\} |
| eta | \{"canonical_dimension": "1", "flavours": 1, "lorentz": \["0", "0"\], "reality": "complex", "representations": \{"Y": "1/2", "Z2": 1, "color": \[0, 0\], "weak": \[1\]\}, "statistics": "boson"\} |

## Questions and coverage

Strict mode permits only the required tasks and declared controls. Optional questions are suggestions for future studies.

Completed 1/1 required questions. This count excludes optional studies.

### Required questions

| Task | Scope | Question | Status | Missing inputs | Evidence |
| --- | --- | --- | --- | --- | --- |
| gauge | Model | One-loop gauge beta functions | complete | — | E1 |

### Optional questions

| Task | Scope | Question | Status | Missing inputs | Evidence |
| --- | --- | --- | --- | --- | --- |
| spectrum | Model | Stationarity and mass spectra | needs_input | breaking | — |
| vacuum-stability | Model | Boundedness and tree-level vacua | needs_input | config | — |
| vacuum-study | Model | Tree-level and fixed-scale one-loop vacua | needs_input | binding, config | — |
| parameter-count | Model | Independent parameters and bounds | needs_input | config | — |
| classify-cp | Model | CP properties of the action and vacuum | needs_input | config | — |
| evidence | Model | Gauge and candidate current tests | needs_input | config | — |

## Evidence and limitations

### E1 · gauge · Model

| Execution | Verdict | Control for |
| --- | --- | --- |
| complete | computed | — |

One-loop operator closure and invariance of a parameter relation require separate checks.

| Quantity | Path | Unit | Value |
| --- | --- | --- | --- |
| One-loop gauge coefficients | /summary/coefficients | — | \{"Y": "7", "color": "-7", "weak": "-3"\} |
| Abelian coefficient matrix | /summary/abelian/b_matrix | — | \[\["7"\]\] |
| Equation count | /summary/equation_count | — | 3 |

## Reproducibility

| Record | Value |
| --- | --- |
| report_id | c7c3815615822de166574764d7ae73a5227dff67787f0896ef99f8d9d892ee0b |
| contract_id | f508f7daeb1f252fd53ee6e3ab3083beb91a5e434e07539e3f56841f1c391fe0 |
| model_id | 31024e19b656f8a13d24147603f339cc5a84c48117c1af3aab621c67e93d234a |
| Versions | \{"model_analysis": "0.19.0", "physics_core": "0.7.0", "physics_dispatch": "0.19.0", "physics_rge": "0.3.0", "quantum_analysis": "0.7.0"\} |

### evidence/E1.json

| Record | Value |
| --- | --- |
| receipt_id | 6d5e53637b4fabad7af6d5c5d60984c01220d154de813d975108e02e49db2de9 |
| input_id | bfa98229b2b0f82936fdf40a0df8c4d95fb63b1ed50e2a024864bae73cc2ae7b |

| Stage | Status | Result ID |
| --- | --- | --- |
| rge.gauge | complete | cb3000d05ed9e1057719e962cb125d397da861ef0f0c7a6acc8a5d5380b00337 |
