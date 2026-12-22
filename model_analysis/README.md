# Model Analysis 0.19.0

[简体中文](README.zh-CN.md) · [Physics Core](../physics_core/README.md) · [Physics Dispatch](../physics_dispatch/README.md)

Model Analysis is the Python module for the classical structure of four-dimensional field theories. Use it to enumerate interactions, construct a Lagrangian, specify a symmetry-breaking background and derive tree-level mass matrices. It runs locally without an AI client.

## First run

From the Physics Research source root, use Python 3.10 or later in a virtual environment. Install the combined package once. Skip installation if you already installed the suite wheel.

```sh
python -m pip install .
python -m model_analysis scope
python -m model_analysis finite 12 3 --tensor 4 4
```

The last command uses the [bundled finite-group catalog](../physics_core/data/PROVENANCE.md). The pair `12 3` selects A₄. Representation 4 is the triplet. Its tensor square contains each of the three singlets once and the triplet twice. No UVBuilder or GAP installation is needed.

The following examples use files relative to the source root. The wheel also includes the inputs under `model_analysis/examples`. To locate them after installation, run `python -c "from importlib.resources import files; print(files('model_analysis') / 'examples')"` and substitute the resulting path in each command.

```sh
python -m model_analysis analyze --model model_analysis/examples/a4_triplet.json --output-dir runs
python -m model_analysis lagrangian --model model_analysis/examples/sm_fields.json --output-dir runs
python -m model_analysis spectrum --model model_analysis/examples/spectrum_z2_fields.json --breaking model_analysis/examples/spectrum_z2_vev.json --spectrum-config model_analysis/examples/spectrum_z2_point.json --output-dir runs
```

These are three independent models. The first command writes a field table and invariant counts to HTML and JSON. The second constructs the Standard Model Lagrangian. The third uses a specified background and parameter point. Check the paths printed by each command and inspect the full JSON for coverage, conditions and diagnostics.

## Choose an analysis

Use `python -m model_analysis COMMAND --help` for inputs and options. Each guide links to a detailed Chinese reference.

| Commands | Question | Guides |
| --- | --- | --- |
| `group`, `finite`, `tensors` | How do representations decompose? Which invariant tensors obey the exchange constraints? | [Contractions](../physics_core/CONTRACTIONS.md) |
| `analyze`, `lagrangian`, `break`, `spectrum` | Which interactions are allowed? Which generators survive the background? What are the tadpoles, masses and mixing matrices? | [Spectrum](SPECTRUM.md) |
| `chains` | Can an embedding and VEV sequence connect the UV and IR field content? | [Breaking chains](CHAINS.md) |
| `symmetries`, `anomalies`, `flavour` | Which rephasings or flavour rotations survive? Which anomaly checks pass? | [Selection rules](SYMMETRIES.md) · [Flavour](FLAVOUR.md) |
| `parameter-count`, `spurions`, `protection` | How many parameters remain after basis changes? Which relations or minimum spurion powers follow from symmetry? | [Counting](PARAMETER_COUNT.md) · [Spurions](SPURIONS.md) · [Protection](PROTECTION.md) |
| `strata`, `multistrata` | Where does the dimension of the continuous symmetry change? | [One parameter](STRATA.md) · [Several parameters](MULTISTRATA.md) |
| `cp`, `equivalence`, `search-cp`, `search-equivalence` | Does a specified transformation work, or can a bounded search find one? | [CP](CP.md) · [Equivalence](EQUIVALENCE.md) · [Search](BASIS_SEARCH.md) |
| `classify-cp`, `vacuum-stability`, `inert-vacuum`, `component-vacuum` | Which backgrounds, symmetries and stability claims can the tree-level potential support? | [CP classification](CP_CLASSIFICATION.md) · [Stability](VACUUM_STABILITY.md) · [Two doublets](INERT_VACUUM.md) · [Components](COMPONENT_VACUUM.md) · [Example](ST_POINT.md) |
| `export-rge` | How can the classical action be passed to an RGE calculation? | [Component export](EXPORT_RGE.md) |

## Python session

```python
from physics_core import Model
from model_analysis import AnalysisSession
from model_analysis.symmetries import analyze_symmetries

model = Model({"include_sm": True, "fields": []})
session = AnalysisSession(model)
lagrangian = session.lagrangian()
classical = analyze_symmetries(model, quantum="off")
assert lagrangian["model_id"] == classical["model_id"]
print(classical["status"])
```

A session can reuse completed Lagrangian and symmetry-breaking results for the same model. Use `session.cache_info()` to inspect reuse. Pass `quantum="off"` for purely classical selection rules. The default `auto` requests anomaly checks when a compatible [Quantum Analysis](../quantum_analysis/README.md) is available. Choose `required` to make that dependency mandatory.

## Interpretation and limits

- Use Dynkin labels for Lie factors, exact rational strings for fractional charges and one-based representation labels for finite groups. The prefix `~` denotes Hermitian conjugation.
- The default enumeration covers derivative-free operators through mass dimension four. A symmetry-allowed coefficient may vanish. A partial result leaves unresolved cases.
- A candidate background need not solve the stationarity equations. Local curvature alone cannot certify a global minimum. A bounded search may miss a valid embedding or transformation.
- The classical module omits scattering amplitudes, decay rates, experimental fits and automatic matching of Wilson coefficients. Use [Physics RGE](../physics_rge/README.md) for the separate one-loop evolution step.
