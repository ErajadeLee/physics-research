# Minimizing the one-loop potential at fixed scale

[简体中文](RADIATIVE_VACUUM.zh-CN.md) · [Module guide](README.md)

The function `radiative_vacuum` searches for local minima of $V_0+\operatorname{Re}V_1$ from one or more starting backgrounds. It recomputes scalar, vector and Weyl spectra at every point. All fluctuation modes enter the potential. Stationarity and one-loop curvature checks cover only the coordinates allowed to vary.

## Run the example

Use Physics Core, NumPy and SymPy with a complete `export-rge` action. The following example uses Model Analysis to build the action for an illustrative singlet–triplet model in GeV.

~~~python
import json
from importlib.resources import files
from model_analysis import AnalysisSession
from quantum_analysis.radiative_vacuum import radiative_vacuum

def example(stem):
    file = files("model_analysis").joinpath("examples", stem + ".json")
    return json.loads(file.read_text("utf-8"))

config = example("st_vacuum")
model = AnalysisSession(example("st_symmetry_fields"))
action = model.export_rge(config.pop("binding"))
config.pop("parity")  # Model Analysis handles discrete symmetry separately
for mu in (90, 180):
    report = radiative_vacuum(action, dict(config, scale=mu, tol=1e-9))
    print(mu, report["status"], report["diagnostics"])
    for candidate in report["candidates"]:
        print(candidate["background"], candidate["tachyonic"],
              candidate["curvature_eigenvalues"], candidate["stable"])
~~~

For saved inputs, run `python -m quantum_analysis radiative-vacuum --action action.json --config config.json`. Supply the exported action and the numerical configuration separately.

| Input | Meaning |
| --- | --- |
| `parameters` | One real value per entry in the action's `real_symbols` |
| `gauge` | Couplings by factor ID, such as `weak`, `Y` and `color`. Use an empty object for an ungauged theory. |
| `starts` | 1 to 128 vectors in the order of `components.fields` |
| `bounds` | One finite closed interval per coordinate. Equal endpoints freeze a coordinate while retaining its fluctuations. |
| `scale` | Positive renormalization scale $\mu$ |
| `field_scale` | Optional numerical scale $s$. The default is the largest absolute free starting coordinate or one tenth of a free interval width, whichever is larger. |
| `tol`, `max_iter` | Optional tolerance on the dimensionless projected gradient infinity norm and iteration cap per start. Defaults are $10^{-7}$ and 400. |

Leave at least one coordinate free. Use consistent units. A starting point need not already be a tree-level vacuum.

## Diagnostics

The calculation uses the [zero-temperature Coleman–Weinberg formula](COLEMAN_WEINBERG.md) with Landau gauge and the principal complex logarithm. Signed multiplicities are +1 per real scalar, −2 per Weyl mode and +3 per massive vector. The report keeps the signed tree scalar curvatures and the imaginary contribution.

Each projected BFGS search uses $q=\phi/s$ and $\Delta\operatorname{Re}V/s^4$. If a free coordinate reaches a boundary, repeat with wider bounds. For interior stationary points the solver compares central-difference Hessians using $4\times10^{-4}\max(1,|q_i|)$ and half that step. The spectral norm of their difference is a numerical cross-check only.

- `starts` and `candidates` store the spectra and energies. Match each candidate to its start with `start_index`. A real energy shift involving a negative mode serves only as a diagnostic.
- `stationary` requires an interior point. `curvature_eigenvalues` and `curvature_mesh_difference` have dimensions of mass squared. They provide no direct pole masses.
- `real_part_minimum` requires the smallest curvature to exceed both the mesh difference and $10^{-8}s^2$. The diagnostic `best_real` can still have an imaginary part.
- `stable` additionally excludes negative tree scalar curvatures at the endpoint. The field `best` is empty when no candidate qualifies. Inspect `status`, `diagnostics` and `probes` for failures and negative modes.

## Scale comparison

At $\mu=90$ GeV, both starts converge near $(h,\eta,\Omega)=(247.80651,0,2.01647)$ GeV on the real neutral slice. At $\mu=180$ GeV the real-part candidate near $(231.65264,0,1.77667)$ GeV has three negative tree scalar curvatures and `best` is empty.

This example varies only the explicit logarithmic scale while keeping input parameters fixed. It performs no RG integration, Goldstone resummation, threshold matching or finite-temperature analysis. Flat directions can fail the strict curvature test. A local minimum on the chosen slice cannot prove full-space stability, global minimality, physical vacuum selection or discrete symmetry breaking.
