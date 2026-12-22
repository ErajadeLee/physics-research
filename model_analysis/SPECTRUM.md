# Tadpoles, mass matrices and the mass basis

[简体中文 · Detailed reference](SPECTRUM.zh-CN.md) · [Model Analysis](README.md)

Use `spectrum` to obtain the tree-level stationarity equations, kinetic and mass matrices and the classical action in a canonically normalized mass basis. Start from a field table and breaking configuration or reuse a compatible `break` result. No Wolfram installation is required.

## Run from the source root

```powershell
python -m pip install -r model_analysis/requirements-spectrum.txt
python -m model_analysis spectrum --model model_analysis/examples/spectrum_z2_fields.json --breaking model_analysis/examples/spectrum_z2_vev.json --spectrum-config model_analysis/examples/spectrum_z2_point.json
```

To reuse a previous broken model, substitute its path and your parameter file.

```powershell
python -m model_analysis spectrum --broken-model path/to/broken_model.json --spectrum-config point.json --output-dir results
```

Each run produces `spectrum.json` and `spectrum.tex`. Use the JSON for complete matrices and the factored action. The TeX view marks any omissions made for space. Omitting `--spectrum-config` gives symbolic equations. A block that needs a numerical point leaves its rotation at `requires_parameters`.

## Supply a point

```json
{
  "parameters": {"v": 2, "c_V_2": "1/4"},
  "solve_tadpoles": ["c_V_1"],
  "tolerance": 1e-9
}
```

Use parameter names from the compiled action. Exact rational strings avoid rounding. The arithmetic parser accepts known parameters, `I`, `sqrt`, `conjugate`, `re`, `im`, `sin` and `cos`. The optional `basis` object accepts exact square matrices for scalar, gauge and fermion blocks. The program checks the supplied rotations against the kinetic and mass matrices.

`solve_tadpoles` eliminates selected real potential parameters that enter linearly. Avoid assigning values to the same parameters. All real directions contribute, including fields without a VEV. Check remaining equations, exceptional cases and nonzero denominators. The solver does not enumerate nonlinear VEV branches. Repeat `break` if a VEV amplitude becomes zero.

## Conventions and checks

After imposing reality constraints the complex scalar coordinates use $(s_R+i s_I)/\sqrt{2}$. With kinetic metric $K$, the full potential gradient and Hessian give

$$
t_i=\left.\partial_i V\right|_0=0,\qquad H_{ij}=\left.\partial_i\partial_j V\right|_0,\qquad H R=K R\,\mathrm{diag}(m_i^2).
$$

Gauge masses come from all scalar kinetic terms, including real-field factors and abelian kinetic mixing. Interpret `g_factor` with the reported metric. The Weyl basis uses a symmetric mass matrix with $U^\dagger K U=I$ and $U^T M U=\mathrm{diag}(m_i\ge0)$. Numerical rotations use a generalized eigenproblem for bosons and Takagi factorization for Weyl fields. Inspect reconstruction residuals and degeneracies. The code leaves opposite-charge Weyl combinations in this basis. To reuse an older model with explicit right-handed Weyl fields, regenerate it with the current dotted-index convention.

| Field | What to verify |
| --- | --- |
| `stationarity`, `tadpole_solution` | Original equations, eliminated parameters and residual conditions |
| `scalar`, `gauge`, `fermion` | Coordinate order, kinetic matrices and signed mass information |
| `mass_basis` | Rotations mapping new coordinates to old, masses, method and residuals |
| `goldstones` | Gauge tangent rank and Ward checks at a stationary point |
| `mass_lagrangian` | Ordered products, kinetic terms, derivative mixing and gauge curvature |
| `vacuum_assessment` | Stationarity and local curvature classification |

A completed calculation may still show negative scalar mass squared. Zero curvature can require higher orders. The calculation excludes gauge fixing, ghosts, pole masses, loop corrections, global minimization and tunneling. Missing terms in a partial report remain unknown.

## Reference points

```powershell
python -m model_analysis spectrum --model model_analysis/examples/spectrum_ew_fields.json --breaking model_analysis/examples/spectrum_ew_vev.json --spectrum-config model_analysis/examples/spectrum_ew_point.json
python -m model_analysis spectrum --model model_analysis/examples/a4_triplet.json --breaking model_analysis/examples/a4_z3.json --spectrum-config model_analysis/examples/spectrum_a4_point.json
python -m model_analysis spectrum --model model_analysis/examples/su5_adjoint.json --breaking model_analysis/examples/su5_sm_vev.json --spectrum-config model_analysis/examples/spectrum_su5_point.json --max-components 6000
```

The illustrative electroweak point has scalar squared masses $(0,0,0,2)$ and gauge squared masses $(0,0.5,0.5,0.59)$. The A₄ example yields $(6,6,27)$. The SU(5) stationary point has twelve Goldstone modes and negative scalar curvature.

See [LAPACK on generalized eigenproblems](https://netlib.org/lapack/lug/node54.html) and [Dreiner, Haber and Martin, Appendix D.2](https://arxiv.org/abs/0812.1594).
