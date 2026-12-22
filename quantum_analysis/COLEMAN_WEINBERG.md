# Zero-temperature Coleman–Weinberg potential

[简体中文](COLEMAN_WEINBERG.zh-CN.md) · [Module guide](README.md)

Evaluate the tree potential and one-loop correction at specified backgrounds and a positive renormalization scale $\mu$. The fixed-background task uses Physics Core and the Python standard library.

## Inputs

Run from the source root. The first command reads a spectrum and the second derives one from Ma model parameters.

```powershell
python -m quantum_analysis coleman-weinberg --config quantum_analysis/examples/cw_spectrum.json
python -m quantum_analysis coleman-weinberg --config quantum_analysis/examples/cw_ma.json
```

```python
from quantum_analysis.effective_potential import analyze_cw

r = analyze_cw({
    "mu": 2,
    "tree": -1,
    "spectrum": [{"name": "S", "kind": "scalar", "m2": 4, "multiplicity": 1}]
})
print(r["points"][0]["loop_real"])
```

Use consistent mass units. The scale, backgrounds and fermion masses have mass dimension one, `m2` has dimension two and `tree` has dimension four. A common additive constant is allowed. Only the explicit-spectrum mode defaults an omitted tree potential to zero. Supply up to 4096 uniquely named groups of eigenvalues with positive integer multiplicities. The engine applies the statistics sign.

## Conventions

Use Landau gauge, $\overline{\mathrm{MS}}$ and $T=0$.

$$
V_1(\phi;\mu)=\frac{1}{64\pi^2}\sum_i n_i m_i^4(\phi)
\left[\ln\frac{m_i^2(\phi)+i0}{\mu^2}-c_i\right].
$$

| Kind | Signed multiplicity $n_i$ | $c_i$ |
| --- | --- | --- |
| Scalar | 1 per real scalar, 2 per complex scalar | $3/2$ |
| Fermion | −2 per Majorana fermion, −12 for a colored Dirac top quark | $3/2$ |
| Vector | 3 per massive vector, 6 for the charged W pair | $5/6$ |

Massless terms use the limit $x^2\ln x\to0$. Negative scalar curvature gives a complex logarithm on the principal branch. Inspect signed `m2`, `loop_real`, `loop_imag` and `tachyonic`. The report returns `partial` and withholds affected energy comparisons. Tiny negative values remain visible. Check rounding errors near Goldstone modes. Large hierarchies or almost degenerate energies can exceed double precision.

## Neutral Ma backgrounds

The parameters in `cw_ma.json` follow the conventions in `rg_ma_one.json`. Supply real values for `m1sq`, `m2sq`, `lambda1` through `lambda5`, `g_Y`, `g_weak`, `g_color`, `yt`, `yN` and `MN`. The `backgrounds` list accepts at most 256 points.

$$
H^0=h/\sqrt2,\qquad \eta^0=(e_R+i e_I)/\sqrt2 .
$$

The entries `h`, `eta` and optional `eta_im` specify $h,e_R,e_I$. For nonzero $\lambda_5$, the two inert components cannot both be nonzero. Rephasing the imaginary axis reverses the sign of $\lambda_5$. Define $e=\sqrt{e_R^2+e_I^2}$, denote the rephased parameter by $\lambda'_5$, and use $L=\lambda_3+\lambda_4+\lambda'_5$, $S=\lambda_3+\lambda_4-\lambda'_5$.

$$
V_0=\frac{m_1^2 h^2+m_2^2 e^2}{2}
+\frac{\lambda_1 h^4+\lambda_2 e^4}{8}+\frac{Lh^2e^2}{4}.
$$

The eight real scalar fluctuations fall into three types of two-dimensional block.

$$
\begin{pmatrix}
m_1^2+(f\lambda_1h^2+ke^2)/2 & b h e \\
b h e & m_2^2+(f\lambda_2e^2+kh^2)/2
\end{pmatrix}.
$$

| Block | $f$ | $k$ | $b$ | Multiplicity per eigenvalue |
| --- | --- | --- | --- | --- |
| Radial | 3 | $L$ | $L$ | 1 |
| Phase | 1 | $S$ | $\lambda'_5$ | 1 |
| Charged | 1 | $\lambda_3$ | $(\lambda_4+\lambda'_5)/2$ | 2 |

The spectrum retains Goldstone modes. Vector masses depend on $h^2+e^2$. The photon and gluons remain massless. The top has squared mass $y_t^2 h^2/2$. Two neutral fermionic modes each have two degrees of freedom. This example sets the remaining Yukawa couplings and fermion masses to zero.

## Interpretation and checks

Inspect `points` for spectra and energies. Each `comparison` uses the first background at the same parameters and scale. For $h=2$ and $e_R=\pm0.5$ in `cw_ma.json`, both total potentials are approximately $-0.6026573964$. Equal energies at symmetry-related backgrounds alone cannot establish spontaneous breaking.

A complete real sum at fixed backgrounds leaves the global minimum and parity undecided. The potential depends on gauge choice and scale at finite order. The calculation excludes general charged or complex backgrounds, RG improvement, threshold matching and thermal history. See [Alvarez et al., Eqs. 10–13](https://arxiv.org/abs/2110.04311).

The regression test `test_generated_ma_rg_consistency` compares 13 generated equations with an independently calculated spectrum. Subtract the field-independent value at the origin and write $B_p=16\pi^2dp/d\ln\mu$, $G=(9g_2^2+3g_Y^2)/4$, $\Gamma_h=3y_t^2-G$ and $\Gamma_e=y_N^2-G$. The identity is

$$
\left(\sum_p B_p\partial_p-\Gamma_h h\partial_h-\Gamma_e e\partial_e\right)V_0
=\frac12\sum_i n_i\left[m_i^4(h,e)-m_i^4(0,0)\right].
$$

The test uses five backgrounds and requires an absolute residual below $10^{-10}$. The fourth-power identity remains useful for checking normalization even at a point with negative curvature.
