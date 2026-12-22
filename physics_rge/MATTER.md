# One-loop equations from a component action

[简体中文](MATTER.zh-CN.md) · [Module guide](README.md)

Use canonically normalized real scalars $q_a$ and left-handed Weyl components in four dimensions, with fixed field content in the unbroken basis and the $\overline{\mathrm{MS}}$ scheme.

$$
\mathcal L\supset -V(q)-\tfrac12\left(\psi^T M(q)\psi+\text{h.c.}\right),\qquad
M(q)=m+\sum_a Y_a q_a .
$$

The symmetric matrix $M$ may be complex. The real potential $V$ has field degree one through four. Tree coefficients must be affine in the real parameters. Split complex couplings into real and imaginary components. A squared mass can serve as a coordinate. The field-independent derivative appears separately in `vacuum_energy_derivative`.

## Direct input

Run `python -m physics_rge matter --config physics_rge/examples/matter_yukawa.json` from the source root. In an ungauged theory the symmetric `weyl_mass` accepts a real expression or a pair of real and imaginary parts for each entry. Omit the mass matrix for no fermions or the potential for zero tree potential.

```json
{
  "fields": ["s"],
  "real_symbols": ["m2", "lam", "y"],
  "potential": "m2*s**2/2 + lam*s**4/24",
  "weyl_mass": [[0, "y*s"], ["y*s", 0]]
}
```

With $D=16\pi^2 d/d\ln\mu$, this example gives $D\lambda=3\lambda^2+8\lambda y^2-48y^4$, $Dy=5y^3$ and $Dm^2=(\lambda+4y^2)m^2$. For a gauged model, pass a complete `export-rge` report via `--action`. In this mode the only optional configuration is `couplings`, a mapping from gauge factor IDs to real variable names.

## Method

Define $H_{ab}=\partial_a\partial_bV$. The real antisymmetric generators $T^A$ enter the columns $Z_A=g_A T^A q$ of $Z$. Write $C_S=\sum_Ag_A^2(T^A)^TT^A$ and use the diagonal sum of $g^2C_2$ for fermions as $C_F$. Define $P=\sum_aY_a^\dagger Y_a$ and $G_{ab}=\operatorname{Re}\operatorname{tr}(Y_a^\dagger Y_b)$. The Landau-gauge potential and Weyl matrix equations are

$$
D V=\tfrac12\operatorname{tr}(H^2)-\operatorname{tr}[(M^\dagger M)^2]
+\tfrac32\operatorname{tr}[(Z^TZ)^2]+\nabla V\cdot(G-3C_S)q .
$$

$$
D M=\tfrac12(P^T M+M P)+2\sum_aY_a M^\dagger Y_a
-3(C_F M+M C_F)+\sum_aY_a(Gq)_a .
$$

The signed multiplicities are $1,-2,3$ for a real scalar, Weyl fermion and massive vector. Rows with zero mass and no Yukawa couplings drop out of the matter matrix only. The gauge equations retain the full charged spectrum.

## Projection onto parameters

1. Collect monomials in the potential and in the real and imaginary parts of the upper triangle of the symmetric mass matrix. Take the union of the tree and one-loop supports.
2. For tree coefficients $c_i$ and loop corrections $b_i$, solve $A Dp=b$ with $A_{ij}=\partial c_i/\partial p_j$. A rank deficiency can indicate unused or redundant coordinates.
3. Check residuals in every row. `projection.unmatched` counts all mismatches. `residuals` lists up to 32. A `V` entry gives field powers. An `M.Re` or `M.Im` entry also identifies the compressed Weyl row and column, starting from zero.
4. Only a closed result yields `flow` and `system_id`. For instance, $M=m+ys$ with $V=0$ can generate four missing scalar directions of degrees one to four. The engine withholds evolution in this case. Resource limits also produce `partial`.

## Ma example

```powershell
$m = "model_analysis/examples/ma_symmetry_fields.json"
$a = python -m model_analysis export-rge --model $m --config model_analysis/examples/rg_ma_one.json | ConvertFrom-Json
$b = python -m physics_rge matter --action $a.report_json | ConvertFrom-Json
python -m physics_rge rg-stability --config physics_rge/examples/zero_lambda5.json --system $b.report_json
python -m physics_rge rg-stability --config physics_rge/examples/zero_lambda4.json --system $b.report_json
```

This PowerShell workflow keeps the full gauge-charged spectrum, two doublet masses and real quartics, the top Yukawa, one $L\eta N$ coupling $y_N$ and its Majorana mass $M_N$. The identical-fermion convention gives $c_{M,1}=M_N/2$. The 13 real coordinates include the following equations.

$$
D\lambda_5=\lambda_5[2(\lambda_1+\lambda_2)+8\lambda_3+12\lambda_4
-3g_Y^2-9g_2^2+6y_t^2+2y_N^2],
\qquad
D\lambda_4|_{\lambda_4=0}=3g_Y^2g_2^2+8\lambda_5^2 .
$$

The derivative $Dm_\eta^2$ also contains $-4 M_N^2y_N^2$. The regression suite compares all 13 equations against independent expressions. Regenerate and verify the equations for any broader flavor structure.

## Complex matrices and limits

Run `python -m physics_rge matter --config physics_rge/examples/complex_yukawa.json` for an ungauged real singlet with potential $\lambda s^4/24$ and six Weyl components. The off-diagonal blocks are $sY$ and $sY^T$. The independent real and imaginary parts of the $3\times3$ entries give 19 real equations including the quartic. With $A=Y^\dagger Y$ the check is

$$
D Y=3YA+2\mathrm{tr}(A)Y,\qquad D\lambda=3\lambda^2+8\lambda\mathrm{tr}(A)-48\mathrm{tr}(A^2).
$$

Limits include 16 real scalar coordinates, 64 matter parameters, 48 Weyl components active in masses or Yukawa couplings and 8000 projection rows. Direct input accepts up to 64 rows. Separate budgets apply to parsing, action compilation and contractions. Use [gauge generation](GAUGE.md) for multiple U(1) factors. The coupled equations exclude broken-phase matching, two-loop corrections and all-orders conclusions.

See [PyR@TE 3](https://arxiv.org/abs/2007.12700), [RGBeta](https://arxiv.org/abs/2101.08265), [Luo, Wang and Xiao](https://arxiv.org/abs/hep-ph/0211440), [Schienbein et al.](https://arxiv.org/abs/1809.06797) and [Merle and Platscher, Appendix A](https://arxiv.org/abs/1507.06314).
