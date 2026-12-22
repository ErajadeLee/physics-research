# Global tree minima of two inert-model doublets

[简体中文 · Detailed reference](INERT_VACUUM.zh-CN.md) · [Model Analysis](README.md)

Consider two hypercharge $1/2$ doublets, $H$ even and $\eta$ odd under $Z_2$. The solution covers backgrounds of these two doublets only. Any additional scalar that can acquire a VEV requires a separate justification for this restriction.

```python
from model_analysis.inert_vacuum import analyze_inert_vacuum

point = dict(m1sq=-1, m2sq=-0.5, lambda1=2, lambda2=2,
             lambda3=4, lambda4=-0.5, lambda5=-0.5)
result = analyze_inert_vacuum(point)
print(result["phase"], result["parity"], result["minimum"])
# inert preserved -0.25
```

Use a common mass unit and seven real coefficients. Integers, finite decimals and rational strings are accepted. The solver performs exact rational comparisons after decimal round-trip conversion of floats. The optional `tolerance` defaults to $10^{-10}$ and flags near degeneracies.

## Minimize over gauge orbits

Write $x=H^\dagger H$, $y=\eta^\dagger\eta$ and $z=H^\dagger\eta$. The allowed Gram matrices have $x,y\ge0$ and $|z|^2\le xy$. Equal Gram matrices represent the same gauge orbit, as described in [Maniatis et al., Appendix A](https://arxiv.org/abs/hep-ph/0605184).

$$
V=m_1^2x+m_2^2y+\tfrac12\lambda_1x^2+\tfrac12\lambda_2y^2+
\lambda_3xy+\lambda_4|z|^2+\lambda_5\operatorname{Re}(z^2).
$$

Set $d=\lambda_4-|\lambda_5|$. Negative $d$ selects $|z|^2=xy$, positive $d$ selects $z=0$, and zero $d$ permits degenerate orientations. The reduced mixed coupling is $k=\lambda_3+\min(0,d)$. Strict quartic positivity requires $\lambda_1,\lambda_2>0$ and $k>-\sqrt{\lambda_1\lambda_2}$, following [Kannike](https://arxiv.org/abs/1205.3781). Compare the origin, axes and interior stationary points. Flat directions can yield a continuum or an escape ray.

| Example | Minimum | Parity |
| --- | ---: | --- |
| `inert_preserved.json` | −1/4 | Preserved at an inert minimum |
| `inert_mixed.json` | −1/2 | Broken at a neutral mixed minimum |
| `inert_charged.json` | −1/3 | Preserved after gauge compensation, with broken electric charge |
| `inert_degenerate.json` | −1/3 | Undetermined across degenerate orientations |

The symmetry sends $z$ to $-z$, so nonzero $z$ witnesses breaking. Check `phase=inert` as well as `parity`. An odd-only VEV can be compensated by the SU(2) center. Inspect `bounded_from_below`, `minima`, `continuum` and `diagnostics`. A negative input mass squared alone does not determine the phase. A scan in renormalization scale cannot establish thermal history.
