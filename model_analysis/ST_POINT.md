# A reproducible singlet–triplet benchmark

[简体中文 · Detailed reference](ST_POINT.zh-CN.md) · [Model Analysis](README.md)

The inputs are `examples/st_symmetry_fields.json` and `examples/st_vacuum.json` inside Model Analysis. Dimensionful quantities use powers of GeV. This illustrative model adds a parity-odd Weyl singlet $N$, Weyl triplet $Σ$ and complex doublet $η$, and a parity-even real triplet $Ω$. Only the top Yukawa survives among SM Yukawas. The new singlet and triplet couple to the first lepton generation and $η$. The model also includes the singlet–triplet coupling to $Ω$. Unlisted operator coefficients vanish.

## Background and coordinates

```python
import json
from importlib.resources import files
from model_analysis.export_rge import export_rge
from model_analysis.component_vacuum import component_vacuum
from quantum_analysis.radiative_vacuum import radiative_vacuum

def example(name):
    return json.loads(files("model_analysis").joinpath("examples", name+".json").read_text("utf8"))

point = example("st_vacuum")
action = export_rge(example("st_symmetry_fields"), point["binding"])
cfg = {k: point[k] for k in ("parameters", "gauge", "starts", "bounds")}
tree = component_vacuum(action, dict(cfg, parity=point["parity"]))
loop = radiative_vacuum(action, dict(cfg, scale=point["scale"]))
control = radiative_vacuum(action, dict(cfg, scale=2*point["scale"]))
```

The 11 real scalar coordinates consist of four per complex doublet and the three real triplet components. The two starts in $(h,r,w)$ are $(246,0,2)$ and $(290,50,-4)$. Only real neutral components at zero-based indices 1, 5 and 9 move. The full spectrum includes 11 real scalars, 49 Weyl components and 12 gauge fields, including massless modes. On this slice,

$$
\begin{aligned}
4V={}&2(m_H^2h^2+m_E^2r^2+m_O^2w^2)+\lambda_Hh^4+\lambda_Er^4+\lambda_Ow^4\\
&+(\lambda_3+\lambda_4+\lambda_5)h^2r^2
  +\lambda_{HO}h^2w^2+\lambda_{EO}r^2w^2-a_Hh^2w-a_Er^2w .
\end{aligned}
$$

The trilinears correspond to $c_{V,4}=-\sqrt2 a_H$ and $c_{V,5}=-\sqrt2 a_E$ in this basis. Coefficient numbers depend on this field table.

## Tree-level global bound for this point

Take $h^2=2\Phi^\dagger\Phi$, $r^2=2\eta^\dagger\eta$ and $w=\|\Omega\|$, with nonnegative radii. Cauchy–Schwarz bounds $|2\Phi^\dagger\eta|^2$ by $h^2r^2$. The adjoint vectors of the doublets have lengths $h^2$ and $r^2$. Since both trilinears are positive and $\lambda_4-|\lambda_5|<0$, replacing $\lambda_5$ by $-|\lambda_5|$ gives a lower bound on the full potential. It is attainable at $r=0$.

The odd self-coupling is positive, $\lambda_3+\lambda_4-|\lambda_5|=0.05999$ and $m_E^2+\lambda_{EO}w^2/2-a_Ew/2$ is at least $44060.9375$ GeV². A global minimum therefore requires $r=0$. With $k=\lambda_{HO}$ and $B(w)=m_H^2+kw^2/2-a_Hw/2$, minimizing over $h^2$ gives

$$
F(w)=m_O^2w^2/2+\lambda_Ow^4/4-\min(B,0)^2/(4\lambda_H).
$$

The derivative is continuous across $B=0$. For $B>0$ the second derivative is at least $m_O^2$. For $B<0$ use $(B')^2=2k(B-m_H^2)+a_H^2/4$ to obtain

$$
F''(w)\ge m_O^2-\frac{a_H^2/4-2km_H^2}{2\lambda_H}
>85192\,\mathrm{GeV}^2.
$$

Thus $F$ is strictly convex. At $w=2$ its first derivative vanishes and $h=246$. The global energy is $-117927590.516$ GeV⁴ and parity is preserved. The three gauge zero modes leave nine unbroken continuous generators. The lowest nonzero squared mass is approximately $15585.3012$ GeV². See `tests/test_st_point19.py` in the source tree. The general numerical optimizer still reports a local search.

## Fixed-input one-loop comparison

The example uses zero-temperature Landau gauge and the MS-bar scheme. Only the scale in the logarithms changes. Couplings are held fixed.

| Scale (GeV) | $h$ (GeV) | $r$ (GeV) | $w$ (GeV) | Lowest tree scalar squared mass (GeV²) | Interpretation |
| ---: | ---: | ---: | ---: | ---: | --- |
| 90 | 247.8065 | ≈0 | 2.01647 | +114.80 | Local candidate within the neutral slice |
| 180 | 231.6526 | ≈0 | 1.77667 | −882.73 | Three negative modes, real-part continuation only |

At 180 GeV inspect `best_real` and the imaginary contribution. The `best` field is empty. The separate `curvature_eigenvalues` refer to the real loop potential on the slice. Neither row establishes a full one-loop global minimum, RG evolution, a physical phase transition or a thermal history.
