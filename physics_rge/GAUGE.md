# One-loop gauge beta functions from a field table

[简体中文](GAUGE.zh-CN.md) · [Module guide](README.md)

Supply gauge factors, representations, reality conditions and flavor multiplicities. This task uses Physics Core and the Python standard library. The optional C99 backend accelerates group calculations. The gauge equations themselves require no SymPy.

## Run the examples

Run from the source root. For an installed wheel, the Python example below reads the packaged data directly.

~~~powershell
python -m physics_rge gauge --model physics_rge/examples/gauge_sm.json
python -m physics_rge gauge --model physics_rge/examples/gauge_ma.json
python -m physics_rge gauge --model physics_rge/examples/gauge_st.json
python -m physics_rge gauge --model physics_rge/examples/gauge_mixing.json
~~~

~~~python
import json
from importlib.resources import files
from physics_rge import generate_gauge

def model(name):
    path = files("physics_rge").joinpath("examples", "gauge_"+name+".json")
    return json.loads(path.read_text(encoding="utf8"))

sm = generate_gauge(model("sm"), {"couplings":{"color":"g3","weak":"g2","Y":"g1"}})
assert sm["coefficients"] == {"color":"-7","weak":"-19/6","Y":"41/6"}
print(sm["flow"])
~~~

The optional `couplings` mapping renames parameters without changing charge normalization. Simple groups and an isolated U(1) default to `g_` followed by the gauge factor ID.

| Model | $b_3$ | $b_2$ | $b_Y$ |
| --- | ---: | ---: | ---: |
| Three-generation SM | $-7$ | $-19/6$ | $41/6$ |
| Ma model with three extra Weyl singlets and a complex doublet | $-7$ | $-3$ | $7$ |
| Singlet–triplet model with one generation of each new fermion | $-7$ | $-4/3$ | $7$ |

Use $D=(4\pi)^2d/d\ln\mu$, $Dg=b g^3$ and $Y_\Phi=1/2$. In the singlet–triplet example, the additional complex scalar doublet, real scalar triplet and Weyl triplet add $1/6$, $1/3$ and $4/3$ to $b_2$, respectively. The engine computes each contribution from the field table.

## Simple factors

In four-dimensional $\overline{\mathrm{MS}}$, all listed fields remain active throughout the interval. Gauge factors imply their gauge bosons. A scalar has canonical dimension 1 and a Weyl fermion has dimension $3/2$. Extra charged vectors, higher spins and unsupported dimensions can leave the result incomplete. See `ignored_neutral_fields` for neutral exceptions.

$$
b_a=-\frac{11}{3}C_2(G_a)+\sum_f w_f\,n_f\,T_a(R_f)
\prod_{b\ne a}\dim R_{f,b}.
$$

For a simple group $G_a$, $w_f$ is $2/3$ for either Weyl chirality, $1/6$ for a real scalar and $1/3$ for a complex scalar. A Dirac field expands into two Weyl fields. The factor $n_f$ counts flavors. The product includes the dimensions of all spectator representations, including global and non-Abelian finite groups. Only continuous gauge factors generate equations.

The longest root has squared length 2. The conventions $C_2(R)=(\lambda,\lambda+2\rho)/2$ and $T(R)=\dim(R)C_2(R)/\dim G$ give $T(\mathbf N)=1/2$ for SU(N). The adjoint Casimir follows from the highest root.

## Multiple U(1) factors

Write the Abelian term in the covariant derivative as $q^{\mathsf T}G A$. The charge vector follows the declared factor order without rescaling by `charge_unit`.

$$
B=\sum_f w_f n_f\left(\prod_b\dim R_{f,b}\right)q_f q_f^{\mathsf T},
\qquad DG=G G^{\mathsf T} B G.
$$

Read `abelian.order`, `abelian.b_matrix` and `abelian.symbols`. For mixing, use the full equations in `beta`. Only factors with an independent cubic equation appear in `coefficients`.

- `abelian_basis="matrix"` evolves all entries of $G$ for up to three U(1) factors. This is the default for that range. Off-diagonal symbols use one-based names such as `g_mix_1_2`. They continue to evolve from zero initial values. There is no continuous rotation to a triangular basis.
- `abelian_basis="inverse_metric"` evolves the independent entries of $H=(GG^{\mathsf T})^{-1}$ via $DH=-2B$. This requires invertible $G$ and positive definite $H$ throughout the physical interval. It discards the orthogonal orientation of the gauge fields. Four or more factors default to this mode. Requesting matrix mode in that case gives `partial`.
- `abelian_symbols` accepts a full square array, symmetric for the inverse metric. Use distinct, nonreserved identifiers for independent coordinates. Omit Abelian entries from `couplings` when using this option.

In the two-factor example a Dirac field has charges $(1,-2)$ and a complex scalar has $(2,1)$. This gives $B_{11}=8/3$, $B_{12}=B_{21}=-2$ and $B_{22}=17/3$. At $G=\operatorname{diag}(2,3)$ the off-diagonal derivatives are $-24$ and $-36$. Thus zero mixing fails to persist under this flow. To reproduce the counterexample, reuse the Python helper above with SymPy installed.

~~~python
from physics_rge import analyze_rg_stability, attach_system

mixed = generate_gauge(model("mixing"))
options = {
    "relations": ["g_mix_1_2", "g_mix_2_1"],
    "witnesses": [{"g_Y":2,"g_X":3,"g_mix_1_2":0,"g_mix_2_1":0}]
}
r = analyze_rg_stability(attach_system(options, mixed))
assert r["status"] == "violated"
assert r["counterexample"]["values"] == ["-24","-36"]
~~~

## Evidence and limits

The full report includes model and configuration identifiers, adjoint Casimirs and per-field terms under `contributions`. The `system_id` associates the flow and coordinates with the model. If no continuous gauge factor exists, contributions are missing or a resource limit intervenes, expect `partial` and `flow=null`. The default `max_entries` is 200000.

These one-loop gauge equations assume a fixed spectrum. They do not establish anomaly cancellation or perturbative control. See [matter couplings](MATTER.md) and [explicit threshold maps](THRESHOLDS.md) for separate calculations.

Formula references include [Luo, Wang and Xiao, Eq. 30](https://arxiv.org/abs/hep-ph/0211440), [Fonseca, Malinský and Staub, Eq. 13](https://arxiv.org/abs/1308.1674) and [PyR@TE 3, Appendix A](https://arxiv.org/abs/2007.12700).
