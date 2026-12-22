# Quantum Analysis 0.7.0

[简体中文](README.zh-CN.md)

Quantum Analysis checks four-dimensional chiral spectra for gauge and global anomalies. It also tests discrete symmetries, compares specified UV and IR spectra, evaluates fixed-order RG evidence and studies zero-temperature one-loop potentials. You can run this Python calculation module directly without an AI client, a skill or an API key.

## First calculation

Use Python 3.10 or later. Install the suite once in your virtual environment from the source root. If the wheel is already installed, skip the installation step. Example paths below are relative to the source root.

```sh
python -m pip install .
python -m quantum_analysis --backend python scope
python -m quantum_analysis --backend python anomalies --model quantum_analysis/examples/sm_fields.json --output-dir runs
python -m quantum_analysis --backend python anomalies --model quantum_analysis/examples/witten_doublet.json --output-dir runs
```

The Standard Model example gives zero for all seven tested channels. The single left-handed SU(2) doublet has Witten parity 1 and fails the consistency check. Both commands can exit successfully because each calculation reached a verdict.

The installed command `quantum-analysis` is equivalent to `python -m quantum_analysis`. The default backend is `auto`. Place `--backend python` before the subcommand to run without a C compiler.

## Read a report

Each analysis creates a new directory. The JSON printed to the terminal contains `report_json` and, where supported, `report_markdown`. The English Markdown summary lists the findings. The full JSON preserves the inputs, channel coefficients, field contributions and diagnostics.

For a gauge or single-current check, `passed` means every tested coefficient vanishes. A `failed` result means at least one is nonzero. A `partial` result means coverage is incomplete and no tested coefficient has yet failed. Inspect `complete` and `diagnostics` in every case. A failed test can still have gaps. Exact rational coefficients are strings and unresolved values are `null`.

## Global currents

```sh
python -m quantum_analysis currents --model quantum_analysis/examples/sm_fields.json --current-config quantum_analysis/examples/sm_lepton.json
python -m quantum_analysis currents --model quantum_analysis/examples/sm_fields.json --current-config quantum_analysis/examples/sm_currents.json
```

The first example uses lepton number with `{"charges":{"L":1,"ec":-1}}`. The mixed weak, hypercharge and gravitational coefficients are $3/2$, $-3/2$ and $3$. A nonzero mixed anomaly of a global current does not by itself invalidate the gauge theory.

The second example searches the rational span of baryon and lepton number for a current that charges the target $(u^c d^c d^c)^2$. It selects $-3B+3L$, giving target charge 6 and mixed gravitational coefficient 9. The gauge coefficients vanish. The search can therefore finish with `status=complete`, `selected.kind=gauge_only` and `selected.status=failed`.

| `selected.kind` | Interpretation |
| --- | --- |
| `all_tested` | All tested mixed gauge and gravitational coefficients vanish. |
| `gauge_only` | The mixed gauge coefficients vanish and the mixed gravitational term is nonzero. |
| `charged_only` | The target carries charge and a mixed gauge term is nonzero. |
| `partial` | Further checks are needed to assess the selected direction. |

A completed search with `selected=null` means the target is neutral throughout the supplied span. The target constrains charges only. It does not establish a gauge-invariant operator, an allowed contraction or a nonzero Lagrangian term.

## Discrete symmetries

| Command | Question | Required inputs |
| --- | --- | --- |
| `discrete` | Do the specified cyclic anomaly residues vanish? | An independent cyclic factor on an ordinary spin manifold |
| `joint` | Do cyclic restrictions of a product reveal a mixed anomaly? | At least two explicit cyclic factors |
| `twisted` | Do the twisted spin indices vanish? | A cyclic factor whose order-two element is fermion parity |
| `match` | Do restricted UV and IR phases agree? | Two field tables and the residual subgroup embedding |

```sh
python -m quantum_analysis discrete --model quantum_analysis/examples/spin_z3_triplet.json --factor Z3
python -m quantum_analysis joint --model quantum_analysis/examples/joint_z3.json --factors A B
python -m quantum_analysis twisted --model quantum_analysis/examples/twisted_z4.json --factor R
python -m quantum_analysis match --model quantum_analysis/examples/match_uv.json --ir-model quantum_analysis/examples/match_ir.json --embedding quantum_analysis/examples/match_embedding.json
```

For the three charge-one singlets in the first example, the cubic numerator is 60 and the residue is 6 modulo 18. The mixed gravitational residue vanishes. The following Python snippet prints the two residues and the corresponding phases in turns.

```python
from physics_core import Model
from quantum_analysis import analyze_discrete

model = Model.from_file("quantum_analysis/examples/spin_z3_triplet.json")
result = analyze_discrete(model, "Z3")
for row in result["checks"]:
    print(row["kind"], row["numerator"], row["modulus"], row["value"], row["phase_turns"])
```

### Independent cyclic factors

Choose an explicit cyclic factor of order $n$ on an ordinary spin manifold. For a gauge factor, a nonzero residue signals a failed consistency check for the supplied fermions. For a global factor, the same result can obstruct gauging the symmetry. Run the continuous gauge checks separately.

Let $s$ be the charge reduced to $0,\ldots,n-1$, $d$ the number of flavors multiplied by all internal representation dimensions and $Q_a$ the U(1) charge in units of the declared flux quantum. Specify the field table's charge unit if the spectrum omits the smallest allowed charge. Otherwise Physics Core uses the rational greatest common divisor of listed charges, or 1 when all vanish.

| Channel | Numerator for one left-handed multiplet | Modulus | Background |
| --- | --- | --- | --- |
| Zn_cubic | $(n+1)(n+2)d s^3$ | $6n$ | Pure cyclic index |
| gravity2_Zn | $2ds$ | $n$ | Mixed gravitational index |
| G2_Zn | $2T_G(R)(d/\dim R_G)s$ | $n$ | Unit instanton on $S^1\times S^4$ |
| U1_U1_Zn | $dQ_aQ_bs$ | $n$ | Flux on $S^1\times S^2\times S^2$, including $a=b$ |
| U1_Zn2 | $dQ_as(n-s)$ | $2n$ | Flux on $L^3(n;1,1)\times S^2$ |

Subtract right-handed contributions, sum and reduce modulo the listed integer. Dividing the nonnegative residue by the modulus gives the phase in turns. The first two rows follow [Hsieh, Eqs. 2.31–2.32](https://arxiv.org/abs/1808.02881). The mixed tests use the lens space and product formulae of [García-Etxebarria and Montero, Eqs. 4.2, 4.5 and 4.19](https://arxiv.org/abs/1808.00009). These are necessary tests. Passing them leaves open other bundles, global quotients and topological backgrounds.

### Products, twisted spin structures and matching

For a product of cyclic factors, the joint analysis restricts the representation to each nontrivial cyclic subgroup once. A generator $g=(k_i)$ has order $d$ and induces charge $s_g$ given by

$$
d=\operatorname{lcm}_i\frac{n_i}{\gcd(n_i,k_i)},\qquad
s_g=\sum_i\frac{d k_i}{n_i}s_i\bmod d.
$$

In the $\mathbb Z_3\times\mathbb Z_3$ example both coordinate subgroups pass. The diagonal generator $(1,1)$ gives cubic phase $2/3$ and is the only failure among the four subgroups. This procedure leaves noncyclic backgrounds untested. See [Davighi et al.](https://arxiv.org/abs/2207.10700) for restrictions to subgroups.

Use the twisted test only if the order-two element of $\mathbb Z_{2m}$ represents fermion parity. The program requires odd fermion charges and even boson charges. Write $\Delta s_j$ for the sum of $j$th powers of charges over left-handed fermions minus the corresponding sum for right-handed fermions, including multiplicities. Both indices in [Hsieh, Eqs. 2.49–2.50](https://arxiv.org/abs/1808.02881) must vanish.

$$
\frac{(2m^2+m+1)\Delta s_3-(m+3)\Delta s_1}{48m}
\pmod 1,\qquad
\frac{m\Delta s_3+\Delta s_1}{2m}\pmod 1.
$$

The single charge-one Weyl field in the $\mathbb Z_4$ example gives phases $1/16$ and $3/4$ in turns.

For matching, the example embeds the IR $\mathbb Z_3$ generator as element 2 of the UV $\mathbb Z_6$. Keep this orientation fixed when comparing phases. The program compares the restricted UV phase with the IR phase modulo 1. The two phases can match at nonzero values. Matching neither derives the IR spectrum nor establishes a symmetry-breaking vacuum. Additional massless particles, Wess–Zumino terms or topological sectors can change the result.

## RG checks and one-loop potentials

| Command | Purpose | Guide |
| --- | --- | --- |
| `rg-stability` | Test parameter relations against a supplied polynomial flow using Physics RGE | [RG stability](RG_STABILITY.md) |
| `evidence` | Compare separate gauge, global, discrete, classical and fixed-order RG findings | [Evidence](EVIDENCE.md) |
| `coleman-weinberg` | Compare a supplied spectrum or specified neutral Ma backgrounds at a fixed scale | [One-loop potential](COLEMAN_WEINBERG.md) |
| `radiative-vacuum` | Minimize a zero-temperature one-loop potential for a canonical action at fixed scale | [Radiative vacuum](RADIATIVE_VACUUM.md) |

```sh
python -m quantum_analysis rg-stability --config quantum_analysis/examples/rg_ma_lambda5.json
python -m quantum_analysis evidence --model quantum_analysis/examples/sm_fields.json --config quantum_analysis/examples/evidence_sm.json
python -m quantum_analysis coleman-weinberg --config quantum_analysis/examples/cw_ma.json
```

A negative scalar mass squared can make the one-loop logarithm complex. Check signed masses before comparing energies. Fixed-order RG invariance alone cannot establish radiative protection to all orders.

## Model handoff and conventions

For supported commands, replace `--model` with `--report` to load an upstream report's `structured_input`. The loader verifies `model_id`. The original field table may still describe the UV model after a breaking analysis. Supply a separate broken-phase field table for IR tests. Use `--allow-unverified-report` only for older reports without a model ID. It cannot override a mismatched ID.

Left-handed Weyl fields contribute positively and right-handed ones negatively. Counts include flavor multiplicities and spectator representation dimensions. Long roots have squared length 2. The SU(N) fundamental has quadratic index 1/2 and cubic index 1 for $N\ge3$. U(1) charges follow the supplied normalization. These checks exclude additional cancellation sectors, general scattering amplitudes and automatic Wilson coefficient matching.
