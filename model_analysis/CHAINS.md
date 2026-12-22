# Symmetry-breaking chains between UV and IR models

[Model Analysis](README.md) · [Detailed reference in Chinese](CHAINS.zh-CN.md)

The `chains` command compares two independently defined field tables. It restricts the UV representations to a proposed IR subgroup, checks the field content and searches for scalar vacuum expectation values (VEVs) with the required stabilizer.

## Run two independent examples

From the source root with Physics Research installed, run

```sh
python -m model_analysis chains --uv-model model_analysis/examples/a4_triplet.json --ir-model model_analysis/examples/chain_a4_ir.json --output-dir runs
python -m model_analysis chains --uv-model model_analysis/examples/chain_su5_uv.json --ir-model model_analysis/examples/chain_su5_ir.json --chain-config model_analysis/examples/chain_su5_config.json --output-dir runs
```

The first example breaks A₄ to Z₃. The real triplet decomposes into a neutral real scalar and a charged complex scalar, retaining three real degrees of freedom. The second example supplies a Standard Model embedding in SU(5) and asks the solver to find a VEV direction.

Each run writes `chains.md` and `chains.json`. The Markdown summarizes the branches, exact VEVs, stabilizers and candidate paths. Read the JSON for the full search coverage, including entries omitted from the display.

## Supply your own models

Use compatible spacetime and Lorentz conventions in both tables. Names may differ. The comparison includes statistics, internal representations, chirality, canonical dimension and flavour multiplicity. A complex scalar contributes both its representation and its conjugate in the complexification of its real degrees of freedom.

| Optional configuration key | Purpose |
| --- | --- |
| `embedding` | Specify continuous factor embeddings in the UV root and Cartan conventions. See the [SU(5) input](examples/chain_su5_config.json). |
| `finite_embedding` | Supply `element_images` in the catalog element order. The solver verifies multiplication and injectivity. |
| `vev_fields` or `vevs` | Restrict eligible scalar fields or provide exact nonzero component directions. The actual stabilizer is checked. |
| `integrated_out` | List assumed omissions in IR representations, using the IR field format. |
| `dynamics` | Check stationary points and local curvature with shared UV parameters using the [spectrum conventions](SPECTRUM.md). |

The automatic embedding and VEV searches are bounded. A successful endpoint establishes a kinematic connection within the reported scope. The graph explores subsets of that solution's VEVs. A failed search leaves other embeddings or directions open.

An explicit omission in `integrated_out` is a modelling assumption. Matter branching alone neither demonstrates a mass hierarchy nor computes Wilson coefficients. A chain does not certify the global topology of the groups, a sequence of physical minima or a thermal history.
