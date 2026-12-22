# Counting independent real parameters

[Model Analysis](README.md) · [Detailed reference in Chinese](PARAMETER_COUNT.zh-CN.md)

The `parameter-count` command measures the local dimension of a real parameter family after identifying actions related by allowed kinetic basis transformations. A fixed numerical point has no variable parameters. To count a general model, leave the appropriate coefficients independent.

## Standard Model quark example

Run from the source root with Physics Research installed.

```sh
python -m model_analysis parameter-count --model model_analysis/examples/sm_fields.json --count-config model_analysis/examples/count_sm_quarks.json
```

The [configuration](examples/count_sm_quarks.json) selects the quark Yukawa sector and fixes the Higgs basis. Two complex three-by-three matrices give 36 real coordinates. The quark basis group has dimension 27 and the generic stabilizer has dimension 1. The expected `physical_parameters` is $36-27+1=10$.

## Selecting the family

- Select operator sectors using `kinds`, `fields` and `operator_dimensions`. All fields in a selected monomial must belong to the requested set.
- Use `basis_blocks` to identify the kinetic blocks whose basis transformations are allowed. An empty list fixes every basis.
- Use [flavour bindings](FLAVOUR.md) to impose exact affine relations. Terms outside the selected sectors vanish. Unassigned coefficients within them default to independent parameters.

At a generic point, let $A$ contain infinitesimal basis variations and $T$ the tangent vectors of the chosen family in the same component coordinates. The general count is

$$
N_{\rm phys}=\operatorname{rank}[A,T]-\operatorname{rank}A.
$$

This avoids subtracting rotations that move a partially fixed family out of its own parameter space. The simpler dimension subtraction in the quark example applies when the family is closed under basis transformations.

Read `real_parameters`, `orbit_dimension`, `generic_stabilizer_dimension` and `proof` together. If the bounds remain distinct, use `physical_parameters_bounds`. A null count is unresolved. The scope excludes gauge couplings, kinetic coefficients, vacuum energy, topological angles, quantum restrictions on chiral rotations and a breakdown into masses, angles or phases. Compare [strata](STRATA.md) for special points.
