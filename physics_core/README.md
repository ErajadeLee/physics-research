# Physics Core

[简体中文](README.zh-CN.md)

Physics Core supplies the mathematical routines and common model records used by Model Analysis, Quantum Analysis and Physics RGE. It is a Python calculation module. Run it from a terminal or import it directly. The basic field-table, group and integer routines use the Python 3.10+ standard library with optional C99 acceleration. They can run independently of the other modules and Wolfram. The combined suite installs additional dependencies for symbolic and numerical work.

## Quick start

In an active Python environment, install the suite from the repository root with `python -m pip install .`. If you installed the wheel, run the following commands from any working directory. From the source root you can also run the basic commands directly.

```sh
python -m physics_core scope
python -m physics_core --backend python group A 2 --labels 1 1
python -m physics_core backend
```

`A 2` specifies the Lie algebra family and rank. The Dynkin labels `[1,1]` select the eight-dimensional adjoint of SU(3). For a local field table, run `python -m physics_core model --model fields.json` to inspect the normalized model and identifiers.

## Choose a mathematical task

| Question | Interface | Guide |
| --- | --- | --- |
| How can I reduce polynomial relations, identify rank conditions or compare Hermitian matrix families? | `relations`, `rank_strata`, `unitary_intertwiner` | [Exact algebra](ALGEBRA.md) |
| How do I contract explicit sparse tensors? | `contract`, `canonicalize_indices` | [Tensor contractions](CONTRACTIONS.md) |
| Is a polynomial ideal closed under a specified flow? | `differential`, `directional_derivative` | [Directional derivatives](DIFFERENTIAL.md) |
| What is the minimum degree satisfying integer constraints? | `minimum-degree`, `minimum_degree` | [Integer constraints](INTEGER_MINIMUM.md) |
| Can I enumerate real solutions or minimize on a nonnegative orthant? | `real-solve`, `orthant_quadratic` | [Real algebra](REAL_ALGEBRA.md) |
| How can I search a finite box or certify a quadratic lower bound? | `minimize_box`, `quadratic-box` | [Box minimization](MINIMIZE.md) |
| What are the derivatives, gauge tangents and classical masses at a scalar background? | `BackgroundAction`, `background_spectrum` | [Background spectra](BACKGROUND.md) |

The command `indices` calculates quadratic Dynkin indices and Casimirs. The `component_action` module validates identifiers of exported component actions. For rational comparisons of two-variable potentials on a nonnegative orthant, `minimize_orthant2` retains degeneracy and unboundedness diagnostics.

Try these examples from the source root. The algebraic tasks use SymPy 1.13 or 1.14, except where the guide specifies a standard-library path. Box minimization uses NumPy. Background spectra require NumPy and SymPy.

```sh
python -m physics_core orthant2 --config physics_core/examples/orthant2.json
python -m physics_core minimum-degree --config physics_core/examples/minimum_degree.json
python -m physics_core differential --config physics_core/examples/differential.json
python -m physics_core relations --config physics_core/examples/relations.json
```

## Reuse one model in several calculations

```python
from physics_core import Model, LieGroup, validate_monomial
m = Model({"include_sm": True, "fields": []})
assert LieGroup("A", 2).dimension([1, 1]) == 8
assert Model.from_report(m.to_report()).model_id == m.model_id
table = m.to_document()
print(validate_monomial(table, ["ec", "~Phi", "L"])["invariant_count"])
```

- `Model.from_file(path)` reads a UTF-8 schema 2 document with explicit group factors or a legacy Standard Model extension. It rejects duplicate JSON keys. `Model.from_document(m)` reuses a validated object.
- `to_document()` and `source_document()` return independent copies. `source_model_sha256` uses compact, sorted source JSON for compatibility with earlier reports. `model_id` includes the versioned normalized model and digests of any custom finite-group files. A legacy document and the equivalent normalized table can share an ID.
- Field order, names, metadata, external paths and representation conventions can affect the ID. Equal IDs establish identical model inputs. Physical equivalence across different bases needs a separate test. Record parameter points, vacuum choices, budgets and task settings separately.
- `Model.from_report(report)` checks `structured_input` against `model_id` and reconstructs that input. To examine the broken theory, supply its infrared field table. Mass eigenvalues alone do not specify chiral representations.

### Finite groups

`kind="finite"` uses the [bundled UVBuilder 0.23.0 catalog](data/PROVENANCE.md) by default. Inspect the A₄ representation dimensions directly.

```python
from physics_core import finite_group
assert finite_group(12, 3).dimensions == (1, 1, 1, 3)
```

A nonempty `PHYSICS_FINITE_GROUPS` selects a copy with the same SHA-256 digest. An invalid path or digest raises an error. A local model's explicit `data_file` takes precedence and can name a custom catalog. Relative paths resolve against the process's working directory. If the file changes, reconstruct the model before continuing. When moving the model, preserve the file and path conventions.

## Shared numerical and algebraic interfaces

The shared implementations include `LieGroup`, `FiniteGroup`, `Cyclotomic`, `rational`, `factor_representation`, `invariant_tensors`, `enumerate_interactions` and `smith_kernel`. Low-level field-table functions accept `m.to_document()`. Higher-level analyses can take `m` directly. Account for Lorentz indices, exchange symmetry, flavor and conjugation conventions when interpreting invariant multiplicities.

Use `native.configure("auto")` to try C99 acceleration and fall back to exact Python when compilation is unavailable. `native.configure("python")` forces Python. `native.configure("native")` requires a loadable native library. Acceleration covers selected routines such as root systems and Weyl dimensions. Inspect the active backend and call counts with `native.backend_status(load=True)`. To select a compiler, set `PHYSICS_CORE_CC`. The older `MODEL_ANALYSIS_CC` setting also works. Choose the process-wide backend before starting work.

If a task exceeds its budget, inspect `ResourceLimit`, the report status and diagnostics. An incomplete anomaly, contraction or spectrum calculation leaves the result unresolved.

## Bases, tensor indices and parameters

```python
from physics_core import Basis, Model, ParameterPoint, rename_fields
m = Model({"include_sm": True, "fields": []})
b = Basis(m)
q = b.tensor_index("Q")
assert q.shape == (3, 2, 1, 3, 2, 1)
assert b.tensor_index("~Q").shape == (3, 1, 2, 3, 2, 1)
assert q.unflatten(q.flatten([2, 1, 0, 2, 1, 0])) == (2, 1, 0, 2, 1, 0)
point = ParameterPoint(b, {"unspecified": "independent"})
assert ParameterPoint.from_report(point.to_report()).point_id == point.point_id
other = rename_fields(m, {"Q": "Qnew"})
```

The `basis` command takes `--model`. The `point` command also takes `--config`. `Basis` groups fields by representation and reality condition. `order` gives the global flavor order and `blocks` lists each block's members. Left and right Lorentz axes follow the flavor axis, with internal factors in their original order. Components start at zero and the last axis varies fastest. `~X` conjugates a field and swaps its Lorentz axes. For real representations, also respect the compiler's reality matrix.

`ParameterPoint` represents a point or parameter family. `point_id` binds the basis to `parameters`, `matrices`, `real_symbols` and `unspecified`. `background_id` also binds `vevs` and is null when no background is supplied. Input rotations are recorded separately. The full configuration has its own digest. The input values `1` and `"1"` can have different IDs. This layer checks structure and shape. Specific tasks check action constraints, Hermiticity, VEV reality conditions and operator names.

The optional transformation `u = b.transform(rotations)` requires SymPy 1.13 or 1.14. With old fields equal to $U$ times new fields, `u.vector(v)` gives $U^\dagger v$. Use `u.bilinear(M)` for $U^\dagger M U$ and `u.bilinear(M, conjugated=False)` for $U^T M U$. Use `u.inverse()` and `u.then(v)` for inversion and ordered composition. Matrices use the full flavor order. Real-field blocks must be real orthogonal. Inputs accept integers, fractional strings, `I` and exact radicals.

Use `relation_record`, `validate_relation_id` and `attach_relations` to exchange a model, parameter family, ordered real variables and vanishing relations across processes. The records preserve equation and variable order and are checked against the original inputs.

## Phases and cyclic embeddings

`solve_phase_equations(rows, turns, dimension)` solves $D\theta=q\bmod 1$ for an integer matrix $D$, with phases measured in turns. Integer and fractional inputs give one exact solution or `None` if inconsistent. The solver can raise a resource exception. The equations constrain only phases.

`cyclic_order` computes the order of an element, `cyclic_subgroups` enumerates cyclic subgroups and `restrict_cyclic` restricts integer characters. All use the input factor ordering. `CyclicEmbedding.from_document(uv, ir, mapping)` verifies injectivity and binds both model IDs. The mapping may be a two-key object, an existing instance or a full JSON record from `to_report()`.

```json
{"ir_factor":"H","uv_generator":{"A":2}}
```

For an order-six factor $A$ and an order-three factor $H$, the example sends the generator of $H$ to the square of the generator of $A$. Unlisted UV cyclic coordinates are zero. `charge(reps)` returns the restricted integer charge. `to_document()` returns just the two keys. Prefer `to_report()` across tasks because it adds model IDs, orders, format version and embedding ID. The record checks data consistency. It neither authenticates the source nor establishes vacuum realization or anomaly cancellation.
