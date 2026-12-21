# Development and scientific review

This candidate is local. External contributions and distribution are pending the [licensing decision](LICENSING.md). Do not attach private field tables, research records, authorization tokens or third-party catalogs to example cases.

Use a virtual environment with Python 3.10+ and `python -m pip install .` from the root. For an existing offline environment with dependencies installed, run the CLI directly from the checkout. GCC or Clang is required for the native test class. On Windows use a compatible MinGW-w64 compiler. The default runtime falls back to Python if compilation is unavailable.

```sh
python -B -m unittest discover -s tests
python -B benchmarks/check.py
python -B tools/package_physics_skill.py
```

For a change to a physics calculation, record the input convention, reference formula or independent result, tolerances, expected failure mode and which conclusions remain conditional. Add a regression test, including a counterexample where useful. Exercise both Python and native paths for changes to group calculations. Never update expected outputs solely to match a new solver.

For changes to AI behavior, test ordering, missing inputs, unauthorized tasks and controls, and the distinction between proposed and computed results. The [manual prompt rubric](docs/benchmarks.md) is separate from offline transport tests.

Before making a candidate, review the staged file list and run the [release checks](docs/release.md). Use new directories for reports. Do not commit generated studies, builds, dependency trees or machine-specific configuration.
