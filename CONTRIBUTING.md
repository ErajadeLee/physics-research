# Development and scientific review

Submit only work you have the right to contribute. Section 5 of the [Apache License, Version 2.0](LICENSE) applies to contributions intentionally submitted for inclusion in Physics Research. Identify any third-party material and its terms. Do not attach private field tables, research records, authorization tokens or third-party catalogs to example cases.

Use a virtual environment with Python 3.10+ and `python -m pip install .` from the root. For an existing offline environment with dependencies installed, run the CLI directly from the checkout. GCC or Clang is required for the native test class. On Windows use a compatible MinGW-w64 compiler. The default runtime falls back to Python if compilation is unavailable.

The full tests build the Codex ZIP and check the exact upstream library files. Install the [pinned build inputs](tools/skill-requirements.txt) in your development environment first. Users of the finished ZIP can skip this.

```sh
python -m pip install --only-binary=:all: --require-hashes --no-deps -r tools/skill-requirements.txt
python -B -m unittest discover -s tests
python -B benchmarks/check.py
python -B tools/package_physics_skill.py
```

For a change to a physics calculation, record the input convention, reference formula or independent result, tolerances, expected failure mode and which conclusions remain conditional. Add a regression test, including a counterexample where useful. Exercise both Python and native paths for changes to group calculations. Never update expected outputs solely to match a new solver.

For changes to AI behavior, test ordering, missing inputs, unauthorized tasks and controls, and the distinction between proposed and computed results. The [manual prompt rubric](docs/benchmarks.md) is separate from offline transport tests.

Before making a candidate, review the staged file list and run the [release checks](docs/release.md). Use new directories for reports. Do not commit generated studies, builds, dependency trees or machine-specific configuration.
