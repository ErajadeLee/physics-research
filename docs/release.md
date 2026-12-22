# Release checklist · 发布检查

Original work uses [Apache-2.0](../LICENSE). The [UVBuilder snapshot terms](../LicenseRef-UVBuilder-Snapshot.txt) grant no additional downstream redistribution rights. The `Private :: Do Not Upload` classifier prevents accidental PyPI uploads. The CI workflow runs checks without publishing artifacts.

## Before distributing

- [ ] Check new contributions against the [licensing guide](../LICENSING.md). Confirm that [CITATION.cff](../CITATION.cff) and both READMEs identify the build version. Check that the source ZIP, wheel and skill ZIP include the license, [NOTICE](../NOTICE), citation and third-party terms.
- [ ] Extract the skill ZIP outside the checkout. On a host with Python 3.10+ and compatible NumPy but no installed SymPy or mpmath, confirm that `doctor` reports both as `bundled` and NumPy as `host`. Run `run real-solve --example real-system` to exercise symbolic computation.
- [ ] Review the [third-party notices](../THIRD_PARTY.md). Verify that each package contains the [UVBuilder 0.23.0 catalog](../physics_core/data/PROVENANCE.md) with the documented SHA-256 digest. Exclude local overrides and review any proposed replacement data separately.
- [ ] Verify the staged file list and Git history contain only intended source files. Keep workstation configuration, build products and research outputs outside the repository.
- [ ] Run the test matrix and [benchmark checks](benchmarks.md) on the intended platforms. Record skips and the versions used. Run the manual AI rubric separately if advertising agent performance.
- [ ] Review a clean installation and replay one report. Have a physicist check the assumptions and interpretation. Validate archive checksums before handing off any build.

## Manual GitHub release

1. In GitHub Desktop review added files as well as modifications. Include the data notice and snapshot, all license files, launchers, pinned build requirements, examples and tests. Use `git status --short` to identify omitted files. Keep local validation results and release assets outside the source repository.
2. Before committing, use `python -B tools/check_release.py --worktree --dist PATH_TO_ARTIFACTS` to compare the candidate with the local checkout, including new files. This read-only preview leaves the index unchanged. After committing, run the same check without `--worktree` in the clean checkout. Verify the committed tree with `git rev-parse "HEAD^{tree}"` against the validation record.
3. After you push, review all four jobs in GitHub Actions. For a release of this build select the verified commit, tag it `v1.1.0rc7` and attach the named skill ZIP, suite wheel, source ZIP, validation notes and `SHA256SUMS`. GitHub’s generated repository archives do not contain the portable skill dependencies.
4. Check the [Releases page](https://github.com/ErajadeLee/physics-research/releases) and download the assets to verify their hashes. Follow the [Codex quickstart](../skills/physics-research/README.md) in a new session. Check the [manual prompt cases](benchmarks.md) before claiming model evaluation results.

## Local build from a clean checkout

After installing dependencies in an active environment, run these commands in the repository root. Use a fresh destination for each candidate. The tests require a C99 compiler. The wheel build may contact the package index to obtain build dependencies. With the [declared build dependencies](../pyproject.toml) already installed, use `--no-build-isolation --no-index` for an offline build.

```sh
python -m pip install --only-binary=:all: --require-hashes --no-deps -r tools/skill-requirements.txt
python -B -m unittest discover -s tests
python -B benchmarks/check.py
python -B tools/package_physics_skill.py
python -m pip wheel --no-deps --wheel-dir dist .
python -B tools/check_release.py
```

`check_release.py` compares the Git index with the working files and checks the wheel and skill ZIP in `dist/`. It also checks `PhysicsResearch-1.1.0rc7-source.zip` if present. To include a source archive before running the check, use `git archive --format=zip --prefix=physics-research/ --output=dist/PhysicsResearch-1.1.0rc7-source.zip HEAD` from a clean committed checkout. To review staged changes, substitute the tree ID printed by `git write-tree` for `HEAD`. The checker verifies wheel metadata, README contents, dependencies, the bundled snapshot, rejects local output trees, path escapes and unexpected archive types, and reports file counts and SHA-256 digests. This check does not determine copyright ownership or replace a manual review.

The skill builder reads the checkout and the two installed pure Python libraries pinned in [skill-requirements.txt](../tools/skill-requirements.txt). For an offline build, add `--no-index --find-links /path/to/wheels` to the first command and supply both original wheels. The builder and release checker verify each library tree against the [reference digests](../tools/skill_vendor.py). Each digest covers sorted relative paths encoded as UTF-8, a zero byte after each path and the raw SHA-256 of that file. Compare against the original PyPI wheels when updating the pins. Retain all library data and license files.

Only the Codex ZIP includes these libraries under `scripts/vendor/`. The combined wheel uses the dependencies in the root requirements file. The source tree contains tests, scripts, documentation and CI. Python and NumPy come from the host in every case.

## 中文核对事项

只有 Codex 技能 ZIP 内置 SymPy 和 mpmath。请在只提供 Python 和 NumPy 的环境中解压自检，核对第三方许可证、符号运算结果和依赖来源。

项目自有内容采用 [Apache-2.0](../LICENSE)。发布前核对新增内容权属、第三方授权及引用版本。检查源码 ZIP、wheel 和技能 ZIP 是否随附许可证、版权声明、引用信息和第三方说明。逐包核对 [UVBuilder 0.23.0 内置目录](../physics_core/data/PROVENANCE.md)的 SHA-256 摘要，排除本地自定义目录。复核 Git 暂存区和历史、跨平台测试结果、科学基准、人工评测与复算记录。自动检查不能替代授权审查及科学审阅。当前保留防止误传 PyPI 的标记，流水线没有上传或发布步骤。
