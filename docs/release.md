# Local candidate checklist · 本地发布检查

**Distribution remains on hold pending a license decision.** This checkout is prepared for local review. The CI configuration only tests builds and examples. It has no upload or deployment step.

## Before distributing

- [ ] Confirm authorship and rights for the project sources, examples, tests and documentation. Select a license and update [LICENSING.md](../LICENSING.md), the Python metadata, public documentation and archive contents. The package currently has a private classifier.
- [ ] Review the [third-party notices](../THIRD_PARTY.md). Keep the external catalog out of every artifact unless redistribution rights are confirmed. Review any other data added after this snapshot.
- [ ] Verify the staged file list and Git history contain only intended source files. Keep workstation configuration, build products and research outputs outside the repository.
- [ ] Run the test matrix and [benchmark checks](benchmarks.md) on the intended platforms. Record skips and the versions used. Run the manual AI rubric separately if advertising agent performance.
- [ ] Review a clean installation and replay one report. Have a physicist check the assumptions and interpretation. Validate archive checksums before handing off any build.

## Local build from a clean checkout

After installing dependencies in an active environment, run these commands in the repository root. Use a fresh destination for each candidate. The tests require a C99 compiler. The wheel build may contact the package index to obtain build dependencies. With setuptools and wheel already installed, use `--no-build-isolation --no-index` for an offline build.

```sh
python -B -m unittest discover -s tests
python -B benchmarks/check.py
python -B tools/package_physics_skill.py
python -m pip wheel --no-deps --wheel-dir dist .
python -B tools/check_release.py
```

`check_release.py` reads the Git index, checks staged content against working files and checks the wheel and skill ZIP in `dist/`. It also checks `PhysicsResearch-1.1.0rc1-source.zip` if present. To include a source archive before running the check, use `git archive --format=zip --prefix=physics-research/ --output=dist/PhysicsResearch-1.1.0rc1-source.zip HEAD` from a clean committed checkout. For local review before the first commit, substitute the tree ID printed by `git write-tree` for `HEAD`. The checker rejects local output trees, the known external catalog, path escapes and unexpected archive types. It reports file counts and SHA-256 digests. This check does not determine copyright ownership or replace a manual review.

The skill builder reads the current checkout. Use it from a clean tree. The combined wheel supplies the Python modules and console entry points. The skill ZIP supplies the agent instructions and relative launcher. The source tree contains tests, scripts, documentation and CI. No artifact includes a Python interpreter or third-party runtime distribution.

## 中文核对事项

当前许可证待定，候选版仅供本地检查。公开前需核对自有内容权属和第三方授权，确定许可证，并同步 Python 元数据、说明和发行物。有限群目录默认排除。检查 Git 暂存区和历史、跨平台测试结果、科学基准、人工评测与复算记录。自动检查只能核对文件和摘要，不能替代授权审查及科学审阅。流水线没有上传或发布步骤。
