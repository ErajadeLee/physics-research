# Third-party software and data

The Codex skill ZIP redistributes the pure Python libraries SymPy 1.14.0 and mpmath 1.3.0. They retain their upstream terms and notices. The source tree and the Physics Research wheel rely on separately installed packages. All three use a host Python interpreter and NumPy. Consult the notices of any packages installed in your environment.

| Dependency | Purpose | Upstream terms |
| --- | --- | --- |
| [NumPy](https://numpy.org/) | Linear algebra and numerical spectra | BSD-3-Clause and bundled library notices |
| [SymPy](https://www.sympy.org/) | Symbolic algebra | BSD-3-Clause and third-party notices |
| [mpmath](https://mpmath.org/) | Multiprecision arithmetic | BSD-3-Clause |
| [Setuptools](https://setuptools.pypa.io/) and [wheel](https://wheel.readthedocs.io/) | Local builds | MIT and third-party notices |

## Libraries shipped in the Codex ZIP

The following paths are relative to the extracted `physics-research/` folder. Keep the complete notices with these files when redistributing the skill.

- [SymPy 1.14.0](https://pypi.org/project/sympy/1.14.0/), Copyright (c) 2006-2023 SymPy Development Team. See `scripts/vendor/sympy-1.14.0.dist-info/licenses/LICENSE`, `scripts/vendor/sympy-1.14.0.dist-info/licenses/AUTHORS` and `scripts/vendor/sympy/parsing/latex/LICENSE.txt`.
- [mpmath 1.3.0](https://pypi.org/project/mpmath/1.3.0/), Copyright (c) 2005-2021 Fredrik Johansson and mpmath contributors. See `scripts/vendor/mpmath-1.3.0.dist-info/LICENSE`.

The skill includes the original Python package trees and selected distribution metadata. The build omits standalone installers, installation records and external console scripts. The source checkout records upstream wheel hashes in `tools/skill-requirements.txt` and verifies the selected bytes with `tools/skill_vendor.py`.

## Bundled UVBuilder data

UVBuilder developer Shi-Yu Li authorized including the unmodified UVBuilder 0.23.0 finite-group catalog in Physics Research. The source, wheel and skill contain `physics_core/data/BundledFiniteGroups.json` with provenance and a SHA-256 digest in `physics_core/data/PROVENANCE.md`. This permission concerns the specific data snapshot. Refer to UVBuilder for terms covering other uses or versions.

The [snapshot notice](LicenseRef-UVBuilder-Snapshot.txt) records the existing inclusion permission and grants no additional downstream redistribution rights. The catalog works offline with Python. UVBuilder and GAP software are not bundled. Only the optional comparison adapter needs a separately installed UVBuilder and Wolfram runtime.

The command-line calculations, benchmarks and tests require no model service or API key. A host that enables an external AI client is responsible for its own data handling and service terms.

## 第三方依赖

Codex 技能 ZIP 随附 SymPy 1.14.0 和 mpmath 1.3.0，沿用各自的许可证，再分发时请保留上述完整声明。Python 和 NumPy 由宿主环境提供。源码和 Physics Research wheel 仍使用单独安装的依赖。

经 UVBuilder 开发者 Shi-Yu Li 同意，Physics Research 在源码、wheel 和技能包中随附 UVBuilder 0.23.0 的原始有限群目录。[快照声明](LicenseRef-UVBuilder-Snapshot.txt)不另行授予下游用户再分发数据的权利。数据来源和摘要见 `physics_core/data/PROVENANCE.md`。使用内置目录无需安装 UVBuilder 或 GAP。
