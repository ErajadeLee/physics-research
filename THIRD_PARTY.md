# Third-party software and data

The source tree, Python wheel and skill archive use the host's installed Python packages. They do not redistribute the packages below. Consult the notices in the exact distributions installed in your environment.

| Dependency | Purpose | Upstream terms |
| --- | --- | --- |
| [NumPy](https://numpy.org/) | Linear algebra and numerical spectra | BSD-3-Clause and bundled library notices |
| [SymPy](https://www.sympy.org/) | Symbolic algebra | BSD-3-Clause and third-party notices |
| [mpmath](https://mpmath.org/) | Multiprecision arithmetic | BSD-3-Clause |
| [Setuptools](https://setuptools.pypa.io/) and [wheel](https://wheel.readthedocs.io/) | Local builds | MIT and third-party notices |

The optional UVBuilder finite-group catalog is excluded. Its distribution rights have not been established here. Users with a lawfully obtained copy may configure it locally following [the catalog instructions](physics_core/data/PROVENANCE.md). Do not commit the data or include it in release assets. The optional comparison adapter also requires a separately installed UVBuilder and Wolfram runtime. It runs only when explicitly invoked.

The command-line calculations, benchmarks and tests require no model service or API key. A host that enables an external AI client is responsible for its own data handling and service terms.

## 第三方依赖

候选版通过宿主 Python 环境加载依赖，不随包分发以上软件。有限群目录的数据再分发授权尚未确认，默认发行物排除该数据。需要相关功能时，请使用自行合法取得的副本。
