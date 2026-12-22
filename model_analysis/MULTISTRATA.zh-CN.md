# Model Analysis 0.15.0 · 多实参数上的连续味对称性分层

[English](MULTISTRATA.md) · [模型分析](README.zh-CN.md)

## 能解决的问题

`multistrata` 接受多个实参数的仿射耦合族，并可将参数限制在实多项式方程给出的集合上。它求出每个可能的连续味对称性维数对应的精确条件。提供具体的实参数点时，程序还会重新计算该点的生成元和李代数，输出可交给 `flavour` 的独立配置。

采用规范的动能项和与全部声明群对易的味变换，只扣除在这些场上实际表示出来的连续规范 U(1) 方向。这里检验经典作用量，不检验真空稳定子、量子反常或辐射稳定性。

## 运行

安装 Physics Research 后在源码根目录运行。每次命令都会另存一份 JSON 和 Markdown。

```powershell
python -m model_analysis multistrata --model model_analysis/examples/flavour_pair.json --multistrata-config model_analysis/examples/multistrata_pair.json
python -m model_analysis multistrata --model model_analysis/examples/st_symmetry_fields.json --multistrata-config model_analysis/examples/multistrata_st.json
python -m model_analysis multistrata --model model_analysis/examples/strata_triplet_model.json --multistrata-config model_analysis/examples/multistrata_triplet.json
python -m model_analysis multistrata --model model_analysis/examples/strata_triplet_model.json --multistrata-config model_analysis/examples/multistrata_curve.json
python -m model_analysis multistrata --model model_analysis/examples/strata_triplet_model.json --multistrata-config model_analysis/examples/multistrata_inconsistent.json
```

Python 可在同一会话内复用已编译的作用量。

```python
from physics_core import Model, read_model_document
from model_analysis import AnalysisSession

folder = "model_analysis/examples/"
session = AnalysisSession(Model.from_file(folder+"st_symmetry_fields.json"))
config = read_model_document(folder+"multistrata_st.json")
report = session.multistrata(config)
assert report["status"] == "complete"
for locus in report["strata"]:
    print(locus["dimension"], locus["equations"], locus["nonzero_any"], locus["real_status"])
for point in report["points"]:
    replay = session.flavour(point["configuration"])
    assert replay["point_id"] == point["point_id"]
    assert replay["action"]["dimension"] == point["dimension"]
```

也可直接调用 `model_analysis.multistrata.analyze_multistrata(document, configuration)`。支持原始场表、`Model`、`Basis` 和 `AnalysisSession`。若直接传入 `ParameterPoint` 作为配置，默认只读取其系数绑定。附加关系、探测点和独立系数处理应在普通配置字典中传入。

## 配置和约定

| 字段 | 含义 |
| --- | --- |
| `real_symbols` | 至少两个不同的实参数名。单个实参数请使用 `strata`，它还可列出实根 |
| `parameters`、`matrices` | 与 `flavour` 使用相同的局域系数和味矩阵。每一项只允许实参数的仿射表达式，可有精确复系数 |
| `unspecified` | 未指定系数按 `independent`、`zero` 或 `error` 处理，默认为 `independent` |
| `independent_mode` | 默认 `reject`。若尚有自由系数则停止并返回 `partial`。显式选择 `common` 后，在每个固定参数点求其余独立系数所有取值共同保持的生成元 |
| `relations` | 额外的实多项式方程，每项都解释为等于零。例如 `["x*y-1"]`。不接受不等式或赋值指令 |
| `points` | 需要单独求解李代数的点。每个点都要指定所有实参数，支持整数、分数字符串和精确根式。点必须满足全部关系 |

不能在 `parameters` 中直接填入 `x*y`。若耦合需要该乘积，可另设实参数 `z`，给耦合填入 `z`，再通过 `relations` 加入 `z-x*y`。这会显式记录参数之间的约束。`family_id` 只标识系数绑定，`domain_id` 还绑定关系和独立系数处理方式。`configuration_sha256` 还反映所选探测点。

## 如何阅读精确条件

Model Analysis 对实际局域分量多项式施加无穷小味变换，按独立分量和实虚部建立实矩阵 $A(p)$。启用 `common` 时，每个额外独立系数的变分分别给出一组约束。令 $k$ 为动能味空间生成元数，$g$ 为应扣除的规范方向数。若 $\mathrm{rank}\, A(p)=r$，则保留的连续味代数维数为 $k-g-r$。

Physics Core 负责多项式计算和秩条件。设 $J$ 为输入关系理想，$I_{r+1}(A)$ 是所有 $r+1$ 阶子式生成的理想。秩至多为 $r$ 的点构成 $V_{\mathbb R}(J+I_{r+1}(A))$。从中排除秩至多为 $r-1$ 的点后得到精确秩层。常数主元可在整个参数域消去。依赖参数的主元不能直接除去，否则可能遗漏增强点。

每个 `strata` 条目都要同时满足两条规则。

1. `equations` 中的式子全部为零。空列表表示无需额外等式。
2. `nonzero_any` 中至少一项非零。列表仅含 `"1"` 时自动满足。

`real_status=witnessed` 表示已有一个实点见证。`unknown` 表示尚无实点存在性证明，该条件集可能为空。已经证明为空的秩层不进入 `strata`，证据可从 `certificate.rank_loci.rank_at_most` 查阅。`domain_status=empty` 表示已证明没有满足关系的实点。

`status=complete` 说明已构造秩条件并核验所有指定点。它不保证任一未知层具有实解。`rank_upper_bound` 为尚未排除的最高秩，`max_witnessed_rank` 为拥有实点证据的最高秩。无关系且最高秩已证实时才报告 `generic`。受约束域可能有多个分支，各分支的一般秩可以不同。`ambient_common` 计算施加关系之前整个仿射族共享的生成元。

## 三个可复核的结果

### 两味复标量

质量矩阵取 $\left(\begin{smallmatrix}x&y\\ y&-x\end{smallmatrix}\right)$。只有原点具有两个相同的本征值。扣除规范相位后，原点连续代数为 $\mathfrak{su}(2)$，其余点为一维。秩至多为 1 的理想可写成 $(x^2,xy,y^2)$，它与秩为零的理想 $(x,y)$ 在实数上有相同的零点。程序不会将两组不同的生成元误读为一个额外的秩层。

### 单态–三重态模型

`multistrata_st.json` 对本版局域基底中 $\Phi\Phi\eta^\dagger\eta^\dagger$ 的系数 `c_V_10` 取 $x+i y$，保留其余 84 个独立实系数。该算符及其共轭对应 $\lambda_5$ 耦合块。约束矩阵为 $160\times49$，扣除一个连续规范方向。

| 条件 | 秩 | 维数 | 指定点回放的李代数 |
| --- | --- | --- | --- |
| $x=y=0$ | 46 | 2 | $\mathfrak u(1)\oplus\mathfrak u(1)$ |
| $x\ne0$ 或 $y\ne0$ | 47 | 1 | $\mathfrak u(1)$ |

秩至多为 46 的理想有 Gröbner 基 $\{x,y\}$。这个结论覆盖整个实二维平面。它仅涉及每个固定 $(x,y)$ 下共同保留的对称性，不分类其余 84 个实系数额外调节后产生的特殊分支。

### 三味交叉与关系约束

三个同电荷标量的质量矩阵为 $\mathrm{diag}(x,y,0)$，其余局域系数均设为零。解释为经典拉氏量的形式参数，无需各点满足质量平方正定。

| 条件 | 维数 |
| --- | --- |
| $xy(x-y)\ne0$ | 2 |
| $xy(x-y)=0$ 且不在原点 | 4 |
| 原点 | 8 |

再加 $xy=1$ 后，只有 $(1,1)$ 和 $(-1,-1)$ 能落在四维增强层，其余允许点为二维。额外要求 $x=0$ 会使关系矛盾，程序返回空域。精确条件决定维数，同维数下李代数类型的变化仍需单独检验。

## 资源限制

编译预算和味空间预算沿用 `flavour`。`max_minors` 默认 4096，`max_degree` 默认 32，`max_terms` 默认 5000，`max_points` 默认 32。消去恒定方向后若仍需大量子式，可能超出预算。`max_operations` 分别限制分量多项式变分和核心代数运算，不提供进程时间或内存的硬上限。遇到 `partial` 时先查看 `diagnostics`，不能据此断言没有增强点。
