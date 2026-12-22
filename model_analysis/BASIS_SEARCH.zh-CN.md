# Model Analysis 0.15.0 · 自动寻找广义 CP 和连续味变换

[English](BASIS_SEARCH.md)

`search-cp` 从模型和耦合出发寻找广义 CP 矩阵 $X$。`search-equivalence` 尝试在两个给定参数点之间恢复场映射与连续换基 $U$。需要 Physics Core 0.3.0 和与 `flavour` 相同的 SymPy 依赖。两项任务使用同一个候选生成器，最后交给各自原有的分量验证器。

## 含四次项的算例

在源码根目录执行以下命令。两个新配置均未传入待求矩阵。

```powershell
python -m model_analysis search-cp --model model_analysis/examples/cp_pair.json --cp-config model_analysis/examples/search_cp_quartic.json
python -m model_analysis search-equivalence --model model_analysis/examples/cp_pair.json --right-model model_analysis/examples/cp_pair.json --equivalence-config model_analysis/examples/search_equivalence_quartic.json
```

带同一 $U(1)$ 电荷的两个复标量含二次和四次相互作用。在给定基底下，标准 CP 的检验失败。程序求得一个允许的非对角广义 CP

$$
X=\frac{1}{25}\begin{pmatrix}7&24i\\24i&7\end{pmatrix},
\qquad S(x)\longmapsto X S^*(x_P).
$$

程序从两组局域系数还原出一个可行换基

$$
U=\frac15\begin{pmatrix}3&4i\\4i&3\end{pmatrix},
\qquad S_{\rm left}=U S_{\rm right}.
$$

在这组约定下，两个参数点的全部 13 个分量单项式相同。给定同一理论可以有多组满足要求的矩阵，其他合法答案也可能通过。

## API 与输入

```python
from physics_core import Model, read_model_document
from model_analysis import AnalysisSession
from model_analysis.basis_search import search_cp, search_equivalence
from model_analysis.generalized_cp import analyze_cp

path = "model_analysis/examples/"
session = AnalysisSession(Model.from_file(path + "cp_pair.json"))
cfg = read_model_document(path + "search_cp_quartic.json")
r = search_cp(session, cfg)
if r["verdict"] == "found":
    confirmed = analyze_cp(session, cfg, X=r["witness"]["X"])
    assert confirmed["cp_invariant"]
eq = search_equivalence(session, session, read_model_document(path + "search_equivalence_quartic.json"))
print(eq["verdict"], eq["witness"])
```

- CP 搜索沿用 `cp` 输入，仅去掉 `X`。若传入 `vevs`，候选还必须保持给定的真空代表元。未搜索额外的规范补偿。独立符号必须满足共同的 CP 恒等式。拓扑耦合取零，场和规范群覆盖范围见 `CP.md`。
- 等价性搜索沿用 `equivalence` 的固定参数点模式。`left` 与 `right` 必填，`field_map` 和 `group_map` 可选，去掉 `rotations`。未给定的局域系数必须明确置零或由用户完整输入。结构和规范参数约定见 `EQUIVALENCE.md`。
- 只想检验已有 $X$ 或 $U$ 时直接使用 `cp` 或 `equivalence`。仅比较场表结构时也使用 `equivalence`。
- `search_cp.json` 是带指定背景的复质量矩阵示例，模型为 `cp_pair.json`。`search_equivalence.json` 演示独立场表 `equivalence_left.json` 与 `equivalence_right.json` 的连续换基和重命名。

## 计算方法

1. 对给定作用量和目标作用量，先检验单位阵。如果要找 CP，利用标准 CP 在含偶数个 Weyl 场的局域作用量上平方为恒等的约定，将目标取为原作用量的标准 CP 像。系数保持固定，仅变换场分量。
2. 读出匹配单项式之间的精确系数比。若比值为可识别的单位根，就在每个味方向引入以周为单位的相位 $\theta$。直接场与共轭场的次数差组成整数矩阵 $D$。实场限制为符号变换。给定真空时还要满足 $Xv^*=v$。
3. 若相位不足以匹配，利用二次型和各阶分量多项式导数的 Gram 矩阵。在每个动能块内，先对未共轭分量求导，再收缩相同的内部指标和余下的单项式。重复玻色分量按阶乘加权，费米分量计算有序导数符号。候选满足一组 $U^\dagger A_i U=B_i$ 关系。若有标量背景还会加入相应的投影矩阵。
4. Physics Core 负责求解相位方程、Hermitian 矩阵族的酉或正交交织矩阵及验证精确换基。Model Analysis 负责把局域作用量转换为这些输入、恢复场映射，并用原有 `analyze_cp` 或 `compare_models` 逐项复核。若剩余相位未定，再尝试相位校正和有限置换。共享会话可复用已编译的作用量。
5. 任意一组协变矩阵匹配仍不足以证明整个作用量相同。每个 `found` 结果都在 `verification` 中保留完整分量检验，包括高阶项。

## 输出与限制

| 输出 | 可作出的判断 |
| --- | --- |
| `verdict=found` | `witness.X` 或 `witness.rotations` 中的变换已经通过逐项核验 |
| `verdict=inequivalent` | 等价性任务的结构或不变量检验已给出独立反证 |
| `verdict=undetermined` | 已尝试的方法没有给出充分证据，仍可能存在其他连续变换 |
| `status=partial` | 预算用尽、编译不完整或存在未覆盖的计算。另见 `diagnostics` |

矩阵搜索采用有界的精确特征基与极分解。离散相位校正识别阶数整除 8 或 12 的系数比，输出还必须能用公共精确数语法表示。存在简并、复杂代数扩域、需组合非对角退化子空间或需要其他相位时可能漏解。某个候选的失败和 `undetermined` 都不能证明物理 CP 破坏。

`--max-candidates` 默认 64，限制提交完整验证的不同候选。`--max-trials` 默认 64，限制每个动能块求交织矩阵的尝试。等价性任务还有 `--max-mappings`，默认 256。`--max-operations` 是针对子任务的代数工作预算，各次完整作用量验证分别使用该预算。以上选项不提供硬性的耗时和内存上限。
