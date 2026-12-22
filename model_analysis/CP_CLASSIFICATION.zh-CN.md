# 经典 CP 分类

[English](CP_CLASSIFICATION.md)

在同一个模型和同一组固定耦合上，`classify-cp` 依次判断作用量是否允许广义 CP、指定背景是否保持其中至少一个 CP，以及破坏 CP 的背景能否被证明为全局最低点。它与已有的 `cp` 和 `search-cp` 共享编译器、参数点、基底和分量验证器。

## 运行

在安装了 SymPy 和 Physics Core 的项目根目录下执行。

```sh
python -m model_analysis classify-cp --model model_analysis/examples/cp_pair.json --cp-config model_analysis/examples/classify_cp_spontaneous.json --output-dir reports
```

终端摘要含 `verdict`、`action_cp_invariant`、`vacuum_cp_invariant` 和报告路径。独立示例可用下列文件替换命令中的两个输入。表内路径均相对于 `model_analysis/examples/`。

| 模型 | 参数与背景 | 预期结果 | 独立核查 |
|---|---|---|---|
| `cp_pair.json` | `classify_cp_explicit.json` | `explicit_cp_violation` | 三重积为 $-3/16$ |
| `cp_pair.json` | `classify_cp_spontaneous.json` | `spontaneous_cp_violation` | 秩从 2 增至 3，最低势能为 $-4$ |
| `cp_pair.json` | `classify_cp_gauge.json` | `cp_conserving` | 公共规范相位 $i$ 补偿复共轭 |
| `classify_cp_doublet_model.json` | `classify_cp_doublet.json` | `spontaneous_cp_violation` | 两个 $Y=1/2$ 的双重态，乘子 $1/2$，最低势能为 $-4$ |
| `classify_cp_z5_model.json` | `classify_cp_z5.json` | `explicit_cp_violation` | 相位方程给出矛盾 $1=-1$ |

```python
from pathlib import Path
from physics_core import Model, read_model_document
from model_analysis.cp_classification import classify_cp

folder = Path("model_analysis/examples")
model = Model.from_file(folder / "cp_pair.json")
point = read_model_document(folder / "classify_cp_spontaneous.json")
report = classify_cp(model, point)
assert report["verdict"] == "spontaneous_cp_violation"
assert report["minimum"]["value"] == "-4"
```

Python 接口接受模型文档、`Model` 或 `AnalysisSession`。参数可以为 `ParameterPoint` 或含 `parameters`、`matrices`、`unspecified`、`real_symbols`、`vevs`、`X` 的配置。`X` 是先行检验的候选，省略时先检验标准 CP。需要仅验证指定矩阵时使用 `cp`。`vevs` 省略表示只研究作用量，空数组表示给定零背景。`unspecified: "zero"` 会把所有未列耦合设为零，建议逐项核对生成的拉氏量及其系数编号后再用。

## 结果如何解释

| `verdict` | 结论 |
|---|---|
| `explicit_cp_violation` | 在声明的表示、内群作用与基底变换范围内，已经证明没有作用量 CP。 |
| `action_cp_conserving` | 存在作用量 CP。未给背景。 |
| `cp_conserving` | 存在保持作用量和给定背景规范轨道的同一个 CP。背景的极小性由 `minimum.status` 单独说明。 |
| `spontaneous_cp_violation` | 作用量允许 CP，全部允许的 CP 都被所给背景破坏，并且该背景有全局最低证书。 |
| `cp_breaking_background` | 已证明该背景破坏作用量的所有 CP。尚未证明其为全局最低，或已发现该点不满足最低条件。 |
| `undetermined` | 证据不足。例如有未绑定参数、超出预算、需要未覆盖的群自同构或规范补偿。 |

布尔字段中的 `null` 表示未判定或不适用。`candidate` 描述指定矩阵对当前场代表的直接检验。`witness_scope` 标记给出的矩阵只保证作用量不变，或同时证明了背景不变。`certificate` 可能独立证明存在性，因此矩阵搜索耗尽时仍可得到完整结论。`search` 保留辅助搜索的诊断。`max_trials`、`max_candidates` 默认为 64，仅控制辅助搜索。编译、分量检验和证书各自执行资源限制。

## 判据

### 两个同表示带电标量

适用于单个 $U(2)$ 味块构成的纯标量模型，两个场有相同的非零规范 $U(1)$ 荷，内部指标为单态或规范 $SU(2)$ 基本表示。由严格匹配全部分量单项式求出实向量 $L$ 和实对称矩阵 $Q$。

$$
u=H_1^\dagger H_1,\quad v=H_2^\dagger H_2,\quad p=H_1^\dagger H_2,\quad
K=(u+v,\,2\operatorname{Re}p,\,2\operatorname{Im}p,\,u-v)^T,\qquad
V=L^T K+K^T QK .
$$

规范群在内部指标上的像为 $U(1)$ 或 $U(2)$，Gram 矩阵相等恰好刻画同一规范轨道。CP 作用于 $\mathbf K$ 的变换是行列式为 $-1$ 的正交变换。取 $\xi=L_{1:3}$、$\eta=Q_{1:3,0}$、$E=Q_{1:3,1:3}$，这里 $1:3$ 表示空间的全部三个指标。对每个 $w\in\{\xi,\eta\}$ 生成 $w,Ew,E^2w$。这组向量的秩小于 3 当且仅当允许作用量 CP。加入 $w=\mathbf K_{\rm vev}$ 后重复计算即可检验该背景。

理由是允许的变换必须保持每个生成向量，且与 $E$ 对易。秩为 3 时只剩恒等变换。秩小于 3 时，Cayley–Hamilton 定理保证张成空间对 $E$ 不变，其正交补有实特征向量，取垂直于该向量的平面做反射即可。报告提供秩、独立列，秩为 3 时另给三重积，秩为 2 时另给反射矩阵。理论参见 [Maniatis、von Manteuffel 与 Nachtmann，arXiv:0707.3344，定理 3 和 6](https://arxiv.org/abs/0707.3344)。

全局最低证书使用 $G=\operatorname{diag}(1,-1,-1,-1)$。对给定非零背景 $K$，若
$$
L+2QK=2\tau GK,\qquad \tau K^T GK=0,\qquad Q-\tau G\succeq0,
$$
则对任意物理背景 $K'$ 有
$$
V(K')-V(K)=(K'-K)^T(Q-\tau G)(K'-K)+\tau K'^T GK'.
$$
双重态有 $K'^T GK'\ge0$，因此要求 $\tau\ge0$。两个单态始终有 $K'^T GK'=0$，乘子无需限制。程序检查全部 15 个主子式。这是充分条件，未通过时一般无法断定不存在全局最低点。

单态对示例的势可直接写成
$$
V=(u-1)^2+2(v-1)^2+(2\operatorname{Re}p-1)^2-4 .
$$
取 $H_1=1,\ H_2=(1+i\sqrt3)/2$，三个平方项同时消失，对应 $K=(2,1,\sqrt3,0)^T$。

### 每个动能块仅含一个场

在既定内群共轭下，剩余自由度是各场相位 $z_j$，实场另满足 $z_j^2=1$。每个有非零系数的分量给出 $\prod_j z_j^{D_{ij}}=b_i$。程序先检验支撑集和模长，再用 Physics Core 的 Smith 整数核检验所有独立的相容性条件。对 $D^T n=0$ 的每个整数核基向量，必须有 $\prod_i b_i^{n_i}=1$。这些条件在单位圆上也充分，覆盖非单位根相位。

非零背景添加 $z_j=v_j/v_j^*$ 条件。主动非 Abelian 规范变换还可能混合分量，因此这种情况下方程不相容只排除固定代表，背景结论保持未定。单个标量单态可复用 `vacuum_stability` 的全局最低值，与分量势直接计算的 $V(v)$ 精确比较。

## 适用边界

这里采用四维经典可重整作用量、规范化动能、零拓扑耦合，以及 `analyze_cp` 的内群共轭约定。相同表示块以外的混合、群因子交换、一般有限群自同构和任意规范轨道求解均未覆盖。任意块上若能直接找到一个共同 CP 即可给出肯定结论。超出上述精确判据时，有限枚举失败不会产生 CP 破坏结论。自由参数模式只证明共同恒等式。结论只针对给定背景，未枚举全部简并真空，也不涉及反常、量子修正、寿命或具体观测量。
