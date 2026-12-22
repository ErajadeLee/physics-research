# Model Analysis 0.14.0 · 指定广义 CP 的精确检验

[English](CP.md)

## 适用问题

给定四维标量和 Weyl 场模型、精确耦合与各味空间内的矩阵 $X$，`cp` 检验该变换能否保持编译出的经典作用量。可另外指定一个背景，检查它是否被同一个变换直接保留。需要 SymPy 1.13 或 1.14。

```powershell
python -m model_analysis cp --model model_analysis/examples/cp_pair.json --cp-config model_analysis/examples/cp_pair_config.json
python -m model_analysis cp --model model_analysis/examples/sm_fields.json --cp-config model_analysis/examples/cp_sm_rephase_config.json
```

## 两个可复算的例子

**两个相同规范电荷的复标量**。令 $V=S^\dagger M^2 S$，例中其余局域耦合为零。取

$$
M^2=\begin{pmatrix}2&i\\-i&2\end{pmatrix},\qquad
X=\begin{pmatrix}0&1\\1&0\end{pmatrix},\qquad
v=\begin{pmatrix}1+i\\1-i\end{pmatrix}.
$$

普通共轭对应 $X=1$，在这一基底中 $M^2$ 有虚部，检验失败。交换两场后有 $X^\dagger M^2 X=(M^2)^*$ 和 $Xv^*=v$。程序报告 `canonical_cp_invariant=false`、`cp_invariant=true`、`vacuum_invariant=true`。这个给定背景仅用于测试变换，在该正定二次势下它并非极小点。若再指定 `"parameters": {"c_V_5": 1}`，就会引入一个只含第一个味的四次项，交换对称性随之失效。

**三代标准模型**。例中的上型夸克和带电轻子 Yukawa 矩阵为实对角矩阵，下型夸克 Yukawa 矩阵是

$$
Y_d=\begin{pmatrix}1&i&0\\0&2&1\\0&0&4\end{pmatrix}.
$$

令 $X_Q=X_{u^c}=X_{d^c}=\mathrm{diag}(1,-1,-1)$，其余为单位矩阵。由于 $X_Q^T Y_d X_{d^c}=Y_d^*$，该相位可以与广义 CP 共存。程序还同时检验上型夸克、带电轻子和标量的全部局域分量，以及给定 Higgs 背景。例中的矩阵按演示目的选取，不对应实验拟合。

## Python 接口

```python
from physics_core import Model, ParameterPoint, read_model_document
from model_analysis import AnalysisSession
from model_analysis.generalized_cp import analyze_cp

session = AnalysisSession(Model.from_file("model_analysis/examples/cp_pair.json"))
config = read_model_document("model_analysis/examples/cp_pair_config.json")
result = analyze_cp(session, config)
assert result["cp_invariant"] and not result["canonical_cp_invariant"]
point = ParameterPoint.from_report(result)
assert analyze_cp(session, point, X=config["X"])["vacuum_invariant"]
```

`X` 以相同 Lorentz 与内部表示的味块 ID 为键，按照 `blocks` 中的 `members` 排序。共轭槽使用共轭矩阵。每个复块要求酉矩阵，每个实块要求实正交矩阵。省略的块取单位阵。`X` 既可写在配置中，也可作为独立关键字传入，只能指定一次。

其余配置沿用 [FLAVOUR.md](FLAVOUR.zh-CN.md) 中的 `matrices`、`parameters`、`real_symbols`、`unspecified`、`vevs`。使用整数或精确表达式如 `"1/sqrt(2)"`、`"I"`。不接收浮点数或未声明的符号。此处 `X` 是 CP 变换的一部分。若要换基，按 `flavour` 的约定令 $\phi_{\rm old}=U\phi_{\rm new}$，则 $X_{\rm new}=U^\dagger X_{\rm old}U^*$。矩阵、各耦合和 VEV 均需同时换基。

`configuration` 和 `configuration_sha256` 对应去掉 `X` 的参数输入，便于跨任务复用。`cp_configuration` 和 `cp_configuration_sha256` 包含完整的 CP 检验配置。`linear_transform_id` 标识所给线性部分的矩阵与基底。

## 判据与计算范围

在 $x_P=(t,-\mathbf x)$，采用下列 Weyl 固有相位约定。

$$
\phi(x)\mapsto X_\phi\phi^*(x_P),\qquad
\psi_L(x)\mapsto X_L\sigma_2\psi_L^*(x_P),\qquad
\psi_R(x)\mapsto-X_R\sigma_2\psi_R^*(x_P).
$$

1. 程序保持耦合常数固定，将场及其共轭逐个代入完整的局域多项式。按编译时相同的 Grassmann 次序整理，逐项比较质量、Yukawa 和标量势。实多重态若写在复权基中，按 $\phi^*=C\phi$ 处理。`test.first_mismatch` 提供首个不相等的分量和系数。
2. 此处所有规范 θ 项，包括混合拓扑项，均假定为零。程序列出所用条件，检查紧致李代数生成元复共轭下的结构常数、度量与物质作用，U(1) 和循环群采用取逆。此版不处理一般有限群的 CP 自同构、规范因子互换或非标准动能。没有量子测度或反常结论。
3. 连续作用两次并与 $(-1)^F XX^*$ 的线性变换独立核对。`cp_square.flavour` 存储 $XX^*$，`including_spin` 含费米子负号。该结果定义在场分量上，未对规范冗余取商。
4. `vacuum_invariant` 检验给定代表元的 $Xv^*=v$。未指定的分量视为零。若未给 `vevs`，该字段为 `null`。此项未求解规范补偿、驻点条件或全局最小值。
5. `status=complete` 表示完成了指定 $X$ 的检验。`cp_invariant=false` 仅排除该候选。若 `interpretation=common_identity`，检验的是自由实符号的恒等式，特殊参数点仍可能恢复对称性。未遍历其他 $X$，不能由一次失败推出物理 CP 破坏或自发 CP 破坏。超预算、作用量不完整或未覆盖的群返回 `partial` 和空判定。

## 方法参考

- W. Grimus 与 M. N. Rebelo，[Automorphisms in Gauge Theories and the Definition of CP and P](https://arxiv.org/abs/hep-ph/9506272)，第 3 节讨论规范自同构与味空间的酉自由度。
- P. M. Ferreira、H. E. Haber 与 J. P. Silva，[Generalized CP symmetries and special regions of parameter space in the two-Higgs-doublet model](https://arxiv.org/abs/0902.1537)，式 (70)–(81) 讨论标量变换、二次及四次势与换基。
- M.-C. Chen 等，[CP Violation from Finite Groups](https://arxiv.org/abs/1402.0507)，分析有限群上一致 CP 变换的额外要求。
