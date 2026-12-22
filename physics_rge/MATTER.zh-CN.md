# 从作用量推导一圈方程

[English](MATTER.md)

## 约定与输入

在四维、固定场内容、未破缺基底和 $\overline{\mathrm{MS}}$ 方案中，用正则归一的实标量 $q_a$ 和左手 Weyl 分量写出

$$
\mathcal L\supset -V(q)-\tfrac12\left(\psi^T M(q)\psi+\text{h.c.}\right),\qquad
M(q)=m+\sum_a Y_a q_a .
$$

$M$ 对称，可复。$V$ 为实势，场次数为一至四。树级各分量系数须为实参数的仿射函数。复耦合按实部和虚部分开。运行的质量平方可直接作为独立坐标。忽略场无关常数，但报告单列 `vacuum_energy_derivative`。

不用 Model Analysis 时，直接定义无规范场的理论。`weyl_mass` 为对称方阵，一个元素写成实表达式或 `[实部, 虚部]`。省略质量矩阵相当于没有费米子，省略势相当于零树势。

```json
{
  "fields": ["s"],
  "real_symbols": ["m2", "lam", "y"],
  "potential": "m2*s**2/2 + lam*s**4/24",
  "weyl_mass": [[0, "y*s"], ["y*s", 0]]
}
```

该模型给出 $D\lambda=3\lambda^2+8\lambda y^2-48y^4$、$Dy=5y^3$、$Dm^2=(\lambda+4y^2)m^2$。规范理论通过 `--action` 接收 `export-rge` 报告。此时 `--config` 只允许用 `couplings` 映射规范因子名到实变量名。报告中的指纹绑定规范化场表、参数族与分量表达式。

## 计算方法

令 $H_{ab}=\partial_a\partial_b V$，$T^A$ 为实反对称标量生成元，$Z_A=g_A T^A q$ 是矩阵 $Z$ 的列。令 $C_S=\sum_A g_A^2(T^A)^TT^A$，$C_F$ 为费米子表示按各因子 $g^2 C_2$ 加权求和的对角矩阵。另记 $P=\sum_a Y_a^\dagger Y_a$ 和 $G_{ab}=\operatorname{Re}\operatorname{tr}(Y_a^\dagger Y_b)$。

采用 Landau 规范的背景势形式和 Weyl 质量、Yukawa 矩阵方程。统一记 $D=16\pi^2 d/d\ln\mu$。

$$
D V=\tfrac12\operatorname{tr}(H^2)-\operatorname{tr}[(M^\dagger M)^2]
+\tfrac32\operatorname{tr}[(Z^TZ)^2]+\nabla V\cdot(G-3C_S)q .
$$

$$
D M=\tfrac12(P^T M+M P)+2\sum_aY_a M^\dagger Y_a
-3(C_F M+M C_F)+\sum_aY_a(Gq)_a .
$$

势方程将实标量、Weyl、矢量的自由度分别计成 $1,-2,3$。质量方程中最后一项只随场线性变化。计算 $Z$ 的迹时采用与之等价的较小矩阵形式。零质量且没有 Yukawa 的行只从物质矩阵缩去，原场谱仍全部参与规范方程。

## 从分量投影回模型

1. 分别对势、对称质量矩阵上三角的实部与虚部，展开树级及一圈的场单项式。取两边支集的并集。
2. 对每个分量系数 $c_i$ 求 $A_{ij}=\partial c_i/\partial p_j$。把一圈修正收集为 $b_i$，解 $A Dp=b$。秩不足时报告冗余或未使用的坐标。
3. 用全部行复核残差。`projection.unmatched` 计数全部不符分量。`residuals` 记录前 32 条，`V` 后接场幂次，`M.Re` 或 `M.Im` 后先列压缩后 Weyl 行列，再列幂次，均从零计。
4. 只有闭合结果会生成 `flow` 及 `system_id`。例如指定 $M=m+ys$ 且 $V=0$，一圈会生成从一次到四次的四个势方向。此时拒绝演化。超预算也返回 `partial`。输入格式错误则抛出异常。

## Ma 模型的独立复核

```powershell
$m = "model_analysis/examples/ma_symmetry_fields.json"
$a = python -m model_analysis export-rge --model $m --config model_analysis/examples/rg_ma_one.json | ConvertFrom-Json
$b = python -m physics_rge matter --action $a.report_json | ConvertFrom-Json
python -m physics_rge rg-stability --config physics_rge/examples/zero_lambda5.json --system $b.report_json
python -m physics_rge rg-stability --config physics_rge/examples/zero_lambda4.json --system $b.report_json
```

保留全部规范带电场、两个双重态的质量与实四次耦合、$y_t$、一个 $L\eta N$ 耦合 $y_N$ 和对应的 Majorana 质量 $M_N$。文件中的 $c_{M,1}=M_N/2$ 反映了相同费米子组合因子。该族有 13 个实坐标。自动得到

$$
D\lambda_5=\lambda_5[2(\lambda_1+\lambda_2)+8\lambda_3+12\lambda_4
-3g_Y^2-9g_2^2+6y_t^2+2y_N^2],
\qquad
D\lambda_4|_{\lambda_4=0}=3g_Y^2g_2^2+8\lambda_5^2 .
$$

此外 $D m_\eta^2$ 含 $-4 M_N^2y_N^2$。`tests/test_matter_rge.py` 用独立写出的表达式核对 13 条方程。更大的味结构需要重新生成和验证。

## 边界与资料

联合生成当前允许最多 16 个实标量坐标、64 个物质参数、48 个参与质量或 Yukawa 的 Weyl 分量、8000 条投影行。直接输入最多 64 行。受限多项式解析、作用量编译、张量缩并另有独立预算。多 U(1) 混合请使用 `gauge`。本版没有破缺相阈值匹配、两圈生成、刚性积分或全阶结论。

- [PyR@TE 3](https://arxiv.org/abs/2007.12700) 与 [RGBeta](https://arxiv.org/abs/2101.08265) 提供通用方程与模型参数投影的设计参考。本项目独立实现求导、缩并和投影。
- [Luo、Wang 与 Xiao](https://arxiv.org/abs/hep-ph/0211440) 提供一般规范理论的矩阵约定。[Schienbein 等](https://arxiv.org/abs/1809.06797) 讨论有量纲参数的修正。
- [Merle 与 Platscher](https://arxiv.org/abs/1507.06314) 附录 A 用于 Ma 模型对照。

## 复矩阵检验

用 `python -m physics_rge matter --config physics_rge/examples/complex_yukawa.json` 可复算一个无规范耦合的例子。实单态 $s$ 的势为 $\lambda s^4/24$，六个 Weyl 分量的质量矩阵非对角块为 $sY$ 和 $sY^T$，每个矩阵元的实部与虚部独立。在 $Y$ 为 $3\times3$ 时，得到 19 个实方程。以 $A=Y^\dagger Y$ 记，独立矩阵核验式为

$$
D Y=3YA+2\mathrm{tr}(A)Y,\qquad D\lambda=3\lambda^2+8\lambda\mathrm{tr}(A)-48\mathrm{tr}(A^2).
$$

`tests/test_dispatch19.py` 对三个复矩阵点核验全部分量并实际演化生成的方程。此例没有规范项。其他场表使用相应的分量作用量和投影检查。输入仍受预算约束。长 β 多项式只扩展了平坦求和的容量，最多 16384 个字符、8192 个语法节点、512 个短单项式，逐项检查次数和运算预算。
