# 从场表计算规范耦合的一圈 β 函数

[English](GAUGE.md)

给出规范群、场表示、实性和味重数即可计算四维规范耦合的一圈流。该任务只使用 Physics Core 和 Python 标准库。规范生成元和表示维数可使用原有可选 C99 后端。上层分析程序无需安装，规范流的生成也不需要 SymPy。

## 快速使用

在源码根目录运行下列命令。若使用已安装的 wheel 和联合发行包顶层示例，将路径改为相应的示例位置。

~~~powershell
python -m physics_rge gauge --model physics_rge/examples/gauge_sm.json
python -m physics_rge gauge --model physics_rge/examples/gauge_ma.json
python -m physics_rge gauge --model physics_rge/examples/gauge_st.json
python -m physics_rge gauge --model physics_rge/examples/gauge_mixing.json
~~~

Python 接口可直接读取包内示例。可选配置 couplings 逐项重命名耦合，省略时单一 U(1) 和简单群的符号为 g_ 加上规范因子 ID。重命名保留原始电荷归一化。

~~~python
import json
from importlib.resources import files
from physics_rge import generate_gauge

def model(name):
    path = files("physics_rge").joinpath("examples", "gauge_"+name+".json")
    return json.loads(path.read_text(encoding="utf8"))

sm = generate_gauge(model("sm"), {"couplings":{"color":"g3","weak":"g2","Y":"g1"}})
assert sm["coefficients"] == {"color":"-7","weak":"-19/6","Y":"41/6"}
print(sm["flow"])
~~~

| 场表 | $b_3$ | $b_2$ | $b_Y$ |
| --- | ---: | ---: | ---: |
| 三代 SM | $-7$ | $-19/6$ | $41/6$ |
| Ma，三个额外 Weyl 单态与一个复双重态 | $-7$ | $-3$ | $7$ |
| 单态–三重态，各一代新费米子 | $-7$ | $-4/3$ | $7$ |

$D=(4\pi)^2d/d\ln\mu$，表中采用 $Dg=b g^3$ 和标准弱超荷 $Y_\Phi=1/2$。单态–三重态模型中，新增复标量双重态、实标量三重态、Weyl 三重态分别给 $b_2$ 增加 $1/6$、$1/3$、$4/3$。所有数值从场表计算。程序未内置模型名称到 β 函数的查找表。

## 公式和模型范围

采用四维 $\overline{\mathrm{MS}}$，适用于所列粒子均作为活跃自由度的区间。规范玻色子由群因子隐含。标量与 Weyl 费米子的正则质量维数应为 1 和 $3/2$。外加带规范荷的矢量场、高自旋场或不标准的质量维数会使本次生成不完整。中性的非标准场在 ignored_neutral_fields 中列出。

对于简单规范群 $G_a$，

$$
b_a=-\frac{11}{3}C_2(G_a)+\sum_f w_f\,n_f\,T_a(R_f)
\prod_{b\ne a}\dim R_{f,b}.
$$

$w_f$ 对左右手 Weyl 均为 $2/3$，对实标量为 $1/6$，对复标量为 $1/3$。Dirac 输入先由公共模型接口展开为两个 Weyl 载体。$n_f$ 为味重数。乘积包含所有其他简单群和非 Abelian 有限群的表示维数，包括全局群。有限群与全局群没有额外的连续规范耦合方程。

Core 的 indices 模块同时服务规范生成与反常检查。取最长根的平方为 2，用 $C_2(R)=(\lambda,\lambda+2\rho)/2$ 和 $T(R)=\dim(R)C_2(R)/\dim G$，故 $T(\mathbf N)=1/2$ 对 SU(N) 成立。伴随表示的 Casimir 从最高根计算。测试覆盖 A 至 G 各简单李代数族并包括维数达 261429178502421685800 的 SU(17) 第 120 阶对称张量。

## 多个 U(1) 的联合演化

取协变导数中的电荷项为 $q^{\mathsf T}G A$。电荷列向量使用规范因子的声明顺序，不按 charge_unit 重新缩放。定义

$$
B=\sum_f w_f n_f\left(\prod_b\dim R_{f,b}\right)q_f q_f^{\mathsf T},
\qquad DG=G G^{\mathsf T} B G.
$$

abelian.order 记录排序，abelian.b_matrix 给出精确 $B$，abelian.symbols 给出未知量矩阵。多因子情形应直接读取 beta 矩阵各元的方程。coefficients 仅列出有独立单耦合三次方程的因子。

- matrix 模式用于至多三个 U(1)，默认采用完整矩阵。对角元默认沿用因子名，非对角元使用从 1 开始的 g_mix_i_j。允许设定非对角初值为零，演化中仍保留所有矩阵元。程序不连续旋转至三角基底。
- inverse_metric 模式以 $H=(GG^{\mathsf T})^{-1}$ 的上三角独立元为坐标，$DH=-2B$。适用于可逆 $G$，要求使用者在物理区间内保证 $H$ 正定。该模式没有追踪 Abelian 规范场的正交基底方向。四个或更多 U(1) 默认使用此模式。若此时显式要求 matrix，则返回 partial。
- 配置字段 abelian_basis 显式选择上述模式。abelian_symbols 可指定完整的方阵符号，inverse_metric 下必须对称。每个独立坐标只能用一个不同的非保留标识符。此选项不能与 couplings 中的 Abelian 命名同时使用。

在双 U(1) 算例中，Dirac 场电荷为 $(1,-2)$，复标量电荷为 $(2,1)$。因此 $B_{11}=8/3$，$B_{12}=B_{21}=-2$，$B_{22}=17/3$。取 $G=\operatorname{diag}(2,3)$，得到 $DG_{12}=-24$ 和 $DG_{21}=-36$。这是检验无混合关系不能由给定流保持的代数反例，未要求该点满足唯象约束。

下列片段沿用前面的 model 函数，额外的多项式稳定性检验需要 SymPy。

~~~python
from physics_rge import analyze_rg_stability, attach_system

mixed = generate_gauge(model("mixing"))
options = {
    "relations": ["g_mix_1_2", "g_mix_2_1"],
    "witnesses": [{"g_Y":2,"g_X":3,"g_mix_1_2":0,"g_mix_2_1":0}]
}
r = analyze_rg_stability(attach_system(options, mixed))
assert r["status"] == "violated"
assert r["counterexample"]["values"] == ["-24","-36"]
~~~

## 记录与限制

完整报告保留模型标识、输入配置摘要、伴随 Casimir、规范玻色子贡献和逐场贡献。contributions 中 simple 逐因子给出指数、旁观维数与贡献，abelian 为本场对 $B$ 的贡献。flow 只含演化或稳定性检验所需的数据，system_id 将生成结果和坐标与原始模型关联。没有连续规范因子、所需贡献缺失或超过资源上限时，报告 partial 且 flow 为 null。输入格式错误直接报错。max_entries 默认 200000，限制贡献表规模。共享精确算术还限制了整数大小、符号长度与单个多项式文本长度。

生成完整的一圈规范流不代表场谱反常已消除，也不能据此断言微扰展开有效。该入口不处理质量阈值、Yukawa 和标量 β 函数或更高圈效应。

## 方法参考

- [Luo、Wang 和 Xiao，式 (30)](https://arxiv.org/abs/hep-ph/0211440) 给出简单群规范 β 函数和实标量约定。
- [Fonseca、Malinský 和 Staub，式 (13)](https://arxiv.org/abs/1308.1674) 给出多个 Abelian 因子的矩阵替换规则。
- [PyR@TE 3，附录 A](https://arxiv.org/abs/2007.12700) 讨论规范动能混合与矩阵约定。本实现使用独立计算代码，不要求安装该程序。
