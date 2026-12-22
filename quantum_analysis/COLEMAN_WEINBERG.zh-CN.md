# Quantum Analysis 0.6.0 · 零温 Coleman–Weinberg 势

[English](COLEMAN_WEINBERG.md)

给定一个重整化尺度 $\mu>0$，计算指定场背景的树势和一圈修正。此任务可以独立运行，只需要 Python 标准库和 Physics Core。

## 运行与输入

从源码根目录执行以下命令。第一组读入质量平方和自由度。第二组根据 Ma 模型参数推导质量谱。

```powershell
python -m quantum_analysis coleman-weinberg --config quantum_analysis/examples/cw_spectrum.json
python -m quantum_analysis coleman-weinberg --config quantum_analysis/examples/cw_ma.json
```

Python 调用示例使用显式质量谱。

```python
from quantum_analysis.effective_potential import analyze_cw

r = analyze_cw({
    "mu": 2,
    "tree": -1,
    "spectrum": [{"name": "S", "kind": "scalar", "m2": 4, "multiplicity": 1}]
})
print(r["points"][0]["loop_real"])
```

全部数字采用一致的质量单位。$\mu$、背景和费米子质量的量纲为一，m2 的量纲为二，tree 的量纲为四。标量树势可含任意共同加性常数。只在显式谱模式中可省略 tree，此时置零。最多给出 4096 个质量本征值分组。每组的 name 必须唯一，multiplicity 使用正整数，统计负号由程序给出。

## 约定

采用 $\overline{\mathrm{MS}}$ 方案和 Landau 规范，在 $T=0$ 计算

$$
V_1(\phi;\mu)=\frac{1}{64\pi^2}\sum_i n_i m_i^4(\phi)
\left[\ln\frac{m_i^2(\phi)+i0}{\mu^2}-c_i\right].
$$

| kind | 有符号自由度 $n_i$ | $c_i$ |
| --- | --- | --- |
| scalar | 一个实标量为 1，复标量为 2 | $3/2$ |
| fermion | 一个 Majorana 为 −2，一个有色 Dirac 顶夸克为 −12 | $3/2$ |
| vector | 一种有质量矢量为 3，$W^\pm$ 共 6 | $5/6$ |

零质量模式按 $x^2\ln x\to0$ 处理。负标量曲率使用复对数主支，同时记录有符号的 m2、loop_real、loop_imag 和 tachyonic。此时状态为 partial，涉及该点的总势比较留空。程序未人为截断微小负值。靠近 Goldstone 零模时应核查舍入误差。极大层级和接近简并的总势差可能超出双精度的分辨能力。

## Ma 模型的中性背景

cw_ma.json 与经典模块的 rg_ma_one.json 使用同一参数约定。输入 parameters 包含 m1sq、m2sq、lambda1 至 lambda5、g_Y、g_weak、g_color、yt、yN、MN，均为实数。背景列表 backgrounds 最多 256 行。取

$$
H^0=h/\sqrt2,\qquad \eta^0=(e_R+i e_I)/\sqrt2 .
$$

h 对应 $h$，eta 对应 $e_R$，选填字段 eta_im 对应 $e_I$。自耦合项采用 $\lambda_{1,2}/2$。非零 $\lambda_5$ 时只支持两条中性轴各自与 $h$ 的组合，不能同时令 $e_R,e_I$ 非零。纯虚轴可重定相并反转 $\lambda_5$ 符号。记 $e=\sqrt{e_R^2+e_I^2}$，$\lambda'_5$ 为重定相后参数，$L=\lambda_3+\lambda_4+\lambda'_5$，$S=\lambda_3+\lambda_4-\lambda'_5$。

$$
V_0=\frac{m_1^2 h^2+m_2^2 e^2}{2}
+\frac{\lambda_1 h^4+\lambda_2 e^4}{8}+\frac{Lh^2e^2}{4}.
$$

八个实标量涨落分成三组二阶矩阵

$$
\begin{pmatrix}
m_1^2+(f\lambda_1h^2+ke^2)/2 & b h e \\
b h e & m_2^2+(f\lambda_2e^2+kh^2)/2
\end{pmatrix}.
$$

| 组别 | $f$ | $k$ | $b$ | 每个本征值的重数 |
| --- | --- | --- | --- | --- |
| radial | 3 | $L$ | $L$ | 1 |
| phase | 1 | $S$ | $\lambda'_5$ | 1 |
| charged | 1 | $\lambda_3$ | $(\lambda_4+\lambda'_5)/2$ | 2 |

谱中保留 Goldstone 模式。规范场依赖 $h^2+e^2$，光子及胶子在该背景上无质量，故没有直接的一圈势贡献。顶夸克质量平方为 $y_t^2 h^2/2$。另外两个中性费米子模式各按两个自由度计入一圈势。其余 Yukawa 和费米子质量在此示例中关闭。

## 证据范围

points 逐点列出谱和能量。comparison 以第一个背景为基准，对相同尺度和相同参数下的每个后续背景给出势差。相同模式先相减再求和以减少场无关项的干扰。cw_ma.json 中 $h=2,e_R=\pm0.5$ 的总势均约为 $-0.6026573964$，体现了参数选取下的离散对称性。对称相关背景等能本身无法判定真空是否破缺。

固定背景处的势具有规范和有限阶尺度依赖。本任务没有求一圈驻点、比较任意带电及复背景、追踪 RG 轨迹、执行重粒子阈值匹配或计算热历史。complete 表示所给谱在指定背景下完成实值求和。全局真空和 $Z_2$ 判定始终单独保留为 not_established。不能将重整化尺度直接解释为温度。

物理约定参考 [Alvarez 等，Phys. Rev. D 105, 035013 (2022)](https://arxiv.org/abs/2110.04311) 的式 (10) 至 (13)。单元测试还从完整复双重态树势独立计算曲率，核对各块的迹与行列式。

## 跨模块复核

测试 test_generated_ma_rg_consistency 由经典作用量生成 13 条一圈方程，再与独立计算的质量谱核对。因树势未引入真空能坐标，先减去原点的场无关贡献。记 $B_p=16\pi^2\,dp/d\ln\mu$、$G=(9g_2^2+3g_Y^2)/4$，$\Gamma_h=3y_t^2-G$、$\Gamma_e=y_N^2-G$。应满足

$$
\left(\sum_p B_p\partial_p-\Gamma_h h\partial_h-\Gamma_e e\partial_e\right)V_0
=\frac12\sum_i n_i\left[m_i^4(h,e)-m_i^4(0,0)\right].
$$

采用 cw_ma.json 的参数，在 $(h,e_R+i e_I)=(0,0),(2,0.5),(2,0.5i),(3.1,-1.3),(0,-2.8)$ 检查等式。绝对残差要求低于 $10^{-10}$。其中有些点存在负曲率，质量四次幂的恒等式仍可用于核对谱与归一化。该检查无需假设这些点是真空。
