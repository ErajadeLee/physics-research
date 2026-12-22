# Quantum Analysis 0.7.0 · 固定尺度一圈有效势再极小化

[English](RADIATIVE_VACUUM.md)

函数 **radiative_vacuum** 在同一套实标量坐标下，从一个或多个初始背景出发，数值寻找 $V_0+\operatorname{Re}V_1$ 的局部极小候选。每次改变背景均重新计算标量、规范矢量和 Weyl 费米子质量谱。自洽检验覆盖所有涨落模，驻点和一圈曲率检验仅覆盖本次允许变化的坐标。

## 调用

计算需要 Physics Core、NumPy 和 SymPy。可以直接使用此前保存的、完整的 export-rge 作用量报告。下面的项目内例子额外使用 Model Analysis 生成此报告。演示参数来自单态–三重态模型，质量单位为 GeV。

~~~python
import json
from importlib.resources import files
from model_analysis import AnalysisSession
from quantum_analysis.radiative_vacuum import radiative_vacuum

def example(stem):
    file = files("model_analysis").joinpath("examples", stem + ".json")
    return json.loads(file.read_text("utf-8"))

config = example("st_vacuum")
model = AnalysisSession(example("st_symmetry_fields"))
action = model.export_rge(config.pop("binding"))
config.pop("parity")  # 离散对称性单独交给经典分析
for mu in (90, 180):
    report = radiative_vacuum(action, dict(config, scale=mu, tol=1e-9))
    print(mu, report["status"], report["diagnostics"])
    for candidate in report["candidates"]:
        print(candidate["background"], candidate["tachyonic"],
              candidate["curvature_eigenvalues"], candidate["stable"])
~~~

| 输入字段 | 含义 |
| --- | --- |
| parameters | 必填。逐一指定作用量中 real_symbols 的实数值 |
| gauge | 必填。按照规范因子 ID 传入耦合，例如 weak、Y、color。无规范场时使用空字典 |
| starts | 必填。1 到 128 个初始向量，每个向量与 components.fields 等长同序 |
| bounds | 必填。每个坐标对应一个有限的闭区间。上下限相等会冻结该背景坐标，仍计入其涨落 |
| scale | 必填。正数，重整化尺度 $\mu$ |
| field_scale | 可选。数值归一化尺度 $s$，默认取可变坐标的初值绝对值和对应区间宽度十分之一中的最大值 |
| tol、max_iter | 可选。无量纲投影梯度无穷范数容差与每个起点的迭代上限，默认分别为 $10^{-7}$ 和 400 |

至少一个坐标需要可变。树势、耦合、场值与 $\mu$ 必须采用一致的单位。输入点可由经典极小化给出，也可以自行指定。初值本身未被假定为树级真空。

## 计算与判读

零温、Landau 规范、$\overline{\mathrm{MS}}$ 方案。沿用 [固定背景 Coleman–Weinberg 势](COLEMAN_WEINBERG.zh-CN.md) 的公式和复对数主支。每个实标量的有符号自由度为 $+1$，每个 Weyl 模为 $-2$，每个矢量模为 $+3$。零质量按连续极限计入。每个点保留有符号的树级标量曲率和一圈势的虚部。

数值优化使用 $q=\phi/s$ 和 $\Delta\operatorname{Re}V/s^4$。逐模减去参考点贡献以抵消相同常数。投影 BFGS 从每个起点独立搜索。可变坐标触及边界时，扩大区间后重新搜索。对内部驻点，在 $q_i$ 方向用 $4\times10^{-4}\max(1,|q_i|)$ 和一半步长分别计算中心差分 Hessian。输出原质量单位平方下的细网格本征值与两套 Hessian 差矩阵的谱范数。两套网格仅为数值稳定性的交叉检查，无法严格估计截断误差。若尺度跨度很大，应调整 field_scale、容差、单位与起点复核。

| 输出 | 解释 |
| --- | --- |
| starts、candidates | 保留初始点和各搜索终点的树势、质量谱、一圈实部与虚部。potential 为总势实部。通过 start_index 回溯对应初值 |
| shift_from_start、delta_real_from_start | 相对该起点的场位移与总势实部差。若起点或终点有负模式，势差仅为数学诊断 |
| stationary、projected_gradient | 内部驻点判据及无量纲投影梯度。边界极小值不视为驻点 |
| curvature_eigenvalues、curvature_mesh_difference | 所选子空间的一圈总势曲率和网格差，均以质量平方计。不能直接作为极点质量 |
| real_part_minimum、best_real | 实部驻点中，最小曲率高于网格差与 $10^{-8}s^2$ 两者时符合判据。best_real 取其中实部最低者，允许有虚部，仅供诊断 |
| stable、best | 进一步排除所有含负树级标量曲率的终点，保留通过限制子空间检验的候选。没有合格候选时 best 为空 |
| status、diagnostics、probes | 起点或终点有负模式、求解失败、触边、曲率未通过判据时为 partial。迭代中间和差分试探点的负模式单独计数并提示 |

本例固定参数仅改变 $\mu$，用来检查计算对显式对数项的敏感性。取 $\mu=90$ 时，两条轨迹在中性实背景上收敛到 $(h,\eta,\Omega)\simeq(247.80651,0,2.01647)$。取 $\mu=180$ 时，实部极小候选约为 $(231.65264,0,1.77667)$，有三个负树级标量曲率，best 为空。两次计算没有解重整化群方程，无法用来确定 RG 演化中的对称性变化。

有限阶有效势和场坐标依赖规范与尺度。程序没有做 Goldstone 重求和、阈值匹配或有限温度分析。平坦方向，包括未消去的规范轨道，可能导致严格曲率检验无法通过。切片上的数值候选无法证明全场空间稳定性、全局最低点、物理真空选择或离散对称性破缺。
