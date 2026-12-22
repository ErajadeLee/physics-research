# 单态–三重态模型的可复核示例

[English](ST_POINT.md) · [模型分析](README.zh-CN.md)

场表取自 `examples/st_symmetry_fields.json`，数值点为 `examples/st_vacuum.json`。所有有量纲的量采用 GeV 及其幂。这是计算示例，未拟合实验数据。它包含一个奇宇称 Weyl 单态 $N$、一个奇宇称 Weyl 三重态 $\Sigma$、一个奇宇称复双重态 $\eta$ 和一个偶宇称实三重态 $\Omega$。标准模型 Yukawa 只保留顶夸克。$N$ 和 $\Sigma$ 只与第一代轻子及 $\eta$ 耦合，另有 $N\Sigma\Omega$ 耦合。所有未列入 `binding.parameters` 的算符系数都置为零。

## 输入与坐标

```python
import json
from importlib.resources import files
from model_analysis.export_rge import export_rge
from model_analysis.component_vacuum import component_vacuum
from quantum_analysis.radiative_vacuum import radiative_vacuum

def example(name):
    return json.loads(files("model_analysis").joinpath("examples", name+".json").read_text("utf8"))

point = example("st_vacuum")
action = export_rge(example("st_symmetry_fields"), point["binding"])
cfg = {k: point[k] for k in ("parameters", "gauge", "starts", "bounds")}
tree = component_vacuum(action, dict(cfg, parity=point["parity"]))
loop = radiative_vacuum(action, dict(cfg, scale=point["scale"]))
control = radiative_vacuum(action, dict(cfg, scale=2*point["scale"]))
```

`action` 只需生成一次。复双重态各占四个实坐标，按带电和中性分量的实部、再按两者的虚部排列。实三重态占后三个坐标。两个起点取 $(h,r,w)=(246,0,2)$ 和 $(290,50,-4)$。优化坐标是从零编号的 $x_1=h=\sqrt2\,\mathrm{Re}\,\Phi^0$、$x_5=r=\sqrt2\,\mathrm{Re}\,\eta^0$、$x_9=w=\Omega^0$。其余八个坐标在搜索时固定为零。完整背景谱含 11 个实标量、49 个 Weyl 分量和 12 个规范场，包括零质量模。

中性实切片的势为

$$
\begin{aligned}
4V={}&2(m_H^2h^2+m_E^2r^2+m_O^2w^2)+\lambda_Hh^4+\lambda_Er^4+\lambda_Ow^4\\
&+(\lambda_3+\lambda_4+\lambda_5)h^2r^2
  +\lambda_{HO}h^2w^2+\lambda_{EO}r^2w^2-a_Hh^2w-a_Er^2w .
\end{aligned}
$$

这里采用 $\lambda_H h^4/4$ 的归一化。三次耦合在本场表中对应 $c_{V,4}=-\sqrt2 a_H$ 与 $c_{V,5}=-\sqrt2 a_E$。一圈势使用分量作用量生成的完整背景谱。输入文件中的系数编号只适用于本场表。

## 此数值点的全空间树级证明

以下推导独立于数值优化器。令 $h^2=2\Phi^\dagger\Phi$、$r^2=2\eta^\dagger\eta$、$w=\|\Omega\|$，三者非负。两个双重态的复内积满足 $|2\Phi^\dagger\eta|^2\le h^2r^2$。三次项涉及的双重态伴随向量长度分别是 $h^2,r^2$。由 Cauchy–Schwarz 不等式，任意方向的 $4V$ 都不小于上式将 $\lambda_5$ 换成 $-|\lambda_5|$ 后的值。这里使用了 $a_H,a_E>0$ 和 $\lambda_4-|\lambda_5|<0$。在 $r=0$ 时可同时取到下界。

- $\lambda_E>0$ 且 $\lambda_3+\lambda_4-|\lambda_5|=0.05999>0$。
- $m_E^2+\lambda_{EO}w^2/2-a_Ew/2\ge m_E^2-a_E^2/(8\lambda_{EO})=44060.9375\,\mathrm{GeV}^2>0$。

所以全局最低点必须有 $r=0$。令 $k=\lambda_{HO}$ 及 $B(w)=m_H^2+kw^2/2-a_Hw/2$。消去 $h^2=\max(0,-B/\lambda_H)$ 后得到

$$
F(w)=m_O^2w^2/2+\lambda_Ow^4/4-\min(B,0)^2/(4\lambda_H).
$$

$F'$ 在 $B=0$ 处连续。$B\ge0$ 的开区间内 $F''\ge m_O^2$。$B<0$ 时 $(B')^2=2k(B-m_H^2)+a_H^2/4$，因此

$$
F''(w)\ge m_O^2-\frac{a_H^2/4-2km_H^2}{2\lambda_H}
>85192\,\mathrm{GeV}^2.
$$

于是 $F$ 严格凸。代入参数恰有 $F'(2)=0$ 且 $h=246$。全局最低值为 $-117927590.516\,\mathrm{GeV}^4$，取到下界的中性代表保持 $Z_2$。规范轨道维数为 3，剩余连续规范群维数为 9。树级 Hessian 有三个规范零模，最小非零本征值约 $15585.3012\,\mathrm{GeV}^2$。`tests/test_st_point19.py` 用精确多项式核对完整实分量势、上述不等式和驻点条件，并另用解析质量谱核对若干背景。一般数值优化器仍按局部搜索报告，`global_certified` 不会自动读取本例的手工证明。

## 一圈检验与限制

采用零温 Landau 规范和 $\overline{\mathrm{MS}}$ 约定。两次计算保持参数点不变，只改变对数中的尺度。这是固定参数的敏感性检验，没有进行 RG 演化。

| $\mu$（GeV） | $h$（GeV） | $r$（GeV） | $w$（GeV） | 候选背景上的最小树级标量 $m^2$（GeV²） | 判定 |
|---:|---:|---:|---:|---:|---|
| 90 | 247.8065 | 约 0 | 2.01647 | +114.80 | 中性切片内的局部候选 |
| 180 | 231.6526 | 约 0 | 1.77667 | −882.73 | 三个负模，仅保留实部延拓诊断 |

90 GeV 的候选在终点没有负模，搜索过程中仍可能探测到负模。180 GeV 时 `best` 为空，应单独查看 `best_real` 和虚部。表中曲率来自候选背景的树级 Hessian，一圈实部的切片曲率另见 `curvature_eigenvalues`。没有完成全场空间的一圈最低点证明、Goldstone 重求和、阈值匹配或热演化。不能用这两行断言发生了物理相变或一圈 $Z_2$ 破缺。
