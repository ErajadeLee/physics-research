# 分段重整化群演化与显式阈值匹配

[English](THRESHOLDS.md)

可以给出一列依次适用的有效理论，在每个指定尺度停止演化，把前一段的末态代入匹配式，再用新理论的参数和 β 函数继续。程序支持升尺度和降尺度。方向改变时需要重新给出适用的匹配式，消去重场后的映射一般不可逆。

## 运行

安装 Physics RGE 及其符号计算依赖后，读取包内示例。

```python
import json
from importlib.resources import files
from physics_rge.thresholds import evolve_thresholds

source = files("physics_rge").joinpath("examples", "thresholds_demo.json")
report = evolve_thresholds(json.loads(source.read_text("utf-8")))
print(report["status"], report["final"])
for m in report["matches"]:
    print(m["mu"], m["source"], m["target"], m["before"], m["after"])
```

## 输入规则

- `mu_start`、`initial` 分别指定起点和第一段的全部实参数。`regimes` 给出 2 至 32 段。每段需有唯一的 `name` 和正的 `mu_end`。从起点到所有终点严格同向，前一段的终点就是后一段的起点。
- 每段按 [演化接口](EVOLUTION.zh-CN.md) 给出 `real_symbols`、`beta`、`normalization`、`loop_order`，或通过 `system` 嵌入完整的 `gauge` 或 `matter` 生成报告。引擎校验生成报告的完整状态、`system_id` 和重复字段的一致性。每段可分别选择采样、步长、误差控制、绝对值上限和[事件监测](EVENTS.zh-CN.md)。
- 从第二段起，每段都需要 `match`。键必须恰好覆盖该段实参数。所有右端同时使用上一段的末态，保留同名量也要显式写出恒等映射。表达式使用整数或 Core 的实多项式字符串，例如 `"(x-y)/sqrt(2)"`。
- 有理式用 `{"numerator":"y**2","denominator":"M","min_abs_denominator":1e-10}` 表示。分子与分母分别按实多项式解析。保护值默认为零，分母绝对值小于或等于该值就中断匹配。建议按量纲和精度设置保护值。每个阈值的稀疏多项式求值预算为 100000。显式公式不额外乘圈因子。
- 输入各段应采用统一单位。阈值尺度、有效场内容、基底、算符归一化、匹配精度、维数和重整化方案均由调用者确定。程序没有自动确定重场退耦尺度、生成 Wilson 系数或验证 EFT 的适用性。

## 复矩阵算例

`thresholds_demo.json` 采用便于解析复核的简化流。令 $D=(4\pi)^2d/d\ln\mu$。从 $10^5$ GeV 起，复 $2\times2$ 矩阵的八个实坐标满足 $DY=YY^\dagger Y$，重质量固定。第一段末以列向量 $Y_1,Y_2$ 构造正交归一的复线性组合，提取重模 $h=(Y_1+iY_2)/\sqrt2$ 和保留的轻模 $\ell=(Y_1-iY_2)/\sqrt2$。

| 尺度 | 操作 |
| --- | --- |
| $10^4$ GeV | 输入 $M_H=10^4$ GeV，匹配 $K=hh^T/M_H$，下一段取 $D\ell=(\ell^\dagger\ell)\ell$，$DK=0$ |
| $10^3$ GeV | 输入 $M_L=10^3$ GeV，匹配 $K\mapsto K+\ell\ell^T/M_L$，随后 $DK=0$ |
| $10^2$ GeV | 输出复对称矩阵的六个独立实坐标 |

此处列组合是预先指定的基底变换，$M_H,M_L$ 是对应的质量本征值。示例采用转置构造复对称矩阵，演化则用厄米共轭。所选流忽略规范项、其他物质耦合和 $K$ 的运行，仅用于验证程序。解析复核可令 $t=\ln(\mu/\mu_0)/(4\pi)^2$，使用 $Y(t)=(1-2tY_0Y_0^\dagger)^{-1/2}Y_0$。示例末端 $K_{12}\simeq(1.14585-1.52602i)\times10^{-4}\,\mathrm{GeV}^{-1}$。第一段 $\mathrm{Re}(Y_{11})=0.398$ 的事件约在 $12960.43$ GeV，独立于用户指定的两处匹配。

## 读取结果

`stages` 按顺序保留每段 `result` 和使用的 `system_id`。`matches` 记录匹配式及阈值两侧的参数，`events` 保留段名。相邻段之间的跳跃不会产生插值零点，两侧恰为零的事件仍分别记在各自段中。未采样的切触和多次过零可能遗漏。`final` 包含最后记录的尺度、参数及段名。

只有各段和全部匹配完成时，`complete` 才为真。积分提前停止、事件预算耗尽或数值匹配失败都会终止后续步骤。请检查 `reason`、`diagnostics` 和末段记录。积分误差控制针对局部步进，未传播理论截断和阈值匹配的不确定性。
