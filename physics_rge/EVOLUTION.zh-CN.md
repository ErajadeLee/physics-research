# 固定有效理论中的重整化群数值演化

[English](EVOLUTION.md)

evolve 以 $t=\ln(\mu/\mu_0)$ 为自变量，按指定归一化求解实多项式常微分方程。执行方向可以从低尺度到高尺度，也可以反向。演化器只需要 Python 与 Physics Core 的符号依赖 SymPy 1.13 或 1.14。方程经过公共多项式解析器后转成稀疏项表，数值计算使用双精度浮点数。

## 示例

在源码根目录执行

~~~powershell
python -m physics_rge evolve --config physics_rge/examples/run_gauge.json
~~~

也可先从场表生成方程。以下示例适用于已安装的 Python 包。

~~~python
import json
from importlib.resources import files
from physics_rge import generate_gauge, attach_system, evolve

def read(name):
    p = files("physics_rge").joinpath("examples", name+".json")
    return json.loads(p.read_text(encoding="utf-8"))

system = generate_gauge(read("gauge_sm"))
config = attach_system(read("run_sm_scales"), system)
result = evolve(config)
print(result["status"], result["final"])
~~~

在 $\mu=100$ 选取演示初值 $(g_3,g_2,g_Y)=(1.2,0.65,0.36)$。所有场均按同一有效理论保留。到同一单位的 $\mu=10^6$，结果依次约为 $0.8135200121$、$0.6045351942$、$0.3801721109$。这个算例没有使用实验数据拟合或计算阈值修正。

一圈单耦合方程 $(4\pi)^2\,dg/dt=b g^3$ 在初值非零且解保持有限时满足

$$
\frac{1}{g^2(\mu)}=\frac{1}{g^2(\mu_0)}-\frac{2 b}{(4\pi)^2}\ln\frac{\mu}{\mu_0}.
$$

上述三条方程的 $b$ 依次为 $-7,-19/6,41/6$。测试检查每个采样点的解析解和反向积分复原初值。

## 输入

| 字段 | 定义 |
| --- | --- |
| real_symbols | 1 至 256 个有序且不同的实变量名 |
| beta | 每个变量的多项式右端项，使用精确整数或算术字符串。若有意固定某个旁观量，显式给出该量的零方程 |
| normalization | 取 (4 pi)^2 d/d ln mu 时右端项需除以 $16\pi^2$。取 d/d ln mu 时直接使用输入。必须明确选择 |
| loop_order | 输入向量的圈阶标签，正整数。不会随此标签再乘其他圈因子 |
| initial | 每个变量的有限实数初值 |
| mu_start、mu_end | 使用相同单位的有限正尺度 |
| samples | 对数等距采样点总数，默认 21，包含两端。两端相同时只返回初值 |
| scales | 代替 samples。严格按演化方向排列的采样尺度，程序自动补齐缺失端点 |
| max_abs | 可选。给所有参数共用的正数上限，或为选定变量分别给出上限 |
| rtol、atol | 相对及绝对局部误差参数，默认 $10^{-8}$ 和 $10^{-11}$ |
| max_step、max_steps | 对数尺度的单步上限和尝试步数上限，默认 0.25 和 100000 |
| max_operations | 数值右端项的工作量上限，默认 20000000。解析每条多项式也使用该上限 |
| model_id、family_id、name、scheme、reference | 可选的来源与约定说明 |

采样总数上限为 10001，同时采样点数乘坐标数不超过 500000。使用 attach_system 接受完整的生成报告时，方程与标识必须与报告一致。

## 误差、终止和范围

独立实现 [Dormand–Prince 5(4) 嵌入式方法](https://doi.org/10.1016/0771-050X(80)90013-3)，以五阶结果更新，按四阶与五阶的差调整步长。各分量分别除以 $\mathrm{atol}+\mathrm{rtol}\max(|y_n|,|y_{n+1}|)$，取最大值判断是否接受。积分步直接截至所需采样时刻。该误差估计不能作为全局误差证明。

- complete 表示已到终点。trajectory 只包含实际到达的指定采样点。final 另存最后接受的状态，可能处在两采样点之间。
- stopped 表示触及用户上限、无法继续推进、达到最大步数或持续非有限。初值已触发上限时原样记为首点。运行途中若发现某一步末端超限，则细分该步并保留最近的安全状态与上限另一侧的试算值。event 记录这两点。
- incomplete 表示必要方程或初值缺失、资源超限或系数超出浮点可表示范围。不会默认补零。
- 非单调轨迹可能在一个步长中先越限再返回，需减小 max_step 复核。数值截止尺度不能直接解释为 Landau 极点。刚性系统、不连续阈值、跨有效理论匹配、复数自动拆分和混合矩阵正定性均不在本计算范围。
