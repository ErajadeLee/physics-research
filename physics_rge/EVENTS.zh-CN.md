# 对数尺度上的零点与变号

[English](EVENTS.md)

在固定场内容的 RG 轨迹上监测多项式的符号。零点给出检查质量、耦合或稳定性条件的候选尺度。程序不把变号直接解释为真空改变、相变温度、粒子阈值或 Landau 极点。

## 运行

在源码根目录运行以下命令。安装包中也附有同名示例。

```powershell
python -m physics_rge events --config physics_rge/examples/events_linear.json
```

线性示例使用 $dx/d\ln\mu=-1$，初值 $x(1)=1$，在 $\mu=e$ 附近出现一次下降过零。

```python
from physics_rge.events import locate_events
report = locate_events(dict(real_symbols=["x"], beta={"x":-1},
                             normalization="d/d ln mu", loop_order=1, initial={"x":1},
                             mu_start=1, mu_end=10, samples=5, monitors={"root":"x"}))
print(report["status"], report["events"])
```

配置采用 [evolve](EVOLUTION.zh-CN.md) 的全部字段。独立引擎也可用 `attach_system(options, generated_report)` 装配完整方程。`monitors` 为必填字典，每项由标签和实多项式组成。标签以 ASCII 字母起始，后续可用字母、数字、下划线、短横线，总长至多 64。一次监测 1 至 32 项。表达式使用已声明的实变量和精确常数，允许字符串或整数，使用 Core 有界多项式解析器。

| 可选参数 | 默认值 | 含义 |
| --- | ---: | --- |
| `event_log_tol` | $10^{-8}$ | 两端 $\ln\mu$ 的最大差，范围 $10^{-14}$ 至 1 |
| `max_events` | 128 | 最多处理的候选数，上限 2048 |
| `max_refinements` | 2048 | 所有候选共享的中点积分次数，上限 20000 |
| `max_event_operations` | 20000000 | 监测量和附加积分计算量的合计预算，上限 500000000 |

## 结果解释

- `evolution` 完整保存原始演化结果。扫描按实际行进的顺序进行，包括提前停止时最后记录的有效点。禁止外推到未抵达区间。`status` 通常沿用原始状态，事件细化遇到预算或数值问题时返回 `incomplete`。`statistics.detected` 记录完成采样检查后发现的候选数。`searched_through` 给出可用轨迹的末端。
- `kind=crossing` 表示相邻样本异号。反复平分对数尺度区间，每次从当前区间起点调用原有自适应积分器，复用已解析的方程和原归一化。`status=located` 表示数值括区达到目标宽度或遇到浮点零值。`unresolved` 仅保留中断时的当前区间。
- `sample_zero` 与 `zero_run` 分别对应一个和多个连续采样零值。`observed` 只表明采样点恰为浮点零，不能推断整个区间严格为零。每段连续零值合并一次。
- 每个事件含名称 `name`、按轨迹方向排列的尺度区间 `bracket`、两端的 `monitor_values`、对数宽度 `log_width`。`mu` 与 `values` 选取绝对残差较小的端点，`residual` 为带符号的实残差。连续零值报告第一个点。`direction` 沿实际积分方向，上升为 1，下降为 -1，无法判断或仅接触为 0。
- `complete` 指按采样约定完成检查。切触零点、同一采样区间的偶数次穿越可能全部遗漏。单一区间内的多个奇数次穿越也可能只得到一个候选。需要加密 `samples` 或 `scales`，并收紧 `rtol`、`atol` 独立复核。`max_step` 控制积分步长，事件扫描使用输出样本。数值括区宽度无法给出真实根的严格误差界，尤其在导数接近零时。

## Ma 模型示例

```powershell
$m = "model_analysis/examples/ma_symmetry_fields.json"
$a = python -m model_analysis export-rge --model $m --config model_analysis/examples/rg_ma_one.json | ConvertFrom-Json
$b = python -m physics_rge matter --action $a.report_json | ConvertFrom-Json
python -m physics_rge events --config physics_rge/examples/events_ma_one.json --system $b.report_json
```

示例在 GeV 单位制给出一组算法测试初值。$m_1^2<0$、$\lambda_1>0$ 时，惰性驻点的树级背景满足 $v^2/2=-m_1^2/\lambda_1$。若实 $\lambda_5>0$ 且 $\lambda_4-\lambda_5<0$，较轻的中性惰性标量在此背景的曲率为

$$m_{\eta,I}^2=m_2^2-(\lambda_3+\lambda_4-\lambda_5)m_1^2/\lambda_1.$$

脚本监测 $m_2^2$ 和 $\lambda_1m_{\eta,I}^2$。前者在约 $8.73$ TeV 变号，后者在约 $15.90$ TeV 变号。两者的尺度均为重整化尺度。对其他参数点需重新核对驻点、分支及各方向的曲率。全局真空判定需要比较竞争极小值，有限温热历史还需独立的有效势和热修正。
