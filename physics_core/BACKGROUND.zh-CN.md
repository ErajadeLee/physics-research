# 实标量背景上的经典谱

[English](BACKGROUND.md)

在固定参数点，Physics Core 将规范化的分量作用量编译成可重复调用的数值函数。该功能依赖 NumPy 和 SymPy。模型定义与作用量导出由上游程序负责，计算谱时可直接使用已有的完整 `export-rge` 报告，无需安装导出程序。

## 调用

下面的示例在 Physics Suite 源码目录运行。SM 示例只打开顶夸克 Yukawa 耦合，数值用于检验归一化。

```python
import json
from pathlib import Path
from model_analysis import AnalysisSession
from physics_core.background import BackgroundAction, background_spectrum

def example(name):
    path = Path("model_analysis/examples") / (name + ".json")
    return json.loads(path.read_text(encoding="utf-8"))

action = AnalysisSession(example("sm_fields")).export_rge(example("rg_sm_top"))
parameters = {"m2": -25, "lam": 0.25, "yt": 0.8}
gauge = {"color": 1.1, "weak": 0.6, "Y": 0.4}
x = [0, 10, 0, 0]
report = background_spectrum(action, dict(parameters=parameters, gauge=gauge, background=x))
evaluator = BackgroundAction(action, parameters, gauge)
origin = evaluator.spectrum([0, 0, 0, 0])
```

在这个点，标量有三个零模和一个质量平方为 50 的模，矢量有九个零模、两个质量平方为 9 的模和一个质量平方为 13 的模。45 个左手 Weyl 分量中，六个质量平方为 32，包含顶夸克的三重颜色和每个 Dirac 费米子的两个 Weyl 分量。原点的四个标量质量平方均为 −25。

## 输入与输出

- 首先检查报告完整性以及 `model_id`、`family_id`、`action_id` 的一致性。参数字典必须覆盖 `components.real_symbols` 中的名称，规范耦合字典必须覆盖 `components.scalar_generators` 中的因子 ID，包括在标量上平凡作用的因子。两个字典均拒绝未知键。所有数值输入须为有限实数。
- 背景顺序与 `components.fields` 一致。使用正则归一化的实坐标，输入场值时需计入原复场定义中的归一化。量纲由调用方统一。若场的单位为 GeV，则势、梯度、Hessian 的单位依次为 GeV⁴、GeV³、GeV²。
- `potential(x)`、`gradient(x)`、`hessian(x)` 分别计算树级势及其一、二阶导数。导数通过单项式因子求得，在坐标为零时也无需除以该坐标。`scalar_terms` 给出固定参数后非零的幂次数组和数值系数。
- `generators` 的形状为生成元数 × 坐标数 × 坐标数。先按规范化模型中连续规范群的顺序排列，再按各因子的导出基底排列。`tangents(x)` 的每一列是未乘耦合的 $T_a x$。即使耦合取零，仍能据此分析轨道。
- `spectrum(x)` 返回从小到大排列的三组质量平方，保留所有重数。`background_spectrum` 同时返回场名、背景、势、梯度、Hessian 和报告身份标识。

| 数组 | 计算方法 | 每项表示 |
|---|---|---|
| `scalar_m2` | 树级 Hessian 的实特征值，保留负号 | 一个实标量 |
| `weyl_m2` | 复对称质量矩阵 $M(x)$ 的奇异值平方 | 一个左手 Weyl 分量 |
| `vector_m2` | 列向量为 $g_a T_a x$ 的矩阵 $Z$ 的奇异值平方，补足至 $Z^T Z$ 的维度 | 一个规范生成元 |

## 范围

支持 1 至 24 个实标量坐标、至多 128 个 Weyl 分量、256 个物质场参数及 256 个连续规范生成元。支持场次数为 1 至 4 的势和至多一次的 Weyl 质量多项式。按 Physics Core 有界实多项式语法读取系数，总次数上限为 6。计算使用双精度，在简并谱附近应按物理量级检验小特征值。

程序核对分量格式和摘要，调用方仍须保证导出的模型满足相应的规范对称性和动力学约定。这里沿用导出器的正则动能和无多重 Abelian 动能混合约定，势中省略与背景无关的真空能。背景可以偏离驻点，标量曲率包含规范轨道方向。质量平方清单本身不能确定物理极点质量、真空稳定性或自发破缺。
