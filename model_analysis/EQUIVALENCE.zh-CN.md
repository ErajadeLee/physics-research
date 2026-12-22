# Model Analysis 0.14.0 · 模型等价性

[English](EQUIVALENCE.md)

`equivalence` 支持两种问题。给出两张独立场表时，程序判断声明的结构能否通过重命名和重排互相对应。再给出两个精确参数点时，程序比较两个经典局域作用量的分量多项式，并尝试构造显式换基。

## 运行

在源码根目录运行。结构比较只需 Physics Core 和 Model Analysis。作用量比较另需 SymPy 1.13 或 1.14。

```powershell
python -m model_analysis equivalence --model model_analysis/examples/equivalence_left.json --right-model model_analysis/examples/equivalence_right.json
python -m model_analysis equivalence --model model_analysis/examples/equivalence_left.json --right-model model_analysis/examples/equivalence_right.json --equivalence-config model_analysis/examples/equivalence_config.json
```

两例均得到 `status=complete` 和 `verdict=equivalent`。先读 `mode` 识别问题，再读 `verdict` 和 `reason` 确认结论，`witness` 给出可复核的映射。一个 `model_id` 表示特定场表输入。这里允许两个 ID 不同。

| 判定 | 含义 |
| --- | --- |
| `equivalent` | 已找到满足当前比较要求的显式映射 |
| `inequivalent` | 已证明在声明的比较范围内不等价，证据为不存在结构同构或存在不同的张量范数 |
| `undetermined` 且 `complete` | 已完成指定的有限搜索，仍无法判定。给定变换失败时可检查 `first_rejection` |
| `undetermined` 且 `partial` | 超过预算、编译不完整或无法严格化简。详见 `diagnostics` |

## Python 调用

```python
from physics_core import Model, ParameterPoint, read_model_document
from model_analysis import AnalysisSession
from model_analysis.equivalence import compare_models

base = "model_analysis/examples/equivalence_"
a = AnalysisSession(Model.from_file(base + "left.json"))
b = AnalysisSession(Model.from_file(base + "right.json"))
cfg = read_model_document(base + "config.json")
cfg["left"] = ParameterPoint(a.model, cfg["left"])
cfg["right"] = ParameterPoint(b.model, cfg["right"])
result = compare_models(a, b, cfg)
print(result["verdict"], result["witness"])
```

两个输入分别接受原始场表、Physics Core 的 `Model` 或 `AnalysisSession`。会话可以复用已编译的拉格朗日量。参数点依据各自的场表和算符编号解释，程序同时记录两个模型、两个基底和两个参数点的标识。

## 输入约定

| 配置 | 语义 |
| --- | --- |
| `group_map` | 可选。指定全部群因子的左 ID 到右 ID 一一映射 |
| `field_map` | 可选。指定全部场的左 ID 到右 ID 一一映射，Dirac 场使用规范化后的两个 Weyl 载体 |
| `left`、`right` | 同时给出时进入作用量模式。每侧接受 `parameters`、`matrices`、`unspecified`。参数和矩阵使用该侧 `flavour` 命令相同的精确数语法 |
| `rotations` | 可选。对左表中具有相同表示的味空间给出酉矩阵或实正交矩阵。键为该块第一个场的 ID。作用顺序为先换基，随后重命名和重排到右表 |

字典形式的参数点默认 `unspecified="error"`，要求给出所有局域物质耦合。如需将未给定系数全部置零，请显式使用 `"zero"`。传入 `ParameterPoint` 对象时也应显式选择 `"error"` 或 `"zero"`。本命令只处理固定的精确参数值，拒绝独立未定系数和浮点近似。

默认自动搜索群因子与场的重命名。未指定 `rotations` 和 `field_map` 时还会尝试各个场内部的味置换。`--max-mappings` 默认 256，限制尝试的映射数。若一组群映射下不存在场双射，该次失败也计入。`--max-operations` 限制额外的基变换和多项式比较。作用量编译另受表示维数、单项式数和张量规模等参数限制。

## 带电复标量算例

左侧是带相同电荷的两个复标量，右侧同时改变了场名和群因子名。两个质量平方矩阵分别为

$$
M_L^2=\begin{pmatrix}1&0\\0&3\end{pmatrix},\qquad
M_R^2=\begin{pmatrix}2&-i\\i&2\end{pmatrix}.
$$

令 $S=U T$，取

$$
U=\frac{1}{\sqrt{2}}\begin{pmatrix}1&i\\i&1\end{pmatrix}.
$$

程序在原始分量作用量中对 $S$ 使用 $U$，对 $S^*$ 使用 $U^*$，验证 $U^\dagger M_L^2U=M_R^2$。其余局域物质耦合由示例显式设为零。四个非零单项式的残差均为零。去掉配置中的 `rotations` 后，仅靠置换无法找出这个变换，结论为 `undetermined`。

## 计算依据和适用范围

- 规范化场表保留时空约定、群类型与角色、声明的群全局形式、规范荷归一化、有限群表、Lorentz 表示、统计性、实性、正则维数和每个场的味重数。模型名称、来源、备注及作为查询用的 `interactions` 不进入结构判定。Dirac 来源标记在展开后只作记录。
- 本版保持场的分组方式。例如一条双味场记录和两条单味场记录在该结构定义下不相同。声明不同的中心商、群表示自同构、不同 U(1) 归一化、场与共轭的实线性混合均未纳入搜索。因此结构不等价结论限于这里声明的约定。
- 作用量比较采用规范味动能、同一套规范参数和真空能的假设。群因子重排时同步交换各张量内部指标。Weyl 场按目标表重新排序，并保留 Grassmann 符号。可比较完整编译出的四维可重整局域物质项，包括共轭项。未比较破缺真空、量子修正或广义 CP。
- 程序对每个多项式次数 $d$ 计算加权平方范数 $N_d=\sum_{m:\deg m=d}|c_m|^2\prod_j n_j(m)!$。这里 $c_m$ 是按分量规范排序并合并后的系数，$n_j(m)$ 是同一分量在单项式中的重复次数。交换对称的玻色指标合并后需要阶乘权重，重复的同一 Grassmann 分量已消失。这是固定分量坐标下对称张量与外代数的诱导范数，在允许的味酉变换、实正交变换和指标置换下保持不变。某一阶不同即可排除等价。全部相同仍需逐项核对，不能单凭范数相同确认等价。
- 对无穷多连续换基未做穷举。已验证的具体换基给出充分证据。找不到换基且没有独立反证时，程序保留未判定结论。
