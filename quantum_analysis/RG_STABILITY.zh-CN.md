# Quantum Analysis 0.5.0 · 参数关系的 RG 稳定性

[English](RG_STABILITY.md)

本命令委托 Physics RGE 0.1.0 计算。保留 0.4.0 的命令、输入及输出字段。用 `--system` 可以接收独立引擎的完整生成报告。请在项目根目录使用 `python -m pip install .` 安装联合发行版。

## 用途

给定固定基底下的实参数、参数之间的多项式等式，以及同一有效理论中的多项式 β 函数，检查 RG 流能否保持这些关系。典型问题包括质量简并、耦合为零、Yukawa 矩阵的纹理零，以及复耦合的实部或虚部约束。

这个任务需要 SymPy 1.13 或 1.14。其他反常任务可独立运行。程序直接使用给定的 β 函数，未从作用量推导它们。它也不处理阈值匹配、自动变换基底、数值跑动或全阶辐射保护。

## 复算两个物理案例

在源码根目录运行以下命令。

```powershell
python -m quantum_analysis rg-stability --config quantum_analysis/examples/rg_ma_lambda5.json
python -m quantum_analysis rg-stability --config quantum_analysis/examples/rg_ma_lambda4.json
```

安装 wheel 后也可用 Python 读取包内案例。

```python
import json
from importlib.resources import files
from quantum_analysis import analyze_rg_stability

for name in ("lambda5", "lambda4"):
    path = files("quantum_analysis").joinpath("examples", f"rg_ma_{name}.json")
    config = json.loads(path.read_text(encoding="utf-8"))
    result = analyze_rg_stability(config)
    print(name, result["status"], result["checks"][0]["remainder"])
    print(result["counterexample"])
```

两个输入采用 [Merle 和 Platscher 的附录 A，式 (A-4d) 和 (A-4e)](https://arxiv.org/pdf/1507.06314#page=36)，其归一化为 $D=(4\pi)^2 d/d\ln\mu$。在这两个示例中 $\lambda_5$ 取实数，$g_1$ 沿用论文的弱超荷归一化。$T,T_\nu,T_{\nu e}$ 分别代表论文中的 Yukawa 迹组合。计算时将它们作为旁观参数处理。

| 关系 | 该关系下的方向导数 | 检验结论 |
| --- | --- | --- |
| $\lambda_5=0$ | $0$ | 给定一圈流保持该关系 |
| $\lambda_4=0$ | $8\lambda_5^2+3g_1^2g_2^2+4T_{\nu e}$ | 存在实点反例 |

两例使用同一组精确坐标。取 $\lambda_1=\lambda_2=g_1=g_2=1$，其余输入为零。可取所有 Yukawa 矩阵为零来实现这三个零迹。此时 $D\lambda_4=3$，已经足以排除整个 $\lambda_4=0$ 超平面在给定流下保持不变。该构造仅用于验证方程，没有拟合实验数据。

## 如何输入新的参数关系

复参数 $z=x+iy$ 可用两个实坐标表示。例如 $\beta_z=(a+ib)z$。同时令 $x=y=0$ 会得到封闭理想，只令 $y=0$ 一般不能保持该条件。

```python
from quantum_analysis import analyze_rg_stability

config = {
    "real_symbols": ["x", "y", "a", "b"],
    "relations": ["x", "y"],
    "beta": {"x": "a*x-b*y", "y": "a*y+b*x"},
    "loop_order": 1,
}
assert analyze_rg_stability(config)["status"] == "closed"
config["relations"] = ["y"]
assert analyze_rg_stability(config)["status"] == "violated"
```

| 字段 | 含义 |
| --- | --- |
| `real_symbols` | 有序且不重复的实参数名。复参数须拆成实部和虚部。 |
| `relations` | 非空多项式列表。每项等于零，等式 $u=v$ 写为 `"u-v"`。所有条件同时施加。 |
| `beta` | 参数名到 β 多项式的映射。关系中出现的每个变量都要给出相应分量。若某个量已知恒定，请显式给出零。仅在 β 表达式中出现的旁观参数可省略自身 β。 |
| `loop_order` | 正整数，标记本次输入流的圈阶。程序按给出的单个向量场检验，不自动拆分不同微扰阶。 |
| `witnesses` | 可选的精确实点列表，每个点需包含全部坐标。程序先回代原始条件，再检查导数。未满足全部关系的实点仅产生诊断。 |
| `name`、`scheme`、`normalization`、`reference` | 可选的来源与约定记录。输入者应确保所有分量的归一化、参数含义和方案一致。 |
| `model_id`、`family_id`、`relations_id` | 可选的模型、参数族及关系标识。关系标识绑定模型、参数族、有序变量和输入方程。另用 `configuration_sha256` 记录含 β 函数在内的整份配置。 |
| `max_degree`、`max_terms`、`max_operations`、`max_points` | 默认依次为 32、5000、200000、128。它们限制多项式次数、项数、代数操作及试探点数。 |

表达式使用整数、已声明的变量、四则运算、非负整数幂 `**` 和非负有理常数的平方根 `sqrt`。分母必须是非零常数。小数请写成分数，例如 `"1/2"`。共同的非零常数因子可以从所有 β 分量中同时提出，结论不受影响，点上导数值按实际输入的归一化返回。

在命令行可用 `--relations path.json` 单独传入共享约束记录。β 配置中省去对应字段即可。两份材料有冲突或标识不符会报错。标识只检查数据一致性，无法验证提供的 β 函数与物理模型相符。若改变约束，需重新导出对应记录。

## 判据与证据

对参数 $g_i$ 和生成元 $f_a$，记 $I=\langle f_1,\dots,f_k\rangle$。Physics Core 计算每个生成元的方向导数，并以整个理想的 Gröbner 基约化。

$$
D_\beta f_a=\sum_i \beta_i\frac{\partial f_a}{\partial g_i}.
$$

如果余式全部为零，便有 $D_\beta f_a=\sum_b h_{ab} f_b$，其中 $h_{ab}$ 为多项式。沿 RG 轨迹，关系向量满足齐次线性微分方程。因此只要初值满足全部关系，在解存在的区间内它们就始终成立。若找到一个满足所有方程而至少一个方向导数非零的实点，该点处的轨迹会离开约束集。

| `status` | `invariant` | 判据 |
| --- | --- | --- |
| `closed` | `true` | 理想封闭，且有满足全部关系的实点。 |
| `violated` | `false` | 给出约束集上的精确反例和各方向导数。 |
| `empty` | `null` | 已证明没有共同实解。 |
| `undetermined` | `null` | 实点存在性未定，或有非零余式但没有实点反例。 |
| `incomplete` | `null` | 缺少所需 β 分量或计算超限。 |

`checks` 逐项列出关系、导数、余式和理想成员判定。`ideal_closed` 仅表示给定普通理想是否封闭。`witness` 是满足全部关系的点，`counterexample` 另含反例坐标和按输入顺序排列的导数值。`complete` 表示本次问题已有确定结论，包含空集结论。错误的表达式或未知输入字段会直接报错。

例如取 $I=\langle x^2,y^2\rangle$，$\beta_x=y,\ \beta_y=0$。导数 $2xy$ 在此理想中的余式非零，但实解只有原点，原点实际保持不变。若改成 $\beta_x=1$，原点会离开实解集，在该点 $D_\beta(x^2)$ 仍然为零。当前一阶判据对这两例都返回 `undetermined`，以免给出未经证明的稳定或破坏结论。
