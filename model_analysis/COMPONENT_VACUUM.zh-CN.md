# 由经典作用量搜索多标量真空

[English](COMPONENT_VACUUM.md) · [模型分析](README.zh-CN.md)

`component-vacuum` 接受 `export-rge` 导出的完整作用量。它使用 Physics Core 的解析梯度、Hessian 和多起点优化器。整个计算只涉及经典标量势与规范生成元。需要 NumPy 和 SymPy。

## 用单态–三重态示例运行

```python
from importlib.resources import files
import json
from model_analysis import AnalysisSession
from model_analysis.component_vacuum import component_vacuum

def example(name):
    path = files("model_analysis").joinpath("examples", name + ".json")
    return json.loads(path.read_text("utf8"))

point = example("st_vacuum")
action = AnalysisSession(example("st_symmetry_fields")).export_rge(point.pop("binding"))
point.pop("scale")  # 经典势不使用一圈计算的重整化尺度
result = component_vacuum(action, point)
print(result["status"], result["diagnostics"])
if result["best"]:
    candidate = result["best"]
    print(candidate["background"], candidate["potential"], candidate["parity"])
```

已分别保存作用量和经典配置时，可运行以下命令。

```powershell
python -m model_analysis component-vacuum --action action.json --config config.json
```

## 参数和搜索范围

| 配置项 | 约定 |
|---|---|
| `parameters` | 为 `components.real_symbols` 中的每个符号给出实数 |
| `gauge` | 以连续规范因子的 ID 为键，例如 `weak` 和 `Y`。规范轨道维数按生成元计算，不受耦合常数大小影响 |
| `starts` | 一个或多个完整实背景，坐标顺序与 `components.fields` 相同。可用导出结果的 `coordinates` 核对所属多重态 |
| `bounds` | 每个坐标的有限上下限。两端相同会固定该分量。所有起点均须位于搜索范围内 |
| `parity` | 可选。每个实坐标上的符号 +1 或 −1，须保持数值点的标量势不变并与规范生成元对易 |
| `tol` | 默认 $10^{-7}$，控制驻点、曲率、秩和对称性诊断。接近分界时应调整精度复核 |
| `max_iter` | 每个起点最多迭代 400 次，可显式调整 |

默认算例采用 GeV。11 个实标量坐标中只允许中性实分量 $h,r,w$ 变化。两组起点都收敛到 $(246,0,2)$ GeV，势约为 $-1.1792759\times10^8$ GeV$^4$。三个零模与规范轨道的维数相符，九个连续规范生成元保持背景不变。该示例的标量 $Z_2$ 保持。

## 如何解读结果

`candidates` 记录每次搜索的终点并保留起点编号。不同起点可能收敛到同一真空或同一轨道。`best` 是通过全部驻点和曲率检验的候选中势能最低者。没有候选通过时返回 `null`。搜索使用多起点局部优化，`global_certified` 始终为假。即使所有搜索都顺利完成，也应单独检验势在无穷远处的有界性。

- `converged` 表示盒约束下的投影梯度达到优化容差。内部用 $s=\max(1,\max|x_{\rm start}|)$ 将背景和势分别除以 $s$ 和 $s^4$。输出均已还原单位。
- `stationary` 要求完整梯度通过检验，包含全部固定分量。第 $i$ 项按 $\max(1,\sum_j |H_{ij}|\max(1,|x_j|))$ 归一化。位于边界并且全空间梯度非零的终点会被排除。
- `stable` 表示驻点的 Hessian 在各自误差内半正定。曲率阈值 `mass_squared_tolerances` 与 `scalar_m2` 逐项对应。将 $H=H_0+H_1+H_2$ 按背景次数分解，对单位本征向量 $u$ 用 $|u|^T (|H_0|+|H_1|+|H_2|)|u|$ 估计局部质量平方尺度，下限取 1。这样无关的重场不会掩盖轻场的负曲率。
- `gauge_orbit_dimension` 为列向量 $T_a x$ 的数值秩。`unbroken_gauge_dimension` 给出规范代数的剩余维数。驻点的 `non_gauge_zero_modes` 记录零模数与轨道维数之差，无法一致计数时返回 `null`。额外零模需要更高阶检验，可能是平坦方向或高阶不稳定方向。
- `parity` 只诊断给定标量变换在该背景上的实现。它不检验费米子 Yukawa 项或离散反常。直接保持或找到规范补偿时 `preserved` 附数值残差。补偿按 `steps` 顺序作用，生成元编号从 0 起，沿模型中连续规范群的顺序排列。每一步为 $\exp(k\pi T_a)$，其中 $k$ 由 `angle_over_pi` 给出。这覆盖常用 SU(2) 中心变换及部分带电轨道。
- 对连通规范群，若存在非零的奇宇称规范不变量 $x_{-}^{T} W (x_{+},1)^T$，程序返回 `broken` 和矩阵 $W$。这里拼接的 1 表示规范单态常数。矩阵通过求解 $T_- W=W\,\mathrm{diag}(T_+,0)$ 获得，行列顺序由 `odd` 和 `even` 给出。补偿搜索和一、二次不变量都不完备。若均无证据，程序返回 `undetermined`。未指定变换时返回 `not_requested`。

平坦方向、多重简并或存在强尺度分离时，建议增补起点、改变容差和搜索区间。对恰好由两个等超荷双重态组成的适用模型，还可用 `inert-vacuum` 做解析全局交叉检验。
