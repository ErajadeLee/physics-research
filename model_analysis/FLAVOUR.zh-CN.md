# Model Analysis 0.15.0 · 味旋转与隐含连续对称性

[English](FLAVOUR.md)

## 从哪里开始

此命令适用于四维经典可重整的标量和 Weyl 场模型，Dirac 场沿用主程序的两个左手载体。它把模型编译为完整的局域分量多项式，寻找固定系数下保持作用量的连续味变换，并可将耦合、生成元和 VEV 一起变到指定基底。Python 3.10+，需要 SymPy 1.13 或 1.14。已有 C 群论核可用，不调用 Wolfram，不要求 NumPy。

在源码仓库根目录用以下命令安装并运行。

```powershell
python -m pip install .
python -m model_analysis scope
python -m model_analysis flavour --model model_analysis/examples/sm_fields.json
python -m model_analysis flavour --model model_analysis/examples/sm_fields.json --flavour-config model_analysis/examples/flavour_sm_config.json
python -m model_analysis flavour --model model_analysis/examples/flavour_pair.json --flavour-config model_analysis/examples/flavour_pair_config.json
python -m model_analysis flavour --model model_analysis/examples/flavour_pair.json --flavour-config model_analysis/examples/flavour_pair_su2_config.json
python -m model_analysis flavour --model model_analysis/examples/flavour_neutral.json --flavour-config model_analysis/examples/flavour_neutral_config.json
```

```python
from importlib.resources import files
import json
from model_analysis.flavour import analyze_flavour

def read(name):
    return json.loads(files("model_analysis").joinpath("examples", name+".json").read_text(encoding="utf-8"))

model = read("flavour_pair")
result = analyze_flavour(model, read("flavour_pair_config"))
assert result["status"] == "complete", result["diagnostics"]
print(result["action"]["lie_algebra"], result["vacuum"]["dimension"])  # u(1), 0
again = analyze_flavour(model, result["rotation"]["configuration"])
assert again["action"]["dimension"] == result["action"]["dimension"]
```

每次 CLI 调用新建目录，保存 `flavour.json` 和英文 `flavour.md`。默认父目录为 `model_analysis_runs`，可指定 `--output-dir`。输入解析和相容性错误返回退出码 2。报告为 `partial` 时须先阅读 `diagnostics` 与 `coverage`。此时没有可采信的对称性结论。

## 选取输入精度

| 输入 | 程序回答的问题 |
| --- | --- |
| 只有场表 | 哪些固定生成元同时保持每一个独立的可重整耦合？ |
| 给出一部分矩阵，其他系数独立 | 这些固定矩阵与全部剩余系数共同允许哪些生成元？ |
| 用少量实符号表示多个系数 | 对满足给定线性关系的整族模型，哪些固定变换恒为对称性？ |
| 给定精确参数点，包括明确设为零的项 | 该参数点具有哪些连续生成元？ |
| 另给出 VEV | 哪些方向能通过同一个连续规范补偿保留背景？ |

例如对一个孤立的复矩阵 $Y$，使每个 $Y$ 不变的固定生成元集合，与先选定一般 $Y$ 再求出的稳定子可能不同。后者的生成元可以随 $Y$ 旋转。`common_stabilizer` 明确表示前一种计算。若需要给定数值或纹理的结论，应显式配置矩阵。模型输入中的 `interactions` 仅用于校验，不会把一般拉氏量截断成所列的几项。

## 配置字段

所有字段均可选。下标从 0 开始。小数请写精确分数，如 `"1/10"`。允许整数、`I`、`sqrt`、`conjugate`、简单幂和四则运算，禁止随意求值与浮点输入。旋转和背景必须取确定的精确数。局域系数可使用已声明实符号的仿射组合。

| 键 | 约定 |
| --- | --- |
| `unspecified` | 默认 `independent`，未指定的局域系数分别独立，复系数实虚部分开。`zero` 将所有剩余局域系数置零。`error` 要求逐项覆盖。规范耦合、动能和真空常数不参加赋值。 |
| `real_symbols` | 实参数名数组，如 `["m2","lam","kappa"]`。名称以英文字母开头，避免 Python 保留字、数学函数名与 `c_` 前缀。 |
| `parameters` | 直接按 `operator_basis` 给出的 `coefficient` 指定值。该算符的 h.c. 会同时处理。Hermitian 算符要求实值。 |
| `matrices` | 数组，每项含 `factors` 和 `matrix`。行、列依次对应前两个场的味。与 `parameters` 或其他矩阵重复赋值会报错。 |
| `rotations` | 用块的 ID 指定酉矩阵或实正交矩阵。未指定块取单位阵。块 ID 是输入中该块的首个场 ID，实际顺序见 `blocks`、`order`。 |
| `vevs` | 分量数组。例 `[{"field":"Phi","flavour":0,"indices":[0,1,0],"value":"1/sqrt(2)"}]`。内部指标按群的输入顺序，每个群占一位。若全是一维可省略。未列分量为零，空数组指定零背景。省略该键时 `vacuum=null`。 |

矩阵快捷输入使用以下约定。

| `factors` 示例 | 物理定义 |
| --- | --- |
| `["~S","S"]` | 复标量 Hermitian 质量平方矩阵，含内部动能度量 |
| `["S","S"]` | 实标量实对称质量平方矩阵，含 $1/2$ |
| `["N","N"]` | 同一左 Weyl 场的复对称质量，含 $1/2$ 及 h.c. |
| `["L","N"]` | 两个不同左 Weyl 载体的双线性，允许矩形矩阵 |
| `["L","ec","~Phi"]` | 两个左 Weyl 载体与单味标量，允许共轭标量。右手源按左手共轭输入 |

Weyl 约定 $\epsilon_{01}=+1$，内部收缩按要求的槽顺序将字典序首个非零分量置为 1。若有多个独立收缩、纯反对称味结构或多味标量 Yukawa，请用 `parameters` 逐项指定原编译基。矩阵摘要会记录约定、换算后的系数和秩。含符号的矩阵秩按一般参数值给出。耦合编号依赖场表、顺序和版本，使用前检查 `operator_basis` 的场内容及分量多项式。

## 如何读取结论

同一块中各场具有相同的 Lorentz 表示、全部声明群的表示、实性及正则量纲。即使 ID 不同，也能混合。各块动能允许 $U(n)$ 或 $O(n)$。求解器依次在每个原场及共轭槽上作用 $X$ 或 $X^\ast$，按费米子交换符号重新排序，要求每个分量多项式的变分为零。将线性方程按实参数与实虚部拆开，求精确零空间。

- `action` 的 `before_quotient_dimension` 是不变生成元数。`gauge_dimension` 只计在味空间上非平凡且独立的规范 $U(1)$ 方向。`dimension` 是扣除它们后的维数。已声明的全局相位仍包括在内。和 `symmetries.additional` 的商约定不同。
- `generators` 逐个给出反 Hermitian 矩阵。`structure_constants` 记录 $[X_i,X_j]=\sum_k f_{ij}{}^k X_k$ 中 $i<j$ 的非零项。中心、导出代数和对易闭合独立验证。无法确定类型时保留 `unclassified`。李代数相同不能决定整体群或离散商。
- `vacuum.background` 同时求解所有非零 VEV 的 $Xv+T_{\rm gauge}v=0$，包括可构造的紧致非 Abelian 规范方向。`witnesses` 的坐标依照 `action.generators`、`gauge_basis`。只检验指定背景的稳定子，不检查它是否是真空极小值。
- `rotation` 采用 $\phi_{\rm old}=U\phi_{\rm new}$。新系数是全部局域项精确变换并投影回编译基后的结果。`preserves_action` 比较固定系数下是否为对称性。`configuration` 可直接交给同一场表复算，实参数重命名见 `symbol_map`。保留共轭槽、VEV 和生成元 $U^\dagger XU$，检查逆变换与系数重建。非常复杂的代数式仍受输入语法与预算限制。
- 只给独立系数时，`constraints.parameter_count` 给出一般点换基轨道维数的上下界和剩余局域实参数数目。取一个可复算的精确参数点提供秩下界，以全族共同不变子给出上界。对于单一收缩的双味矩阵，必要时加入奇异值不变约束。只有界相合才标 `certified_exact=true`。此计数不含规范耦合、真空能及拓扑项。

## 例子与限制

`flavour_pair_config.json` 描述两个相同规范电荷的复标量，势能为 $m^2 R+\lambda R^2+\kappa B^2$，其中 $R=S^\dagger S$，$B=S_1^\ast S_2+S_2^\ast S_1$。额外生成元为 $i\sigma_1$。Hadamard 换基把 $B$ 变成两个模平方之差。令 $\kappa=0$ 后恢复 $\mathfrak{su}(2)$，指定单分量 VEV 并允许规范补偿后保留一个方向。对应的配置为 `flavour_pair_su2_config.json`。

范围限于与输入内部群对易的复线性味混合及实标量正交混合。没有自动混合场与其共轭，没有一般非规范化味动能、广义 CP、不连通群的全体分类、反常或量子稳定性推断。对实/赝实内部表示上的额外实线性混合，这里给出所声明搜索空间内的答案。原 `symmetries` 命令继续检查离散重相位与目标算符。

默认预算为 64 个候选味生成元、20,000 个候选场单项式、2,000,000 个分量多项式工作单位。可用 `--max-flavour-generators`、`--max-monomials`、`--max-operations` 和 `--max-entries` 调整。编译阶段还沿用 `lagrangian` 的表示维数与张量预算。
