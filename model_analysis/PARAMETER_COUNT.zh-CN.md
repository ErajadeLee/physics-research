# 独立局域参数计数

[English](PARAMETER_COUNT.md)

$$
N_{\mathrm{phys}} = \dim(G F)-\dim(G c_{\mathrm{gen}}).
$$

这里 $F$ 是选中相互作用的实仿射参数族，$G$ 是允许的紧致动能基底变换群，$c_{\mathrm{gen}}$ 是族的一般点。$GF$ 表示族中所有作用量及其允许换基构成的集合。计数对象是该集合按 $G$ 识别后的局部实维数。

只统计声明的基底块。程序保留场的实性和手征标记，不自动将复标量拆成实标量，也不进行跨块的场与共轭场混合。例如，两个完全中性的复标量选用 U(2) 换基时，一般二次势有 6 个实参数。若改用四个实标量并允许 O(4)，结果为 4 个。比较不同场表时需先统一可用换基群。

## 使用

安装三个模块时，本任务只要求 Physics Core、Model Analysis 和 SymPy 1.13 或 1.14。使用源码目录中的示例时可运行

~~~powershell
python -m model_analysis parameter-count --model model_analysis/examples/sm_fields.json --count-config model_analysis/examples/count_sm_quarks.json
~~~

已安装 wheel 的用户可直接读取包内示例。

~~~python
import json
from importlib.resources import files
from model_analysis.parameter_count import analyze_parameter_count

def load(name):
    path = files("model_analysis").joinpath("examples", name + ".json")
    return json.loads(path.read_text(encoding="utf-8"))

quarks = analyze_parameter_count(load("sm_fields"), load("count_sm_quarks"))
assert quarks["status"] == "complete"
assert quarks["physical_parameters"] == 10

pair = load("flavour_pair")
for cfg in ("count_pair_general", "count_pair_diagonal"):
    result = analyze_parameter_count(pair, load(cfg))
    assert result["physical_parameters"] == 2
~~~

## 选择参数族

~~~json
{
  "kinds": ["yukawa"],
  "fields": ["Q", "uc", "dc", "Phi"],
  "basis_blocks": ["Q", "uc", "dc"]
}
~~~

| 配置 | 约定 |
| --- | --- |
| `kinds` | 从 `yukawa`、`fermion_mass`、`scalar_potential` 选择相互作用种类。默认全部。 |
| `fields` | 算符中每个场，包括共轭场对应的原场，都必须列在这里。默认全部。 |
| `operator_dimensions` | 选择算符的质量维数，例如 [2] 只保留标量二次项。默认保留 1 至 4 维项。 |
| `basis_blocks` | 要除去的基底变换按动能块 ID 选择。同表示的不同场可能合并为同一块。默认全部，空列表表示基底完全固定。 |
| `parameters`、`matrices`、`real_symbols`、`unspecified` | 与 [flavour](FLAVOUR.zh-CN.md) 共享精确仿射绑定语法。选择范围以外的项设为零。范围内未赋值项默认视为独立参数。 |

对一个完整的固定数值点，族只包含该点，独立可变参数数目为零。若要问一般模型有多少参数，应保留独立变量。若要研究质量简并族，可令两个质量共用同一个实符号。不同变量只通过同一组合出现时，计数只保留独立组合。

## 秩与证据

对规范动能取同表示复场的酉变换和实标量的正交变换。规范方向若在所选基底群中平凡作用，自然属于稳定子，无需再减一次。程序从 Hermitian 局域作用量的分量多项式计算味变分矩阵 $A(c)$。一个复系数及其伴随项共用两个实坐标，Hermitian 项使用一个实坐标。

- 不受约束且在换基下封闭的扇区满足 $\dim(GF)=\dim F$，因此 $N_{\mathrm{phys}}=\dim F-\dim G+\dim H_{\mathrm{gen}}$。精确代数取值给出一般轨道秩的下界。共同稳定子给出秩上界，还可用独立奇异值或单个 Hermitian 质量阵的谱进一步收紧。
- 一般仿射族可能已固定部分基底。令 $T$ 为参数切向矩阵，程序在相同的分量坐标中计算 $A$ 和 $T$。映射 $(U,c)\mapsto Uc$ 在单位元和一般点处的微分矩阵是 $[A,T]$。因此 $N_{\mathrm{phys}}=\operatorname{rank}[A,T]-\operatorname{rank}A$。只保留对角元时，转出对角族的轨道方向不能从剩余参数中再扣除。
- 仿射族按精确取值、共同核与列空间建立上下界。至多 6 个符号、8 个轨道列和 32 行的小型矩阵可进一步在多项式环上求秩。超出该规模且上下界未合拢时保留区间。退化取值不会被视为一般点证据。

| 报告字段 | 含义 |
| --- | --- |
| `coefficient_inventory`、`available_real_parameters` | 所选扇区内的实系数和复系数清单统计，以及施加绑定前的总实数目。 |
| `real_parameters` | 参数族本身的独立实维数。 |
| `basis_dimension`、`generic_stabilizer_dimension` | 所选变换群维数和一般点稳定子维数。 |
| `orbit_dimension`、`saturation_dimension_bounds` | 一般点轨道维数和所有换基后的参数族并集的维数界。 |
| `physical_parameters`、`physical_parameters_bounds` | 已认证的商空间维数和上下界。相应维数未定时单值字段为空。 |
| `proof` | 取值证据、共同稳定子维数和使用的额外秩界。 |
| `status`、`diagnostics` | 完成时返回 complete。秩界有缺口、作用量不完整或超过预算时返回 partial。 |

## 回归案例

| 输入与选择 | 族维数 | 基底群维数 | 一般稳定子维数 | 独立实参数 |
| --- | ---: | ---: | ---: | ---: |
| SM 夸克 Yukawa，固定 Higgs 基底 | 36 | 27 | 1 | 10 |
| SM 带电轻子 Yukawa，固定 Higgs 基底 | 18 | 18 | 3 | 3 |
| SM 全局域项 | 56 | 46 | 5 | 15 |
| 三代单态 Ma 全局域项 | 92 | 56 | 2 | 38 |
| 单态–三重态全局域项 | 86 | 49 | 2 | 39 |
| 三代 Majorana 质量阵 | 12 | 9 | 0 | 3 |
| 两个同电荷复标量的 Hermitian 质量阵 | 4 | 4 | 2 | 2 |
| 同一质量阵限制为实对角族 | 2 | 4 | 2 | 2 |
| 同一质量阵限制为实数乘单位阵 | 1 | 4 | 4 | 1 |

本版只统计给定规范和全局表示下、破缺前编译的局域项。排除规范耦合、动能系数、真空能与拓扑角。未考虑量子测度对手征换基的限制，未将维数进一步拆分为质量、混合角和 CP 相位。参数族内的特殊对称性增强条件请另用分层分析。
