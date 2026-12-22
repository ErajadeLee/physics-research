# Model Analysis 0.17.0 · 经典真空稳定性

[English](VACUUM_STABILITY.md) · [模型分析](README.zh-CN.md)

本任务从编译后的标量势出发。先按既有独立实坐标展开所有标量、复共轭、重数与实性条件，再检查给定参数点的经典势。各场的 VEV 不预先限制为电中性方向。任意常数真空能取零，结果不涉及有限温度、隧穿率或量子修正。

## 运行

使用包含 SymPy 的环境。以下命令在源码根目录执行。在安装包的示例目录中使用同名 JSON 文件时，相应调整路径。

~~~powershell
python -m model_analysis vacuum-stability --model model_analysis/examples/sm_fields.json --vacuum-config model_analysis/examples/vacuum_sm.json
python -m model_analysis vacuum-stability --model model_analysis/examples/vacuum_pair_fields.json --vacuum-config model_analysis/examples/vacuum_pair.json
python -m model_analysis vacuum-stability --model model_analysis/examples/vacuum_pair_fields.json --vacuum-config model_analysis/examples/vacuum_runaway.json
~~~

每例都会保留模型、配置、展开后的完整标量势、实坐标、驻点代表和判定证据。参数绑定沿用 [Flavour](FLAVOUR.zh-CN.md) 中的 parameters 与 matrices，允许有理数、虚数单位和精确平方根。此处只输入标量耦合。缺省要求每个标量系数均已指定，若用户确实希望其他标量项全部消失，可显式选择 unspecified=zero。点坐标 point 为可选对象。给出时，未列出的实坐标视为零。模型修改后要重新编译并核对系数编号。

~~~json
{
  "parameters": {"c_V_1": -2, "c_V_2": 1},
  "point": {"s_Phi_0_0": "sqrt(2)"}
}
~~~

在随附标准模型场表下，势能为 $V=-2\Phi^\dagger\Phi+(\Phi^\dagger\Phi)^2$。四个实坐标满足 $\sum_i x_i^2=2$ 时达到全局最小值 $-1$。给定点为该球面上的一个代表，曲率矩阵有一个正本征值和三个零本征值。零模的物理解释需另行检查规范方向和动能。

## 证据与物理结果

| 算例 | 四次项 | 完整势 | 其他检查 |
| --- | --- | --- | --- |
| 标准模型标量势 | 正定 | 最小值 $-1$ | 提供的点在最低势能面上 |
| $X^4+Y^4+X^2Y^2-2X^2-2Y^2$ | 正定 | 最小值 $-4/3$ | $X^2=Y^2=2/3$，点 $(1,0)$ 为鞍点 |
| $(X^2-Y^2)^2-X^2-Y^2$ | 半正定 | 无下界 | $X=Y$ 可令四次项严格消失，二次项为负 |

- 若势能仅含每个实坐标的偶次幂，则令 $t_i=x_i^2$。合并具有完全相同一阶偏导数的平方坐标，以这些坐标的和作为径向变量。调用 [Core 的非负正交域求解器](../physics_core/REAL_ALGEBRA.md)，得到精确共正性、零方向低阶项、驻点及最低值。共正性方法可参阅 [Kannike, arXiv:1205.3781](https://arxiv.org/abs/1205.3781)。
- 每个径向正支撑只给一个非负代表。若该支撑有连续径向解，radial_dimension 给出仿射族维数，squared_radii 给出一组正解。angular_dimension 表示每组平方和固定时球面维数之和，未对规范变换取商。单坐标平方还对应正负两个分支。代表数不能视为物理真空总数。
- 一般势最多检查三个实坐标。使用单位球面上最高齐次项的驻点与完整梯度零点。若最高项严格正且所有驻点均已确定，可以比较其势能。负的逃逸方向足以证明无下界。若存在四次平坦方向，仅沿射线扫描不一定充分。例如 $(X-Y^2)^2-X$ 在每条固定非零射线都增长，沿 $X=Y^2$ 却无下界，程序保留 partial。
- 每个给出的驻点都对原势梯度回代，利用实对称 Hessian 的特征多项式计算正、负、零惯性。Hessian 有零模时，若没有其他证据，局部分类保留 degenerate_undetermined。

quartic_status 区分 positive、semidefinite、negative_direction 和 unknown。bounded_from_below 是完整势的判定，空值表示未证实。global_minimum 只保留已证明可达的最低值与代表点。status=complete 表示有界性、四次项与驻点代表枚举在声明范围完成，不能推广到所有未覆盖变换或量子修正。超出预算时检查 diagnostics 和逐项证据，不将空结果理解为不存在真空。

## 复用实坐标势

~~~python
import json
from importlib.resources import files
from model_analysis import AnalysisSession
from model_analysis.vacuum_stability import analyze_vacuum_stability, scalar_potential

base = files("model_analysis").joinpath("examples")
def example(name):
    return json.loads(base.joinpath(name + ".json").read_text(encoding="utf8"))

session = AnalysisSession(example("sm_fields"))
report = analyze_vacuum_stability(session, example("vacuum_sm"))
assert report["global_minimum"]["value"] == "-1"
symbolic = scalar_potential(session.lagrangian(), {
    "real_symbols": ["m", "lam"],
    "parameters": {"c_V_1": "m", "c_V_2": "lam"}
})
print(symbolic["potential"])
~~~

scalar_potential 可以保留符号耦合，返回实势、实坐标、分量映射和动能度量，供需要这些数据的程序复用。真空检验入口要求数值已固定且精确。默认 max_coordinates=16、max_variables=8、max_points=256、max_operations=200000、max_terms=5000、max_degree=32。可在配置的 limits 中覆盖。资源预算约束主要显式计算步骤，不保证底层代数软件在特定时限内完成。
