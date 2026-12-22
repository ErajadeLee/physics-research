# Model Analysis 0.14.0 · 一维参数族的连续对称性分层

[English](STRATA.md) · [模型分析](README.zh-CN.md)

沿实参数 $t$ 给出一组仿射耦合，`strata` 寻找整条实线上使连续味对称性维数上升的全部参数值。它还计算一组无需随 $t$ 改变、在整条线上都保持经典作用量不变的生成元。两者可以有不同的维数。

## 快速运行

在源码根目录运行，需安装同版 Model Analysis 的 `flavour` 依赖和 Physics Core。命令将完整证据写入 `strata.json`，将结果摘要写入 `strata.md`。

```powershell
python -m model_analysis strata --model model_analysis/examples/flavour_pair.json --strata-config model_analysis/examples/strata_pair.json --output-dir results
python -m model_analysis strata --model model_analysis/examples/flavour_pair.json --strata-config model_analysis/examples/strata_rotating.json --output-dir results
python -m model_analysis strata --model model_analysis/examples/strata_triplet_model.json --strata-config model_analysis/examples/strata_triplet.json --output-dir results
python -m model_analysis strata --model model_analysis/examples/st_symmetry_fields.json --strata-config model_analysis/examples/strata_st.json --output-dir results
```

所有维数都已扣除在这些场上非平凡作用的连续规范 $U(1)$ 方向。

| 配置 | 全族共同维数 | 一般点维数 | 增强点及李代数 |
| --- | ---: | ---: | --- |
| `strata_pair.json` | 1 | 1 | $t=1$ 时为 $\mathfrak{su}(2)$，维数 3 |
| `strata_rotating.json` | 0 | 1 | 无 |
| `strata_triplet.json` | 2 | 2 | $t=\pm\sqrt{2}$ 时为 $\mathfrak u(1)\oplus\mathfrak{su}(2)$，维数 4 |
| `strata_st.json` | 1 | 1 | $t=0$ 时为 $\mathfrak u(1)\oplus\mathfrak u(1)$，维数 2 |

第一个例子取两个规范荷相同的复标量，质量平方矩阵为 $\operatorname{diag}(1,t)$，其余局域耦合置零。两个本征值相等时，两个味之间允许额外的连续旋转。

第二个例子取矩阵 $\left(\begin{smallmatrix}1&t\\t&-1\end{smallmatrix}\right)$。其本征值为 $\pm\sqrt{1+t^2}$，在实轴上从不简并。每个固定 $t$ 都有一个相对相位方向，但本征基随 $t$ 改变，所有 $t$ 共享的方向只剩已被扣除的规范方向。

## 配置与独立系数

`real_symbols` 必须只列出一个实参数。`parameters` 与 `matrices` 沿用 [味分析的约定](FLAVOUR.zh-CN.md)，系数必须是这个参数的仿射函数，可以使用精确整数、分数、`I` 和支持的代数根式。按系数名和按矩阵重复指定同一项会报错。拒绝浮点数、参数依赖分母及非仿射关系。

```json
{
  "real_symbols": ["t"],
  "unspecified": "zero",
  "matrices": [{"factors": ["~S", "S"], "matrix": [[1, 0], [0, "t"]]}]
}
```

`unspecified` 有三种取值。`zero` 将未绑定项全部置零，`error` 要求全部绑定，默认的 `independent` 让未绑定项各自独立。若仍有其他独立系数，默认 `independent_mode="reject"` 返回 `partial`，以防把多维参数空间误当作一条直线。

需要让其他耦合保持独立时，可使用 ST 示例的配置。

```json
{
  "real_symbols": ["t"],
  "parameters": {"c_V_10": "t"},
  "unspecified": "independent",
  "independent_mode": "common"
}
```

在这个模型里，`c_V_10` 对应场乘积 `Phi Phi ~eta ~eta` 的系数。对每个固定的 $t$，生成元都必须在其余 84 个独立实坐标任意取值时保持作用量不变。这些坐标列在 `independent_symbols` 中。该结论没有覆盖同时调节其他系数才能出现的增强。一般约束秩为 47，在 $t=0$ 时降为 46。

## Python 与复核

```python
from pathlib import Path
from physics_core import Model, read_model_document
from model_analysis.session import AnalysisSession
from model_analysis.strata import analyze_strata

examples = Path("model_analysis/examples")
session = AnalysisSession(Model.from_file(examples / "flavour_pair.json"))
family = read_model_document(examples / "strata_pair.json")
report = session.strata(family)
if report["status"] != "complete":
    raise RuntimeError(report["diagnostics"])

print(report["common"]["action"]["lie_algebra"])
print(report["generic"]["dimension"])
for point in report["special_points"]:
    print(point["value"], point["action"]["lie_algebra"])
    replay = session.flavour(point["configuration"])
    assert replay["action"]["dimension"] == point["dimension"]

other = analyze_strata(session, read_model_document(examples / "strata_rotating.json"))
print(other["generic"]["coincides_with_common"], session.cache_info())
```

`analyze_strata` 的第一个参数可传模型字典、`Model`、`Basis` 或 `AnalysisSession`。会话按相同预算复用已完成的拉格朗日量编译。第二个参数可以是配置字典或同一模型的 `ParameterPoint`。`independent_mode` 是分析选项，只放在配置字典中。

`model_id` 和 `basis_id` 绑定模型与生成元所在的味基。`family_id` 来自去掉 `independent_mode` 后的 `ParameterPoint`。每个增强点的 `point_id` 来自将原配置中的参数替换为该精确根之后的配置，未指定的系数仍遵循原配置的约定。定位完整分析输入时还需检查 `configuration_sha256`。这些标识用于核对输入，物理等价性仍需独立判断。

## 如何核验证据

把反 Hermitian 生成元在动能项允许的基上展开，对全部局域作用量求一阶变分。按分量单项式和实部、虚部分离约束。在 `common` 模式下，对其他独立系数分别取系数。最后得到实矩阵束 $A(t)=A_0+t A_1$。

1. 将 $A_0$ 与 $A_1$ 上下拼接，求核得到 `common`。它约束生成元对所有 $t$ 都相同。
2. 在有理数或支持的实代数数域上的多项式环中，用无分式消元求一般秩 $r$，选出一个非零 $r$ 阶子式 $D(t)$。`certificate.entries` 给出稀疏矩阵条目，每项是从 0 开始的行号、列号及精确表达式。`minor_rows`、`minor_columns`、`minor` 给出见证子式。零秩时空子式为 1。
3. 对 $D(t)$ 的每个不同实根，代回**整个矩阵**精确求秩。子式的零点可以是误候选，只有秩严格低于 $r$ 的点才进入 `special_points`。`multiplicity` 是见证子式的根重数，`rank_drop` 才是维数增量。
4. 对每个增强点计算精确核，复核零残差和李括号闭合，扣除规范方向。`action` 包含生成元、结构常数、中心和导出代数。内置命名规则无法识别某个因子时，`classification_complete` 为 `false`，应以矩阵和结构常数为准。

`complete` 表示完成了指定实参数族的**维数分层**。`generic.excluded_values` 以外的每个实参数点都有报告给出的维数。`generic.coincides_with_common` 为真时，维数相等加上子空间包含关系可推出共同核就是这些点各自的核。程序不推断任意同维数点的李代数类型，也不判断真空、离散群、量子反常或辐射稳定性。

## 资源边界

默认编译预算与会话的味分析一致。`--max-flavour-generators` 默认 64，`--max-operations` 默认 2,000,000，约束味多项式展开工作量。`--max-entries` 默认 2,000,000，限制矩阵与分量规模。`--max-degree` 默认 32，限制见证子式的次数和所用代数数域的扩张次数。`--max-candidates` 默认 64，限制不同实候选根数。这些预算不提供硬性运行时间或内存上限。

编译不完整、缺少明确的单实参数族、精确算法不支持输入或超出预算时，检查 `diagnostics`。`partial` 且 `special_points` 为空时，不能断言没有增强点。输入格式或物理约束错误将触发 `ValueError`。
