# Model Analysis 0.16.0 · Abelian spurion 与经典保护

[English](SPURIONS.md)

给出模型场表、目标场乘积和若干可调耦合，`spurions` 计算在这些耦合的解析展开中，目标算符系数满足经典重相位选择定则的最低允许总次数。所有选定耦合都趋于零时，程序同时检查保护目标的重相位能否保留给定标量背景。

## 复算

在源码根目录运行下列命令。基础计算仅依赖 Physics Core 0.4.0 和 Python 标准库。

```powershell
python -m model_analysis spurions --model model_analysis/examples/st_symmetry_fields.json --spurion-config model_analysis/examples/st_spurion_config.json
python -m model_analysis spurions --model model_analysis/examples/ma_symmetry_fields.json --spurion-config model_analysis/examples/ma_spurion_config.json
python -m model_analysis spurions --model model_analysis/examples/mixed_spurion_fields.json --spurion-config model_analysis/examples/mixed_spurion_config.json
```

安装后也能直接读取包中的示例。

```python
import json
from importlib.resources import files
from model_analysis.spurions import analyze_spurions

def read(name):
    path = files("model_analysis").joinpath("examples", name + ".json")
    return json.loads(path.read_text(encoding="utf-8"))

r = analyze_spurions(read("st_symmetry_fields"), read("st_spurion_config"))
assert r["status"] == "complete"
sextic = r["targets"][0]
assert sextic["vacuum"]["monomials"] == [{"~lambda5": 1}]
print(sextic["vacuum"]["witness"])
```

## 输入约定

```json
{
  "vev_fields": ["Phi", "Omega"],
  "couplings": {"lambda5": ["~Phi", "~Phi", "eta", "eta"]},
  "spurions": ["lambda5"],
  "targets": [{"id": "scalar_sextic", "factors": ["~eta", "~eta", "Phi", "Phi", "~Phi", "Phi"]}]
}
```

| 字段 | 物理约定 |
| --- | --- |
| `couplings` | 名称到场乘积 $P_a$ 的映射，系数按 $c_a P_a+\mathrm{h.c.}$ 定向。`~` 代表共轭。一个块和其共轭只取一个名称。 |
| `spurions` | 在对称极限中一起趋于零、展开时允许插入的耦合名称。至少一个，必须显式给出相应场乘积。 |
| `set_to_zero` | 可选。在整个展开中一直为零的相互作用块，与 `spurions` 不相交。 |
| `targets` | 至少一个目标场乘积。检查无导数 Lorentz、内部群与统计投影，目标可高于四维。 |
| `vev_fields` | 可选。逐个固定这些标量多重态的相位，计算保持该背景的重相位。没有指定时 `vacuum` 等同于 `action`。 |

模型按规范动能和所有允许的无导数可重整标量、Weyl 场相互作用分析。模型中的 `interactions` 不构成白名单。每一名称代表同一场乘积的所有不变收缩和味分量。若 `invariant_count` 大于一，需同时关掉整个块，以该名称计数的幂次对块内任意分量求和。程序不区分单个味矩阵元。

## 计算与复核

用原有 `symmetries` 的相互作用清单、场统计和 Smith 约化，求所有选定块同时关闭时的完整对角重相位群。每个多重态有一个公共相位，实标量可取正负号。每个连续生成元给出整数电荷，每个有限生成元给出模 $m$ 的电荷。对耦合赋形式电荷 $q(c_a)=-q(P_a)$。当 $P_a$ 与其共轭属于不同场乘积时允许分别插入 $c_a$ 和 $c_a^*$，对于自共轭块只计一列。

对目标场乘积 $O$，在每个生成元上同时要求

$$
q(O)+\sum_a (n_a-\bar n_a)q(c_a)=0 .
$$

有限生成元采用对应的模同余。对自共轭块取 $\bar n_a=0$。程序将非负次数的最优化交给 Physics Core，返回 $d_{\min}=\min\sum_a(n_a+\bar n_a)$ 及同阶解。

- 顶层 `field_order` 给出场向量的顺序。`action` 和 `vacuum` 中的 `axes` 和 `moduli` 给出每个生成元与模数。模数为零代表连续条件。`column_order` 与 `columns` 给出耦合和共轭的次序及电荷向量。
- `spurions[i].action.charged_at_zero` 表示该系数在一起取零的极限下是否带有非平凡电荷。若同时关闭多个块，不能据此推断单独关闭一个块就能恢复对称性。
- `targets[i].action.protected_at_zero` 检查零次项是否被重相位排除。`witness` 给出一个实际阻止它的生成元，各列同时代入方程可验证 `solutions` 的每个指数向量。`monomials` 仅列出非零次数，`[{}]` 表示常数项允许。
- 对 `vacuum` 重复上述检查。没有最小化标量势，也没有允许非对角规范补偿。对原模型中没有不变收缩的场乘积，程序不会将其解释为可被某种 VEV 补全的破缺相算符。

## 物理算例

Ma 与单态–三重态示例都检验六维标量算符 $(\eta^\dagger\Phi)^2(\Phi^\dagger\Phi)$。在保留背景的一个连续重相位下，$q(\eta)=-1$、$q(\Phi)=0$，故目标电荷为 $2$。耦合 $\lambda_5$ 乘 $(\Phi^\dagger\eta)^2$，形式电荷为 $2$。目标系数的最低允许项为 $\lambda_5^*$，其电荷为 $-2$。若把别名改为指向共轭场乘积，结果中的共轭标记也随之翻转。

另一个例子为两个具有独立 $Z_3$ 电荷的复单态。关掉 $aX^3+bY^3+\mathrm{h.c.}$ 后，两个相位可以独立变化。目标 $X^3(Y^\dagger)^3$ 至少需要 $a b^*$，而 $X^\dagger X$ 的零次项允许。

## 结果边界

| 目标状态 | 解释 |
| --- | --- |
| `found` | 已知最低允许次数。`solutions_complete=false` 时同阶解只列出一部分。 |
| `impossible` | 已证实选定插入不能满足相位约束。可检查 `proof`。 |
| `undetermined` | 搜索预算不足或收缩计数未完成。 |
| `invalid_target` | 已确定目标没有符合声明表示与统计的无导数收缩。 |

若输入相互作用清单不完整，将停止推导。目标超过八个场时暂不判定其收缩数。单次求解默认 `max_degree=12`、`max_solutions=256`、`max_operations=2000000`，清单默认 `max_weights=20000`、`max_monomials=20000`。若搜索截断、同阶解不完整或某目标无法分析，顶层为 `partial`，请检查各目标状态和 `diagnostics`。

结论限于经典对角重相位、指定场内容以及在所选参数零点存在非负幂展开的假设。若某质量参数归零会改变低能自由度，需要先核查展开的适用性。最低允许次数给出选择定则下界。实际系数可能进一步抵消或恒为零。程序不据此断言首个非零圈阶、量子反常、重整化稳定性或具体 Wilson 系数。
