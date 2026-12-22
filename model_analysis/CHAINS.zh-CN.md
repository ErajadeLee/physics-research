# Model Analysis 0.10.0：连接独立 UV、IR 模型的破缺链

[English](CHAINS.md)

`chains` 分别读取高能模型和目标低能模型，核对群嵌入及完整物质表示，并寻找能实现目标稳定子的标量 VEV。得到端点后，程序依次加入同一组 VEV 的不同子集，输出稳定子包含图、候选链和精确核验记录。主流程沿用 Python/C，不调用 Wolfram 或 UVBuilder。

`status: found` 表示已在报告限定的对称性范围内找到连接给定场内容的 VEV 链。这是运动学上的存在证据；它不等于已建立完整低能有效理论，也不表示该链一定是势能允许的真空演化。可选的同参数动力学检查独立报告结果。

## 快速开始

从包含 `model_analysis` 的项目根目录运行。基本破缺链搜索不需要 NumPy/SymPy；配置 `dynamics` 时安装 [质量谱模块的可选依赖](SPECTRUM.zh-CN.md)。

SU(5) 示例的 UV 模型含一个实伴随标量和一代手征费米子。以下命令使用明确的标准模型嵌入，但让程序寻找 VEV：

```powershell
python -m model_analysis chains --uv-model model_analysis/examples/chain_su5_uv.json --ir-model model_analysis/examples/chain_su5_ir.json --chain-config model_analysis/examples/chain_su5_config.json --output-dir results
```

省略配置文件即可启用有界嵌入搜索，包括超荷方向及归一化候选：

```powershell
python -m model_analysis chains --uv-model model_analysis/examples/chain_su5_uv.json --ir-model model_analysis/examples/chain_su5_ir.json --output-dir results
```

默认输出位于当前工作目录的 `model_analysis_runs`；也可用 `--output-dir` 指定。每次运行输出独立目录，其中 `chains.json` 保存完整核验数据，`chains.md` 提供群和场表、VEV 系数、分支匹配、包含图、链及适用范围。Markdown 超出显示预算时会注明省略，完整数据以 JSON 为准。

## 模型如何匹配

UV 与 IR 是两个独立的标准输入格式 JSON，使用相同的时空和 Lorentz 约定。IR 不需要由 UV 计算结果复制生成；场名可以不同。程序根据明确的嵌入，将 UV 物质表示限制到 IR 对称性，并逐项比较统计、Lorentz 表示、正则质量维数、内部表示及含 flavour 的重数。

- 连续 Lie 表示使用精确权重限制和最高权减法；逐场检查分解前后维数守恒。
- 有限群使用精确元素嵌入和特征标限制；比较实际子群，不能只用群阶相同作为证据。
- 标量按独立实自由度的复化表示核对。一个复标量贡献 $R\oplus R^*$，一个实标量贡献实表示 $R$；不会将实伴随分量重复计数。
- Weyl 手征性经过统一约定处理。错误的超荷、遗漏场或 flavour 重数不符会阻止端点认证。

SU(5) 例子的费米子分解为

$$\overline{\mathbf 5}\to(\overline{\mathbf3},\mathbf1)_{1/3}\oplus(\mathbf1,\mathbf2)_{-1/2},$$

$$\mathbf{10}\to(\mathbf3,\mathbf2)_{1/6}\oplus(\overline{\mathbf3},\mathbf1)_{-2/3}\oplus(\mathbf1,\mathbf1)_1.$$

实 $\mathbf{24}$ 的 IR 定义包含实 $(\mathbf8,\mathbf1)_0$、实 $(\mathbf1,\mathbf3)_0$、实单态，以及一个复 $(\mathbf3,\mathbf2)_{-5/6}$，共 24 个实自由度。示例并未预先删除 Goldstone 方向或假定所有非标准模型标量已经变重。

若 IR 有意省略某些物质场，在配置的 `integrated_out` 中列出它们，格式与 IR 的 `fields` 相同，表示均使用 IR 群因子。检查的是

$$\left.\mathcal R_{\rm UV}\right|_{\rm IR}=\mathcal R_{\rm retained}\oplus\mathcal R_{\rm omitted}.$$

这种声明只记录“假定被移除的场”，不计算质量层级、重场积分或 Wilson 系数；报告保留 `decoupling.status: assumed`、`mass_hierarchy_verified: false` 和 `effective_coupling_matching: not_performed`。规范玻色子不是这张物质场表的一部分；破缺的规范玻色子仍存在于移位后的 UV 作用量中，不会自动完成消去或规范固定。

## 配置格式

`--chain-config` 接受以下可选字段；未知字段会报错。

| 字段 | 含义 |
| --- | --- |
| `embedding` | 连续对称性的显式正则嵌入；省略时进行有界候选搜索 |
| `finite_embedding` | 精确有限直积子群嵌入；省略时搜索单射同态 |
| `vev_fields` | 可取得 VEV 的 UV 标量 ID 列表，默认所有 Lorentz 标量 |
| `vevs` | 非空的标准 VEV 记录列表；省略时在目标不变子空间内有限次尝试 |
| `integrated_out` | 假定省略的 IR 物质场声明列表 |
| `dynamics` | 同一 UV 势能参数下的可选局部动力学检查，格式见后文 |

`embedding.factor_embeddings` 为每个 IR 连续群因子指定一行。Lie 因子用 UV 简单根坐标定义目标简单根；U(1) 用 UV 紧致 Cartan 生成元的精确有理线性组合定义。例如 SU(5) 配置中的超荷为：

```json
{
  "target_factor": "Y",
  "kind": "u1",
  "generator": [
    {"factor": "gut", "generator": "K0", "coefficient": "-1/3"},
    {"factor": "gut", "generator": "K1", "coefficient": "-2/3"},
    {"factor": "gut", "generator": "K2", "coefficient": -1},
    {"factor": "gut", "generator": "K3", "coefficient": "-1/2"}
  ]
}
```

这是一条 `factor_embeddings` 记录；完整且可运行的文件是 [chain_su5_config.json](examples/chain_su5_config.json)。生成元约定是程序的紧致基，不能直接把教材中另一个归一化的矩阵系数照搬进来。程序核验目标 Cartan 矩阵、对易性、线性独立性与 gauge/global 角色；当前接口不接受任意非正则 Lie 嵌入。

自动连续搜索限定在父 Dynkin 图的诱导子图，以及与之对易的有理 U(1) 方向的有界组合。超荷尺度参考 IR 的 `charge_unit` 或电荷最大公因子及 UV 权重电荷。它不穷举全部正则子群，更不穷举非正则或对角嵌入；自动搜索失败后可提供允许范围内的显式根子系嵌入。

有限群配置为 `{"finite_embedding":{"element_images":[...]}}`。列表按目标有限直积的精确元素枚举排列，每项是其像在父有限直积中的元素坐标元组。必须使用目录或报告中的实际元素顺序，不能凭 irrep 编号、群阶或抽象群名猜测元素编号。程序验证乘法保持与单射性；有限/循环群直积中的对角子群也可用这一形式表示。

`vevs` 直接使用 [break 的标准记录格式](README.zh-CN.md)，不再嵌套第二层 `vevs`。每条记录给出 `field`、可选 `flavour`、可选非零实幅度符号 `amplitude`，以及 `components` 的表示基索引和精确系数。固定方向必须满足标量实性约束；指定了 VEV 也仍会检查其实际稳定子。

## 链怎样构造

搜索首先核对物质分解，然后求所有指定标量在目标连续、有限子群下的共同不变子空间。程序用精确系数构造有限批候选方向，计算实际稳定子，要求端点恰好达到所报目标，不能把“目标群保持该 VEV”误当成“没有额外未破缺对称性”。

得到一个端点后，以各个 `(field, flavour)` VEV 块为单位枚举累积子集。图的边要求新增 VEV、稳定子严格变小，以及精确的稳定子包含关系。图会去掉已枚举中间节点能连接的冗余跳边，给出不同 VEV 加入顺序对应的链。UV 与 IR 已相同时可以返回零次破缺链。

这是一个已找到端点的 VEV 子集图，不是所有场空间方向或全部真空的分类。程序找到一个通过核验的嵌入后即返回其保留路径；`max_candidates`、节点、路径和深度预算都可能限制覆盖范围。预算不允许细分全部中间节点时，报告可能只保留已核验的直接跳变，并明确记录覆盖范围。

正则连续稳定子的名称由根子系、Cartan 矩阵及中心维数核验。无法在父 Cartan/根平面基中验证为正则子系时保留精确生成元和维数，并标为未分类；不会凭“维数相同”推断群名。

## Spin(10) 的两种 VEV 顺序

示例使用实 $\mathbf{45}$ 与复 $\mathbf{16}$，显式给出两组方向：

```powershell
python -m model_analysis chains --uv-model model_analysis/examples/spin10_45_16_fields.json --ir-model model_analysis/examples/chain_spin10_ir.json --chain-config model_analysis/examples/chain_spin10_config.json --output-dir results
```

该背景的测试核验了以下两条 Lie 代数稳定子链：

| 首先加入的 VEV | 中间代数 | 端点代数 | 连续维数 |
| --- | --- | --- | --- |
| $\mathbf{16}$ | $\mathfrak{su}(5)$ | $\mathfrak{su}(3)\oplus\mathfrak{su}(2)\oplus\mathfrak u(1)$ | $45\to24\to12$ |
| $\mathbf{45}$ | $\mathfrak{su}(4)\oplus\mathfrak{su}(2)\oplus\mathfrak u(1)$ | $\mathfrak{su}(3)\oplus\mathfrak{su}(2)\oplus\mathfrak u(1)$ | $45\to19\to12$ |

IR 文件保留两个标量的全部 77 个实自由度。这两条链来自同一端点的不同 VEV 顺序，没有指定势能参数来证明它们是稳定真空序列。含旋量的 UV 模型采用 Spin(10)；报告中的 $\mathfrak{so}(10)$ 只表示 Lie 代数，不认证中间群的中心商或其他全局拓扑。

## 离散群例子

```powershell
python -m model_analysis chains --uv-model model_analysis/examples/a4_triplet.json --ir-model model_analysis/examples/chain_a4_ir.json --output-dir results
```

目录中的 $A_4=\mathrm{FiniteGroup}(12,3)$ 实三重态可得到精确 $Z_3$ 稳定子，群阶从 12 变为 3。对应 IR 是一个实中性标量与一个复电荷 1 标量；后者的共轭承载电荷 2，因此仍只有 3 个实自由度。测试另覆盖 $A_4\to Z_2$ 和 $Z_2\times Z_2$ 的对角 $Z_2$。

有限群计算使用精确 Cayley 乘法与表示矩阵。不能由有限候选预算不足推断不存在子群。对于连续和有限变换可能相互补偿的混合模型，未能排除额外联合稳定子时不会认证端点。纯 U(1) 离散残余通过整数 Smith 格点检验，判定其是否已包含于目标连通环面。带旁观 SU(2) 的独立 Z2 不会被漏掉，电弱模型纯超荷的 Z3 若已在电磁 U(1) 内则不会被重复计数；全局商群未知而无法完成该判定时保留未确定结论。

## 可选：同一组参数下检查各阶段

加入 `"dynamics": {}` 会计算符号条件；具体配置沿用 [spectrum](SPECTRUM.zh-CN.md) 的 `parameters`、`solve_tadpoles`、`basis`、`tolerance`。例如在参数确实具有这些名称的模型中：

```json
{
  "dynamics": {
    "parameters": {"v": 2, "c_V_2": "1/4"},
    "solve_tadpoles": ["c_V_1"]
  }
}
```

参数名须来自当前 UV 作用量和 VEV 幅度，不能将此片段原样应用于不同模型。自动 VEV 幅度名记录在节点的 `vevs` 中。这个模式会额外编译 UV 作用量，因此高维表示、很多标量或大量不变量可能触及作用量展开预算。

动力学只在最终背景解一次指定的 tadpole 消元问题，再将同一组 UV 耦合代入每个先前背景。不会在不同阶段悄悄重调势能参数。各阶段报告驻点条件、标量二次曲率和 Goldstone 检查；零 VEV 的 UV 参考节点显式标为 `not_tested`。若整条连接是零步恒等连接，终点的零背景仍实际进行检查。重点读取 `solutions[*].dynamics[*].result` 中的：

| 字段 | 含义 |
| --- | --- |
| `shared_parameter_consistency` | 是否强制同一 UV 耦合 |
| `common_parameter_point` | 各阶段共同使用的参数或条件式表达式 |
| `endpoint_tadpole_solution` | 仅由最终背景得到的 tadpole 消元结果 |
| `stages` | 每个已检查背景的驻点和局部曲率 |
| `assessment` | 有非驻点阶段、不稳定驻点、条件未定或所有已检阶段二次曲率非负 |
| `untested_reference_nodes` | 未作为候选真空检查的参考节点 |

顶层 `found` 不会因某阶段非驻点而变成不存在运动学链。必须另外查看动力学结论。二次曲率非负仍不能证明平坦方向上的完整稳定性，更不能证明有限温度相变、隧穿顺序或重场退耦。

## 状态与预算

| 状态 | 应如何解读 |
| --- | --- |
| `found` | 找到已核验的嵌入、物质限制和 VEV 链；同时读取 `scope`、覆盖范围和动力学结果 |
| `not_found` | 给定显式配置下没有获得认证链；不是任意嵌入、任意势能的不存在定理 |
| `inconclusive` | 有界搜索未认证，可能需要其他嵌入、方向或更大预算 |
| `partial` | 所需表示、生成元或计算超出支持范围/资源预算，无法完成认证 |

常用参数默认值如下：

| CLI 参数 | 默认值 | 控制范围 |
| --- | --- | --- |
| `--max-embeddings` | 32 | 连续/有限候选及候选组合 |
| `--max-candidates` | 16 | 每个嵌入的 VEV 方向尝试 |
| `--max-nodes` | 256 | 累积 VEV 子集节点 |
| `--max-chains` | 32 | 返回路径数量 |
| `--max-depth` | 8 | 路径深度 |
| `--max-discrete-elements` | 4096 | 有限直积元素枚举 |
| `--max-rep-dimension` | 128 | 显式表示矩阵维数 |
| `--max-gauge-generators` | 128 | 连续生成元预算 |
| `--max-weights` | 20000 | 权重枚举预算 |
| `--max-entries` | 2000000 | 稀疏矩阵/张量操作预算 |

一般先检查 `candidates` 的失败原因、`endpoint_match` 的缺失/额外表示，再调整预算。`search_coverage` 和每个解的 `coverage` 区分嵌入搜索、VEV 子集与路径截断；自动枚举了自身有限候选集，也不表示枚举了全部数学上可能的破缺链。

## Python 接口与验证

```python
import json
from pathlib import Path
from model_analysis.chains import find_breaking_chains

examples = Path("model_analysis/examples")
def read(name):
    return json.loads((examples / name).read_text(encoding="utf-8"))

report = find_breaking_chains(
    read("chain_su5_uv.json"),
    read("chain_su5_ir.json"),
    read("chain_su5_config.json"),
    max_embeddings=32,
    max_candidates=16,
    max_nodes=256,
)
print(report["status"])
print(report["chains"])
```

运行链模块测试：

```powershell
python -m unittest discover -s tests -p "test_model_analysis_chain*.py" -v
python -m unittest discover -s tests -p "test_model_analysis_render_chains.py" -v
```

测试覆盖独立 UV/IR 场表、精确分支和维数守恒、错误超荷与重数、显式遗漏声明、缺少破缺标量、错误稳定子、正则代数识别、有限对角子群、额外离散残余、预算截断，以及同参数动力学。它们验证这些具体输入和算法约束；没有宣称任意 Lie 嵌入、任意高维表示、全局群拓扑或完整 EFT 匹配已被解决。

## 导出未破缺循环子群

版本 0.15.0 可从已找到的链中导出生成元映射。这里两个模型都保留标量 S，分别把它视为母群下电荷 3 与剩余群下电荷 0 的标量。流程不自动积掉重场。

```powershell
python -m model_analysis chains --uv-model model_analysis/examples/chain_cyclic_uv.json --ir-model model_analysis/examples/chain_cyclic_ir.json --export-cyclic H
```

输出 `embedding_json` 指向可移植的 Physics Core 记录。多解时用 `--solution-id S0` 选定端点，编号以实际报告为准。只支持明确声明为 cyclic 的有限乘积，选出一个非平凡的 IR 因子。导出时重新检查模型 ID、有限同态、端点子群和背景的电荷。报告中的其他动力学信息不在核验范围内。

```python
from physics_core import Model
from model_analysis import AnalysisSession, export_cyclic_embedding

uv = Model.from_file("model_analysis/examples/chain_cyclic_uv.json")
ir = Model.from_file("model_analysis/examples/chain_cyclic_ir.json")
report = AnalysisSession(uv).chains(ir)
mapping = export_cyclic_embedding(report, "H")
assert mapping.uv_generator == {"A": 2}
```

后续反常匹配由 Quantum Analysis 独立读取 `mapping` 或保存的 JSON。这个导出步骤不加载量子模块。
