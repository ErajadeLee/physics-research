# Quantum Analysis 0.7.0

[English](README.md)

[radiative-vacuum](RADIATIVE_VACUUM.zh-CN.md) 读取规范化作用量，计算给定尺度的零温一圈势并重新极小化。此功能另需 NumPy 与 SymPy。

新增 [coleman-weinberg](COLEMAN_WEINBERG.zh-CN.md)，支持显式谱或指定 Ma 中性背景的一圈零温势能比较。

新增 [evidence](EVIDENCE.zh-CN.md)，按任务配置合并规范、全局流、指定离散反常、经典保护与固定阶稳定性证据。本发行版已集成 Physics RGE，数值和符号计算依赖由宿主 Python 环境提供。

本包独立检查四维手征场谱的连续规范反常、指定全局流的混合反常，循环群及直积的离散反常、扭曲自旋指标和指定子群的反常匹配。运行时仅依赖 Physics Core 0.7.0 及其依赖。可在同一 Python 进程里复用模型快照，也可用 JSON 交换模型。组装模型、求经典对称性和破缺谱由上游程序完成。

## 给定多项式流的稳定性检验

[RG 稳定性](RG_STABILITY.zh-CN.md)使用 SymPy 1.13 或 1.14。反常计算仍可在没有符号依赖的环境下运行。命令支持完整配置，也可通过额外的 `--relations` 参数从独立进程接收带标识的参数关系记录。

~~~powershell
python -m quantum_analysis rg-stability --config quantum_analysis/examples/rg_ma_lambda5.json
python -m quantum_analysis rg-stability --config quantum_analysis/examples/rg_ma_lambda4.json
~~~

## 运行示例

在同时包含 `physics_core` 和 `quantum_analysis` 的项目根目录执行以下命令。Python 需为 3.10 或更高版本。已在源码目录配置好依赖时可直接使用 `python -m quantum_analysis`。通过 pip 安装后也可调用 `quantum-analysis`。

```powershell
python -m pip install .
python -m quantum_analysis --backend python scope
python -m quantum_analysis --backend python anomalies --model quantum_analysis/examples/sm_fields.json --output-dir runs
python -m quantum_analysis --backend python anomalies --model quantum_analysis/examples/witten_doublet.json --output-dir runs
python -m quantum_analysis --backend python currents --model quantum_analysis/examples/sm_fields.json --current-config quantum_analysis/examples/sm_lepton.json --output-dir runs
python -m quantum_analysis --backend python currents --model quantum_analysis/examples/sm_fields.json --current-config quantum_analysis/examples/sm_currents.json --output-dir runs
```

每次分析在输出目录内新建子目录。标准输出的 `report_json` 和 `report_markdown` 指向完整 JSON 结果和英文逐场报告。成功生成报告时退出码为 0，即使物理检验发现非零系数也如此。输入格式错误时退出码为 2。默认 `--backend auto` 使用共享计算后端，`--backend python` 可以在没有 C 编译器时运行。

### 如何判断结果

- `anomalies` 检验局域连续规范反常、与引力的混合反常以及普通自旋流形上的 SU(2) 与 Sp Witten 模二反常。三代标准模型示例的 7 项均为零。单个左手 SU(2) 双重态的 Witten 系数为 1。
- 单个流的 `currents` 配置形如 `{"charges":{"L":1,"ec":-1}}`。这会计算一次全局流 X 插入和两个连续规范流或引力之间的混合系数。示例轻子数流的弱群、超荷和引力混合系数依次为 3/2、−3/2 和 3。全局流的非零混合系数不能直接判为规范理论不自洽。
- 这两类报告的 `status` 为 `passed` 时，已检验项均为零。`failed` 表示至少一项非零。`partial` 表示检验不完整，且暂未发现非零项。始终检查 `complete` 和 `diagnostics`。即便某项已失败，仍可能有其他项目未完成。`checks` 中以有理数字符串保留总系数与逐场贡献。未能求出的系数为 `null`。

## 搜索候选流的线性组合

```json
{
  "currents": [
    {"id":"B", "charges":{"Q":"1/3", "uc":"-1/3", "dc":"-1/3"}},
    {"id":"L", "charges":{"L":1, "ec":-1}}
  ],
  "target": ["uc", "dc", "dc", "uc", "dc", "dc"]
}
```

`target` 是用来计算总电荷的场乘积，以 `~` 表示共轭，如 `["~L","L"]`。目标只用于电荷约束，程序不会检查其张量收缩、规范不变性或拉氏量中是否存在该项。流的电荷按规范化后的场名给出，遗漏项按零处理，只接受精确整数或有理数字符串。实多重态的连续整体相位电荷必须为零。Dirac 场会展开成两个左手 Weyl 载体，需分别给出载体的电荷。

在给定候选流的有理张成空间内，程序求解混合反常矩阵的核，优先选取让目标带电且所有已检验混合系数为零的方向。搜索报告中 `status=complete` 代表搜索完成。具体判断见 `selected`。

| `selected.kind` | 含义 |
| --- | --- |
| `all_tested` | 已检查的规范及引力混合系数均为零 |
| `gauge_only` | 连续规范混合系数均为零，引力混合系数非零 |
| `charged_only` | 目标带电，至少一个规范混合系数非零 |
| `partial` | 覆盖不完整，保留候选方向供复查 |

搜索完成且 `selected=null` 表示目标在给定空间内恒为中性。搜索未完成时，需要查看诊断信息。搜索不保证所选方向唯一。

示例中的六夸克场乘积 $(u^c d^c d^c)^2$ 的重子数为 −2，轻子数为 0，因此在所选方向 `−3 B + 3 L` 下的电荷为 6。规范混合项为零，引力混合项为 9，因此 `selected.kind=gauge_only` 且 `selected.status=failed`。

## 独立循环群反常

```powershell
python -m quantum_analysis --backend python discrete --model quantum_analysis/examples/spin_z3.json --factor Z3 --output-dir runs
python -m quantum_analysis --backend python discrete --model quantum_analysis/examples/spin_z3_triplet.json --factor Z3 --output-dir runs
python -m quantum_analysis --backend python discrete --model quantum_analysis/examples/spin_z2_flux.json --factor Z2 --output-dir runs
```

```python
from physics_core import Model
from quantum_analysis import analyze_discrete

model = Model.from_file("quantum_analysis/examples/spin_z3_triplet.json")
result = analyze_discrete(model, "Z3")
for row in result["checks"]:
    print(row["kind"], row["numerator"], row["modulus"], row["value"], row["phase_turns"])
```

`--factor` 指定场表中 `kind=cyclic` 的因子 ID。支持 `role=gauge` 和 `role=global`。后一种情况下，非零指标可限制该全局对称性的规范化，不能据此判定当前规范理论不自洽。`anomalies` 保留原有的连续规范和 Witten 模二检验。即便 `discrete` 通过，模型含离散规范因子时 `anomalies` 仍会标注未覆盖该因子。需要分别阅读两份结果。

| 示例 | 专项结果 | 物理检查 |
| --- | --- | --- |
| `spin_z3.json` | `passed` | 一对由 Dirac 场展开的左手 SU(2) 双重态，5 项余数均为零 |
| `spin_z3_triplet.json` | `failed` | 三个电荷为 1 的左手单态，三次项为 60 mod 18 = 6，引力项为零 |
| `spin_z2_flux.json` | `failed` | 只有透镜空间和磁通的混合检验非零，相位为半圈 |

### 计算规则

假定四维普通自旋流形，内部循环群是独立的幺正因子，与费米子宇称没有对角识别。只计输入 Weyl 费米子的反常贡献。$s$ 是 $0,\dots,n-1$ 内的循环群电荷，$d$ 包含味重数和所有内部表示维数，$Q_a$ 是第 $a$ 个规范 U(1) 的电荷除以该因子的 `charge_unit`。该单位必须对应实际允许的整数磁通格。未声明时 Physics Core 使用输入谱中所有电荷的有理数最大公因子，全零时取 1。若有未列出的更小单位，需在场表中显式指定。

下表给出单个左手多重态对分子的贡献，右手取反。先求和再取模。JSON 的 `numerator`、`modulus`、`value` 和 `phase_turns` 分别表示总分子、模数、非负余数和以圈为单位的相位。相位为余数除以模数。`contributions` 保留未取模的逐场分子。各行共同检验给定对称性，行数不表示独立反常类别的个数。

| `kind` | 分子贡献 | 模数 | 检验背景 |
| --- | ---: | ---: | --- |
| `Zn_cubic` | $(n+1)(n+2)d s^3$ | $6n$ | 纯循环群三次指标 |
| `gravity2_Zn` | $2ds$ | $n$ | 混合引力指标 |
| `G2_Zn` | $2T_G(R)(d/\dim R_G)s$ | $n$ | $S^1\times S^4$ 上单连通覆盖群的单位瞬子 |
| `U1_U1_Zn` | $d Q_a Q_b s$ | $n$ | $S^1\times S^2\times S^2$ 上的磁通，包括 $a=b$ |
| `U1_Zn2` | $d Q_a s(n-s)$ | $2n$ | 三维透镜空间 $L^3(n;1,1)\times S^2$ 上的磁通 |

前两项采用 [Hsieh 式 (2.31)–(2.32)](https://arxiv.org/abs/1808.02881) 的普通 $\mathrm{Spin}\times\mathbb Z_n$ 指标。其余三项是选定直积背景上的必要条件。计算相对于平凡循环群背景的相位，采用 [García-Etxebarria 与 Montero 式 (4.2)、(4.5)、(4.19)](https://arxiv.org/abs/1808.00009) 的透镜空间公式和乘积公式。具体代入如下。

- 单位瞬子的手征指标取 $2T_G(R)$。两个球面分别取一个单位磁通时，若来自同一个 U(1)，四维指标为 $Q_a^2$。若来自不同因子，指标为 $Q_aQ_b$，交叉项只计一次。
- 在三维透镜空间选择 $\sqrt{\det\tau}=\lambda$ 对应的自旋提升。相对 $\eta$ 值是 $\frac1n\sum_{\lambda^n=1,\lambda\ne1}(\lambda^s-1)\lambda/(1-\lambda)^2$。该函数在 $s=0,n$ 为零，内部二阶差分为 $-1/n$，所以等于 $s(n-s)/(2n)$。乘以第二个因子上单位磁通的指标 $Q_a$ 即得最后一项。偶数阶也保留 $2n$ 的模数。

`complete=true` 只表示完成所列检验。即使所有余数为零，也没有证明任意规范丛和任意拓扑背景上无反常。若有其他离散因子、只检验了可提升的群商背景、遇到不支持的费米子自旋，或目标是未指定循环电荷的有限群目录表示，则 `complete=false`。此时如已发现非零项，`status=failed`，否则 `status=partial`。无法计算的条目记为 `null`。

单因子 `discrete` 不适用于自旋与内部群的对角商、非自旋流形或一般多离散因子联合分类。规范群商可能允许额外的分数磁通和不可提升的丛。没有声明整体形式的简单李代数按单连通覆盖群处理。没有把 Green–Schwarz 耦合、额外拓扑扇区、体相流入或其他反常抵消机制加入谱的结果。`discrete` 只需维数和二次指标，不需要枚举权，通用选项 `--max-weights` 不影响这些数值。

## 0.3.0 引入的三个离散任务

```powershell
python -m quantum_analysis joint --model quantum_analysis/examples/joint_z3.json --factors A B
python -m quantum_analysis twisted --model quantum_analysis/examples/twisted_z4.json --factor R
python -m quantum_analysis match --model quantum_analysis/examples/match_uv.json --ir-model quantum_analysis/examples/match_ir.json --embedding quantum_analysis/examples/match_embedding.json
```

```python
from physics_core import Model, CyclicEmbedding, read_model_document
from quantum_analysis import analyze_joint, analyze_twisted, match_discrete

def load(name):
    return Model.from_file("quantum_analysis/examples/" + name + ".json")

joint = analyze_joint(load("joint_z3"), ["A", "B"])
twisted = analyze_twisted(load("twisted_z4"), "R")
uv, ir = load("match_uv"), load("match_ir")
embedding = CyclicEmbedding.from_document(
    uv, ir, read_model_document("quantum_analysis/examples/match_embedding.json"))
match = match_discrete(uv, ir, embedding)
assert joint["failed_subgroups"] == 1
assert twisted["checks"][0]["phase_turns"] == "1/16"
assert match["embedding_id"] == embedding.embedding_id and match["status"] == "matched"
```

### 多循环群限制

`joint` 要求至少两个不同的显式循环因子，取普通自旋结构。Physics Core 枚举直积的每个非平凡循环子群一次，并限制表示。对 $g=(k_i)$、$k_i\in Z_{n_i}$，其阶和相应电荷为

$$
d=\operatorname{lcm}_i\frac{n_i}{\gcd(n_i,k_i)},\qquad
s_g=\sum_i\frac{d k_i}{n_i}s_i\bmod d.
$$

每个子群复用 `discrete` 的单因子指标和与连续规范群的混合检验。反常限制到子群的依据见 [Davighi 等，arXiv:2207.10700](https://arxiv.org/abs/2207.10700)。同一子群的不同生成元对应自同构，是否为零不随生成元改变，具体分数相位可以改变。本版报告实际采用的生成元。

示例中 $Z_3\times Z_3$ 的三个左手 Weyl 场电荷为 $(1,1),(-1,0),(0,-1)$。两个坐标子群上的余数均为零。对角生成元 $(1,1)$ 给出电荷 $(2,2,2)$，三次指标为 $2/3$ 圈。四个非平凡循环子群中仅此一个失败。即使全部通过，也只说明这些限制条件得到满足。非循环背景下的联合反常仍需另行处理，`scope.full_classification` 设为 false。

`--max-elements` 默认 4096，超过直积群阶上限时不开始枚举。`--max-checks` 默认 20000，计每个子群的通道数乘以费米子多重态数，无费米子时按 1 计。预算不足时，在完整子群之间停止。发现非零项后即便枚举未完成，仍保留 `failed` 和 `complete=false`。

### 自旋与内部中心的对角商

只有明确知道 $Z_{2m}$ 中的二阶元素等于费米子宇称时才使用 `twisted`。仅凭阶数为偶数无法决定这一点。程序对所有场检查费米子电荷为奇数、玻色子电荷为偶数，违反任一条件即拒绝。令 $\Delta s_j$ 表示计入味和旁观群维数的左手减右手电荷 $j$ 次幂和。按照 [Hsieh，式 2.49–2.50](https://arxiv.org/abs/1808.02881)，两个指标为

$$
\frac{(2m^2+m+1)\Delta s_3-(m+3)\Delta s_1}{48m}
\pmod 1,\qquad
\frac{m\Delta s_3+\Delta s_1}{2m}\pmod 1.
$$

两项须同时为零，可能彼此关联。给单个电荷 1 的左手 Weyl 场取 $Z_4$，得到 $1/16$ 和 $3/4$ 圈。复制成 16 个相同场后两项均为零。其他内部群的背景均取平凡值，不将普通自旋结构下的混合公式套用到对角商。

### 离散破缺后的反常匹配

给定 UV 和 IR 场表，以及从 IR 循环因子到 UV 直积的嵌入。`--embedding` 接受 Physics Core 输出的完整记录或最小 JSON。

```json
{"uv_generator":{"A":2},"ir_factor":"H"}
```

这将 IR 的 $Z_3$ 生成元映到 UV 的 $Z_6$ 元素 2。Physics Core 核对像的阶、双方模型标识及嵌入标识。未列出的 UV 循环分量取零。先限制 UV 场的电荷，再逐项计算两侧相位差 $\alpha_{\rm UV}|_H-\alpha_{\rm IR}\pmod 1$。比较同一生成元时必须保持其方向。报告 `uv_restricted` 和 `ir` 包含逐场贡献，`checks` 给出两侧相位和差值。

- 普通模式 `structure="spin"` 使用单因子全部指标。连续规范群默认按标识对应，允许用 `gauge_map` 指定从 UV 到 IR 的连续规范因子名称双射。比较必须具有相同的群声明和电荷单位。不兼容的连续背景报告覆盖不完整，其他离散群取平凡背景。
- `structure="twisted"` 只处理一个从 IR 到 UV 同类型扭曲循环群的嵌入。核验两端全体场的自旋电荷条件及中心映射，检验纯扭曲指标。该模式不接受 `gauge_map`。
- 这两项选项可以写在嵌入 JSON 顶层，或作为 `match_discrete` 的同名关键字参数，不能重复给出。复算时还需保留 `configuration`，嵌入 ID 只绑定群映射。
- `matched` 表示已列贡献相同，双方都可能非零。示例中的三次和引力项分别为 $1/9$ 和 $2/3$ 圈。另两个费米子限制到 $Z_3$ 后电荷互为相反数。`mismatched` 表示至少一项不同，`partial` 表示未覆盖完整且尚未发现差异。
- 这里只比较指定背景下的费米子反常。额外无质量自由度、Wess–Zumino 项和拓扑扇区均可能改变结论。`match` 不求破缺链、不推导 IR 场表，也不验证指定真空是否真的实现该嵌入。

## 共享模型与报告交接

```python
from physics_core import Model, read_model_document
from quantum_analysis import analyze_anomalies, analyze_currents, mixed_rephasing_anomalies

model = Model.from_file("quantum_analysis/examples/sm_fields.json")
gauge = analyze_anomalies(model)
lepton = mixed_rephasing_anomalies(model, {"L": 1, "ec": -1})
currents = analyze_currents(model, read_model_document("quantum_analysis/examples/sm_currents.json"))
assert gauge["model_id"] == lepton["model_id"] == currents["model_id"]
```

上述分析函数和 `analyze_discrete` 均接受原始场表字典。`--model` 读取原始场表 JSON。也可将它替换为 `--report <report.json>`，这只读取上游结果中的 `structured_input`，并校验 `model_id`。如果上游做过自发破缺，输入场表可能仍是 UV 模型。检查 IR 模型时应显式提供破缺后的独立场表。旧报告缺失标识时需显式指定 `--allow-unverified-report`，结果会标注无法验证上游标识。这个选项不能跳过不匹配的标识。

`model_id` 标记规范化模型。`source_model_sha256` 标记本次输入场表的规范 JSON 摘要。通过报告交接时，后者对应 `structured_input`，上游原始场表的摘要单独记录在 `input_report.upstream_source_model_sha256`。二者可以不同。

## 约定与边界

左手 Weyl 贡献取正，右手取负。计入味重数、旁观群维数和有限群表示维数。长根平方取 2，SU(N) 基本表示的二次指标为 1/2，SU(N ≥ 3) 基本表示的三次指标为 1。U(1) 电荷沿用输入归一化。系数不含共同的耦合常数与几何因子。

候选流应已在经典层面确定。此处不验证经典对称性、真空保持性、X³ 和两次 X 插入，不能据此断定可将 X 规范化或存在全阶保护。离散任务的覆盖范围见上文。一般有限群、一般群商和非自旋流形的反常分类仍未覆盖。未包含圈振幅、自动生成重整化群方程、数值演化、Wilson 系数匹配或具体现象计算。常规 `anomalies` 或 `currents` 遇到离散规范群、未支持的手征载体或超出预算时，报告会标明覆盖缺口。可通过 `--max-weights` 调整权枚举上限，`currents` 还接受 `--max-operations` 限制候选矩阵及求核运算。
