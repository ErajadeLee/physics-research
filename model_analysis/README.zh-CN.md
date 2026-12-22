# Model Analysis 0.19.0

[English](README.md)

[component-vacuum](COMPONENT_VACUUM.md) 检验多标量模型的候选点、全空间树级曲率及标量宇称。[单态–三重态示例](ST_POINT.md) 给出具体参数点的独立解析证明。新命令接受 --action 和 --config。

新增 [inert-vacuum](INERT_VACUUM.md)，比较指定实双重态树级势的全部规范轨道，区分 $Z_2$、电荷与通常的电弱真空。

## 0.17.0 引入的功能

| 任务 | 能回答的问题 | 会话方法 |
| --- | --- | --- |
| [classify-cp](CP_CLASSIFICATION.md) | 作用量、背景、全局真空是否保持 CP | `classify_cp` |
| [vacuum-stability](VACUUM_STABILITY.md) | 经典势是否有下界，给定点是否为全局最低 | `vacuum_stability` |
| [export-rge](EXPORT_RGE.md) | 将作用量转成可供独立引擎读取的正则分量 | `export_rge` |

三个任务均需要 SymPy。经典模块不导入 Physics RGE。

## 0.16.0 新功能

| 任务 | 输入与证据 | 接口 |
| --- | --- | --- |
| [Spurion 次数](SPURIONS.md) | 作用量、目标算符和破缺参数，返回最低允许总次数与同阶组合 | `spurions` |
| [独立参数计数](PARAMETER_COUNT.md) | 选择作用量扇区和基底块，给出一般点换基轨道秩、界与参数维数 | `parameter-count` |
| [经典保护检验](PROTECTION.md) | 从共同生成元反推参数关系，输出可用于独立计算的关系记录 | `protection` |

Python 接口为 `AnalysisSession.spurions`、`parameter_count` 和 `protection`。第一项仅需基础安装，后两项用 SymPy。三个任务都可在未安装量子程序的环境运行。另可将关系记录交给量子程序检验已给定的重整化群方程。

## 0.15.0 引入的功能

| 任务 | 模型层负责 | 复用的公共能力 |
| --- | --- | --- |
| [multistrata](MULTISTRATA.md) | 从经典局域作用量导出多实参数变分矩阵，解释各层的维数并回放指定点 | Physics Core 的多项式理想、精确矩阵秩条件 |
| [search-cp](BASIS_SEARCH.md) | 构造候选 CP 并调用已有逐项 CP 检验，可要求保持指定背景 | 同时交织与相位方程 |
| [search-equivalence](BASIS_SEARCH.md) | 两个固定局域作用量的换基搜索，复用逐项等价性判定 | 两种搜索共用相同的矩阵与相位算法 |
| [chains](CHAINS.md) | `--export-cyclic` 只导出已核验端点的循环子群映射 | 核心绑定 UV/IR 模型与生成元，不调用量子程序 |

`AnalysisSession` 新增 `multistrata`、`search_cp` 和 `search_equivalence`。继续提供给定 $X$ 的 `cp`、指定变换的 `equivalence`、单实参数的 `strata`。固定矩阵验证和自动搜索共享逐项检验，后者有界且可能返回 `undetermined`。

```powershell
python -m model_analysis multistrata --model model_analysis/examples/st_symmetry_fields.json --multistrata-config model_analysis/examples/multistrata_st.json
python -m model_analysis search-cp --model model_analysis/examples/cp_pair.json --cp-config model_analysis/examples/search_cp_quartic.json
python -m model_analysis search-equivalence --model model_analysis/examples/cp_pair.json --right-model model_analysis/examples/cp_pair.json --equivalence-config model_analysis/examples/search_equivalence_quartic.json
```

以上三个任务需要可选的 SymPy。它们不使用 Quantum Analysis。`anomalies` 为历史兼容命令，`symmetries` 的量子复核是唯一的可选联动路径。三个新增的量子命令仅在独立包注册。

## 0.14.0 引入的功能

| 命令 | 检查的问题 | 范围 |
| --- | --- | --- |
| [equivalence](EQUIVALENCE.md) | 两张场表或两个指定参数点的局域作用量是否等价 | 验证映射与精确换基。没有充分证据时报告 `undetermined` |
| [strata](STRATA.md) | 哪些实参数值使连续味对称性维数提高 | 一维仿射族，附最大秩子式和逐根核验 |
| [cp](CP.md) | 一个给定的广义 CP 是否保持作用量和指定背景 | 检验指定矩阵和 CP 平方，假定拓扑项系数为零 |

新增会话入口 `session.equivalence(right, config)`、`session.strata(config)` 和 `session.cp(config)`。结构比较不需要 SymPy。涉及参数的比较、分层和 CP 检验使用与 `flavour` 相同的 SymPy 环境。Physics Core 提供 `Basis`、`ParameterPoint` 和精确的块变换。模型 ID 不等时，仍可以另行比较结构或物理作用量。

```powershell
python -m model_analysis equivalence --model model_analysis/examples/equivalence_left.json --right-model model_analysis/examples/equivalence_right.json --equivalence-config model_analysis/examples/equivalence_config.json
python -m model_analysis strata --model model_analysis/examples/st_symmetry_fields.json --strata-config model_analysis/examples/strata_st.json
python -m model_analysis cp --model model_analysis/examples/cp_pair.json --cp-config model_analysis/examples/cp_pair_config.json
```

循环群反常新增独立入口 `python -m quantum_analysis discrete --model quantum_analysis/examples/spin_z3.json --factor Z3`。仍保留常规连续群反常及全局流任务的原覆盖声明。

## 独立安装和联合分析

从仓库根目录安装整套程序。Model Analysis 依赖 Physics Core 0.7.0。Quantum Analysis 0.7.0 提供反常计算。

```powershell
python -m pip install .
```

`symmetries --quantum off` 只计算经典选择定则。默认 `auto` 在能加载匹配版本时同时检验反常，否则标记 `not_available`。`required` 必须有量子模块。原 `anomalies` 命令和 Python 调用保留为转发入口，缺少该模块时给出安装提示。损坏的依赖和版本错误会显式报错。任务完成状态与是否通过反常检验要分开读取。

```python
from physics_core import Model
from model_analysis import AnalysisSession
from model_analysis.symmetries import analyze_symmetries
from quantum_analysis import analyze_anomalies

m = Model({"include_sm": True, "fields": []})
session = AnalysisSession(m)
lag = session.lagrangian()
classical = analyze_symmetries(m, quantum="off")
checks = analyze_anomalies(Model.from_report(lag))
assert lag["model_id"] == classical["model_id"] == checks["model_id"]
```

`AnalysisSession` 复用已完成的拉氏量与指定背景的破缺报告。`flavour(config)`、`break_model(background)`、`spectrum(background, config)`、`chains(ir, config)` 使用同一模型。会话默认每阶段最多保留 4 份结果，可传 `capacity` 调整。`cache_info()` 检查命中，`clear_cache()` 清空。更改背景、后端或预算将重新判定能否复用。每次重新计算参数点相关的谱和味对称性。

`model_id` 表示输入场表。破缺链另列 `uv_model_id` 和 `ir_model_id`。分析指定低能理论的反常时需使用该低能理论自己的场表。独立复核方法见源码仓库的 `docs/benchmarks.md`。

## 味旋转与隐含连续对称性

新增 `flavour` 命令和 `model_analysis.flavour.analyze_flavour`，使用 SymPy 精确计算。按相同表示构造可混合场块，接受质量矩阵、Yukawa 和独立耦合，给出换基后的系数、连续李代数、规范冗余及指定 VEV 的稳定子。字段和算例见 [FLAVOUR.md](FLAVOUR.md)。

```powershell
python -m model_analysis flavour --model model_analysis/examples/flavour_pair.json --flavour-config model_analysis/examples/flavour_pair_config.json
```

只提供场表时，求所有独立相互作用共同保留的固定变换。给出精确参数点时，求该点的稳定子。没有提供 VEV 时不推断真空。只搜索与所有已声明内部群对易的连续味变换，不推断全局群形或量子稳定性。

## 当前范围

运行 `python -m model_analysis scope` 可列出本版入口。`mode` 为 `model_analysis_only`，`phenomenology_enabled` 与 `external_task_fallback` 均为 `false`。查询无需载入原生计算库。在 Python 中可调用 `from model_analysis.scope import analysis_scope` 后读取 `analysis_scope()`。

保留群表示、场与相互作用、经典拉氏量、指定破缺、树级谱与质量基、破缺链、选择定则和可选反常检验。可以判断一个场乘积的相位和允许的收缩。算符被允许时，系数仍可能为零。这里不计算衰变率、截面、过程振幅、丰度或拟合实验数据。

本版没有调用外部唯象任务的开关。所有命令均限定在上面查询到的清单内。旧输入只转换场表，`metadata` 只保留说明，不能用来启动任务。张量输入只接受 `generators`、`dimensions`、`exchanges` 和可选的 `metadata`。

## 规范反常、重相位对称性与选择定则（0.11.0）

安装 Quantum Analysis 后，运行 `anomalies` 可直接从手征场表计算连续规范反常、引力混合系数和普通 SU(2) 与 Sp 的 Witten 奇偶性。运行 `symmetries` 可求经典 Abelian 重相位群、扣除已声明的相位作用、检查指定非零 VEV 下的残余相位，并寻找能禁止目标场乘积的最小相互作用块关闭集合。两个命令生成完整 JSON 和英文 Markdown。

```powershell
python -m model_analysis anomalies --model model_analysis/examples/sm_fields.json
python -m model_analysis symmetries --model model_analysis/examples/st_symmetry_fields.json --symmetry-config model_analysis/examples/st_symmetry_config.json
```

输入格式和实测案例见 [SYMMETRIES.md](SYMMETRIES.md)。每个场多重态共用一个相位。小耦合检查给出经典对称性增强证据，连续流的混合反常单独列示。`symmetries` 继续使用共用相位，非对角味旋转请用 `flavour`。任意离散规范反常与全阶辐射稳定性仍在研究。

Python 管理模型、精确代数数和任务，C99 加速根系生成和 Weyl 维数计算。默认主流程不需要 Wolfram，不导入或调用 UVBuilder。

## 独立 UV、IR 模型之间的破缺链（0.10.0）

新增 `chains --uv-model ... --ir-model ...`：精确核对两个独立模型的物质表示限制，搜索有界的正则 Lie 嵌入和有限群单射同态，求实现目标稳定子的标量 VEV，并从累积 VEV 子集生成稳定子包含图与候选链。支持显式嵌入/VEV、明确声明省略的 IR 场，以及可选的同一组 UV 势能参数下各阶段 tadpole 和局部曲率检查。输出 `chains.json` 和 `chains.md`。

SU(5)→标准模型代数、Spin(10) 的两种中间 VEV 顺序及 A4→Z3 示例见 [CHAINS.md](CHAINS.md)。`found` 是报告范围内的运动学连接证据；全局群拓扑、重场积分、Wilson 系数匹配及热史不在认证范围。自动搜索是有界搜索，未找到不代表不存在。

## 树级质量谱与质量基作用量（0.9.0）

运行 `python -m model_analysis spectrum --model ... --breaking ... --spectrum-config point.json`，或用 `--broken-model` 复用破缺报告。新流程输出所有实标量方向的 tadpole、标量/规范/费米子质量矩阵、带动能归一化的数值质量基或验证过的精确质量基，以及完整的旋转相互作用。参数不足时明确输出条件式符号基。详见 [使用说明及可复现实例](SPECTRUM.md)。不包含规范固定、圈修正或全局真空搜索。

## 运行

从包含 `model_analysis` 的项目根目录运行。需要 Python 3.10+；可移植群论核心只使用标准库；新增 spectrum 流程需要 NumPy 和 SymPy，安装方式见 [SPECTRUM.md](SPECTRUM.md)。使用 C 加速时需要 GCC 或 Clang，首次计算自动编译本机动态库。可用 `PHYSICS_CORE_CC` 或 `MODEL_ANALYSIS_CC` 指定编译器路径。

```powershell
python -m model_analysis --backend native backend
python -m model_analysis group A 2 --labels 1 1 --tensor 1 1
python -m model_analysis lagrangian --model model_analysis/examples/sm_fields.json
python -m model_analysis break --model model_analysis/examples/sm_fields.json --breaking model_analysis/examples/sm_ewsb.json
python -m model_analysis chains --uv-model model_analysis/examples/chain_su5_uv.json --ir-model model_analysis/examples/chain_su5_ir.json --chain-config model_analysis/examples/chain_su5_config.json
python -m model_analysis tensors --input model_analysis/examples/su2_tensor.json
```

`--backend auto` 默认尝试 C，编译或加载失败时使用 Python 并记录诊断。`native` 强制要求 C 可用；`python` 强制纯 Python。后端选择不改变精确计算语义。已编译文件缓存在包内 `_build`，更换 C 源码会生成新的文件。

以下命令直接读取[内置有限群目录](../physics_core/data/PROVENANCE.md)，分别计算 A₄ 的三重态张量积和含 A₄ 因子的模型。

```powershell
python -m model_analysis finite 12 3 --tensor 4 4
python -m model_analysis analyze --model model_analysis/examples/su3_a4.json
```

## 生成拉氏量

`lagrangian` 接收与 `analyze` 相同的场表，输出 `lagrangian.json` 和 `lagrangian.tex`。默认生成四维 Minkowski（`[1,3]`）下、质量维数至多四的经典规范不变作用量，适用于标量、Weyl/Dirac 费米子和规范场。连续因子设为 `role: "gauge"` 时自动创建规范连接。全局及有限因子通过表示约束局部算符。

- `local_terms` 给出标量势、费米子质量、Yukawa 的精确分量收缩。每个独立张量配一个符号耦合。JSON 记录 Hermitian 基或共轭多项式。
- `matter_kinetic` 和 `gauge` 给出物质动能、协变导数、规范场强、结构常数和动能度规。直接展开 $D_\mu$ 和 $F_{\mu\nu}$ 即得规范顶点。多个 $U(1)$ 包含动能混合及正定条件。
- `field_basis` 记录生成元、表示度规和实场约束。动能选择味空间单位矩阵。分量指标均从零开始，使用 JSON 给出的顺序。真空常数项和局部全导数 $F\widetilde F$ 项独立保存。

`status: complete` 表示在上述范围内全部完成。`partial` 记录达计算预算的算符、表示或规范因子。可调整 `--max-components`、`--max-entries`、`--max-rep-dimension`、`--max-gauge-generators`、`--max-weights`、`--max-monomials`。显式表示和张量的预算比计数模式更紧。含外部矩阵的有限群数据须含生成元矩阵及可供精确作用和不变度规验证的元素词。

这个命令输出对称相的经典拉氏量。`break` 可在指定标量背景下展开它。量子化规范固定、任意自旋动力学和质量本征基推导属于其他任务。用 `analyze` 可继续对高自旋场做抽象计数。

`analyze` 和 `lagrangian` 均对物理输入做严格校验。额外的 VEV、势能、动能、显式耦合或张量、导数字段与重复 JSON 键会报错；当前 `interactions` 只接收场因子列表，用于额外检查。描述性信息可放在 `metadata`。`lagrangian` 由对称性生成独立符号参数，额外检查的列表不约束其枚举。

## 指定对称性破缺

`break` 读取原模型和一个独立的破缺 JSON，输出 `broken_model.json` 与 `broken_model.tex`。二选一指定背景。

- `vevs` 为标量背景列表。每项包含 `field`、可选 `flavour`（默认为 0）、可选 `amplitude`（实的非零符号）与 `components`。`components` 中的 `indices` 按原模型群因子的顺序填零基分量指标，包含一维因子的位置。`coefficient` 用整数、有理数字符串或与原输出相同的分圆域 JSON。省略振幅时，系数即背景分量的数值。每个场味限一个方向。实场的背景须满足原分量基的共轭约束。
- `target` 为目标连续李代数的具体嵌入。`preserve_factors` 指定保持完整的连续因子。`generators` 用父群的紧生成元名字和实系数组成，父基名称可从原拉氏量报告的 `gauge` 或 `break` 的 `parent_generators` 取得。`fields` 限定允许获得 VEV 的标量，缺省允许所有标量。算法求固定子空间，有限次试探精确方向，验算实际稳定子等于输入目标。`no_fixed_direction` 表示无非零固定方向，`inconclusive` 表示限定次数内未找到实际稳定子等于目标的方向。

标准模型示例的 Higgs 背景为 $\langle\Phi^0\rangle=v/\sqrt{2}$，精确系数使用 $(\zeta_8-\zeta_8^3)/2$。目标示例输入 $Q=T_3+Y$ 并保留色群。`K0` 对应 $i(2T_3)$，`Q` 是 $U(1)$ 因子的紧生成元名。目标求解得到 VEV 方向及独立振幅，输入系数的场规范化由原表示度规记录。

```powershell
python -m model_analysis break --model model_analysis/examples/sm_fields.json --breaking model_analysis/examples/sm_ewsb_target.json
python -m model_analysis break --model model_analysis/examples/st_symmetry_fields.json --breaking model_analysis/examples/scotogenic_ewsb_target.json --max-monomials 10000
```

报告给出连续稳定子的生成元嵌入、括号、在物质和父规范基上的作用，以及可直接读取的对角中心荷。指定有限因子的稳定子按父群元素记录。纯 $U(1)$ 因子的稳定子由整数电荷格得出，包括有限余群。需要核对离散余群阶数时，请显式设置 `charge_unit`。可能存在连续与有限变换的补偿组合，未确定时标为 `partial`。一般非阿贝尔稳定子的全局拓扑不由连续李代数结果确定。

`broken_lagrangian` 逐项保存 $\Phi=\langle\Phi\rangle+\eta$ 后的分量多项式、共轭和原耦合。规范部分使用父群的连接基底。动能以 $D_\mu\eta+B_\mu$ 保存，其中 $B_\mu=\sum_a g A^a_\mu T_a\langle\Phi\rangle$。这保留了规范玻色子的背景双线性和全部涨落，便于继续提取质量矩阵。破缺报告检验背景的对称性；新增 spectrum 流程进一步计算驻点方程、局部二次曲率、质量矩阵与质量基作用量，详见 [SPECTRUM.md](SPECTRUM.md)。独立 UV/IR 的对称性与物质表示匹配已由 chains 接入；低能有效作用量的重场积分和 Wilson 系数匹配尚未实现。

## 本版能力

| 对象 | 支持范围 |
| --- | --- |
| 连续群 | A、B、C、D 任意有效秩及 E6、E7、E8、F4、G2；多个因子及多个 U(1) 的直积 |
| 表示 | 非负 Dynkin 标签；精确维数、共轭、权重数、张量积分解；Python 任意精度整数回退 |
| 有限群 | 内置 312 个阶不超过 60 的群的数据，支持特征标、共轭、融合、至四阶 Schur 幂、生成元矩阵 |
| 外部有限群 | 用 `data_file` 提供相同格式的精确特征标/幂映射数据；显式生成元矩阵可直接用于张量求解 |
| 场 | 四维 Lorentz 标签 `(jL,jR)`、左右 Weyl、Dirac 展开、高自旋、味数、实性、精确荷和循环群相位 |
| 相互作用 | 无导数单项式的精确不变量数；联合处理 Lorentz、内部群、味和 Bose/Fermi 交换；Hermitian 配对 |
| 显式张量 | 对给定精确生成元矩阵求不变量基，包括分圆数系数及交换对称性，逐项验证残差为零 |
| 破缺链 | 独立 UV/IR 物质表示精确匹配；正则 Lie 嵌入与有限群嵌入；VEV 子集稳定子链；可选同参数局部动力学检查 |

维数能处理非常大的表示，不意味着能完整枚举其所有权或张量分量。权、候选单项式和显式张量有可配置资源预算；未完成项必须看 `coverage.unresolved` 和 `status=partial`。

本版不是任意时空维数的 Lorentz/Pin 群实现。内部连续群采用紧致群李代数的有限维表示；部分单因子全局形式可检验下降条件，包括 SU(N) 的循环中心商及 Spin→SO。其他全局形式、跨因子中心商和非连通群需另行实现，显式声明未知形式会报错。

## 模型输入

```json
{
  "schema": 2,
  "name": "SU(2) scalar and Weyl fields",
  "groups": [
    {"id": "weak", "kind": "lie", "family": "A", "rank": 1},
    {"id": "Y", "kind": "u1", "charge_unit": "1/6"},
    {"id": "Z3", "kind": "cyclic", "order": 3}
  ],
  "fields": [
    {"id": "H", "spin": "scalar", "representations": {"weak": [1], "Y": "1/2", "Z3": 0}},
    {"id": "L", "spin": "weyl", "flavours": 3,
     "representations": {"weak": [1], "Y": "-1/2", "Z3": 0}}
  ],
  "interactions": [{"factors": ["~H", "H", "~H", "H", "~H", "H"]}]
}
```

`representations` 按因子 ID 填写：Lie 群为 Dynkin 标签列表，U(1) 为整数或有理数字符串，循环群为整数荷或 `{"phase_turns":"1/3"}`，有限群为特征标表的从 1 开始的 irrep 编号。循环群相位必须满足所声明群的阶；例如 `exp(iπ/3)` 不能作为 Z3 的一维表示，不能静默改为 Z6。

`lorentz:["1/2",0]` 等价于左手 Weyl，`lorentz:{"twice_spins":[1,0]}` 也可用。`kind:"dirac"` 展开成一对左手 Weyl 场，其中第二个取内部共轭。高自旋必须给出 `canonical_dimension`。`reality:"real"` 要求完整内部表示为实表示。`~H` 表示 H 的 Hermitian 共轭。

指定的 `interactions` 会单独验证，包括超过默认枚举维数的算符。默认自动枚举仅到质量维数 4、四个场因子；计数含味重数，给出的是复不变量空间维数，Hermitian 配对按单项式记录。有限群的重复槽循环长度目前限于四。

## Python 接口

```python
from model_analysis import native
from model_analysis.lie import LieGroup

native.configure("auto")
g = LieGroup("A", 64)
dimension = g.dimension([10] * 64)  # 11**2080，2167 位精确整数
product = LieGroup("A", 2).tensor_product([1, 1], [1, 1])
```

旧 SM 场表 (`include_sm`、`su2`、`color`、`y`、`z2`) 可在包内直接转换，无需其他程序。

## UVBuilder 接口

`python -m model_analysis uvbuilder-interface` 仅显示接口说明。`model_analysis.adapters.uvbuilder.UVBuilderAdapter` 必须由调用者显式传入源码目录和 Wolfram 可执行文件才会启动；只保留 dimension/tensor_product 参考操作，不注册为自动后端。此次版本测试不要求该外部程序能运行。

对 `kind="finite"` 的群因子，默认使用 UVBuilder 0.23.0 的内置目录，无需安装 UVBuilder。非空环境变量 `PHYSICS_FINITE_GROUPS` 可以指定与内置快照 SHA-256 摘要相同的副本。路径或摘要错误时会报错。若在本地场表中显式指定 `data_file`，则优先使用该自定义目录。详见[数据说明](../physics_core/data/PROVENANCE.md)。循环群 `kind="cyclic"` 及连续群的计算无需此文件。

## 验证与基准

在源码根目录执行以下命令。完整回归测试需要 GCC 或 Clang 以核对 C99 后端。有限群用例默认使用内置目录。

```powershell
python -B benchmarks/check.py
python -B -m unittest discover -s tests
```
