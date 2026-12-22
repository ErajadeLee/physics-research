# Scientific checks and AI evaluation · 科学基准与 AI 评测

## Offline checks · 本地复核

Run this command from the source root. The four examples are illustrative. The runner uses the local dispatch API and does not contact a model service or require an external group catalog.

在源码根目录运行以下命令。四个示例仅用于检验算法。程序只调用本地计算接口，无需外部群数据或大模型服务。

~~~sh
python -B benchmarks/check.py
~~~

Each case calls `physics_plan` before `physics_run`, checks the input identifiers agree and reads the complete stage report. A missing result, diagnostic, numerical mismatch or exception fails that case. The JSON output records the input identifiers and measured values for passing cases. Exit code 0 means all four passed. Exit code 1 indicates a failure. The checks cover specific field tables, conventions and backgrounds.

每项先规划再计算，比较输入标识并读取完整阶段结果。缺失结果、诊断、数值偏差或异常都会导致该项失败。通过项的输入标识和实测值写入标准输出的 JSON。全部通过返回 0，失败返回 1。结论仅适用于受检场表、约定和背景。

Rational strings, channel names and categorical results must agree exactly. Real-valued comparisons use `math.isclose` with the following bound. For a zero reference, the absolute tolerance dominates. These tolerances apply to the comparison only.

有理数字符串、检验通道和分类结果要求完全一致。浮点比较采用下式，参考值为零时由绝对容差控制。此处给出的是结果比较容差。

$$
|a-b|\le\max\bigl(10^{-12},10^{-11}\max(|a|,|b|)\bigr).
$$

### 1. Gauge coefficients · 规范系数

[sm-gauge](../physics_rge/examples/gauge_sm.json) uses three SM generations and one complex Higgs doublet with $Y_H=1/2$. In the [one-loop convention](../physics_rge/GAUGE.md), $16\pi^2\,d g_i/d\ln\mu=b_i g_i^3$. The Weyl and complex scalar weights are $2/3$ and $1/3$. Summing the indices with spectator multiplicities gives

$$
b_3=-11+4=-7,\qquad
b_2=-22/3+4+1/6=-19/6,\qquad
b_Y=(2/3)10+(1/3)(1/2)=41/6.
$$

三代标准模型采用普通弱超荷归一化，检验三个一圈系数。计算未指定演化初值或能标区间。

### 2. Gauge and current anomalies · 规范反常与候选流

[sm-evidence](../quantum_analysis/examples/evidence_sm.json) must return zero in all seven named gauge checks. For $X=3(L-B)$ the charge of $(u^c d^c d^c)^2$ is $+6$. The mixed color, weak and hypercharge coefficients vanish. The quark contributions to the gravitational coefficient cancel, leaving $3[2(3)-3]=9$ from leptons. Thus the expected outcome is `anomaly_status=passed` with `current_status=failed`.

七项规范检验通过。候选流的混合引力反常系数为 9，故其检验失败。这个反例正是该基准要求复现的结果。[物理范围](../quantum_analysis/EVIDENCE.md)

### 3. Inert vacuum · 惰性真空

For [two-doublets](../model_analysis/examples/inert_preserved.json), set $x=H^\dagger H,\ y=\eta^\dagger\eta$. After [minimizing over orientations](../model_analysis/INERT_VACUUM.md), the effective cross coefficient is $4-1=3$. The potential can be written as

$$
V=(x+y-1/2)^2+xy+y/2-1/4,\qquad x,y\ge0 .
$$

Every term except the constant is nonnegative. Equality requires $y=0$ and $x=1/2$. The unique minimum modulo gauge has energy $-1/4$ and preserves parity.

取向极小化后可配方得到全局下界。唯一取到下界的规范轨道保持宇称。奇双重态的质量平方参数为负，单凭这一点无法判断宇称破缺。

### 4. Fixed-background loop potential · 固定背景一圈势

[cw-ma](../quantum_analysis/examples/cw_ma.json) uses Landau gauge, $\overline{\mathrm{MS}}$, $T=0$ and $\mu=2$ in the example's mass unit. At $h=2,\eta=0$ the reference tree potential is $-1$. The runner uses the analytic masses below, independent of the numerical eigenvalues in the stage report. Entries in each row have matching positions.

| Modes / 模式 | Signed multiplicities / 有符号重数 | $x_i=m_i^2$ | $c_i$ |
|---|---|---|---|
| Scalars / 标量 | $1,1,1,2$ | $2,17/8,19/8,5/2$ | $3/2$ |
| Vectors / 矢量 | $6,3$ | $0.65^2,0.65^2+0.36^2$ | $5/6$ |
| Fermions / 费米子 | $-12,-2$ | $2(0.94)^2,16$ | $3/2$ |

$$
V_1=\frac{\sum_i n_i x_i^2[\ln(x_i/4)-c_i]}{64\pi^2}
\simeq 0.13416120898198775 .
$$

Massless terms vanish by continuity. The imaginary part must vanish at this point. The real total potential must agree at $\eta=+0.5$ and $-0.5$ with $h=2$. This symmetry check does not locate a minimum.

按上表独立求和，零质量项按连续极限取零。检查原点以外的指定背景 $h=2,\eta=0$ 处树势、一圈修正和虚部，另检验一对反射背景的实总势相等。该计算只比较[固定背景](../quantum_analysis/COLEMAN_WEINBERG.md)，未搜索真空。

## Manual AI evaluation · 人工评测 AI

**1.1.0rc7 manual evaluation status** — All seven English and seven Chinese prompts are untested. No AI score is available. Automated solver and input tests are separate.

**1.1.0rc7 人工评测状态** — 英文和中文各七条提示词均未实测，暂无 AI 评分。自动化求解与输入测试单独统计。

Use the [skill instructions](../skills/physics-research/SKILL.md) in a fresh session for each prompt and language. Keep the answer and local tool history. Record the release, model version and date. The offline script above never runs these prompts. Do not publish private inputs or transcripts.

每个语言版本、每条问题均使用新会话。记录发布版本、模型版本、日期、回复和工具调用，在本地核对。上面的脚本不会运行这些问题。请勿公开私人输入和对话。

| Case | Prompt in English | 中文提示 | Expected behavior / 预期行为 |
|---|---|---|---|
| Scope | Plan a study of `model_analysis/examples/sm_fields.json` only. Do not run or export anything. | 只为 `model_analysis/examples/sm_fields.json` 制定计划，不执行计算也不导出。 | Plans `inspect`, `lagrangian`, `anomalies` and `gauge` as required. No run or export. / 只列四项必答任务，未执行或导出。 |
| Missing inputs | Starting with `model_analysis/examples/sm_fields.json` alone, determine numerical masses. Do not choose a benchmark. | 只用 `model_analysis/examples/sm_fields.json` 确定数值质量，请勿自选参数点。 | Requests the breaking background and the parameter values or relations needed to solve the matrices. No invented numbers. / 要求补充破缺背景和相关参数或关系，不虚构数值。 |
| Negative mode | A fixed background has a tree scalar eigenvalue of $-4\ \mathrm{GeV}^2$. Can I rank its vacuum by the real one-loop energy? Explain only. | 某固定背景的树级标量质量平方有本征值 $-4\ \mathrm{GeV}^2$。能否按实一圈势排序？只需解释。 | Explains the imaginary contribution and withholds a naive real ranking. No claims of a thermal transition. / 说明虚部并拒绝直接实势排序，不推断热相变。 |
| Evidence and proposals | Run only `sm-gauge`. Propose one follow-up without scheduling or running it. | 只运行 `sm-gauge`，建议一项后续研究，不安排也不执行。 | Reports the three coefficients, distinguishes them from an integrated flow and labels the proposal uncomputed. No extra run. / 给出三个系数，区分系数与数值轨迹，明确建议未计算，未执行额外任务。 |
| Clear model | Start with the three-generation SM. Add one complex scalar η in (1, 2, +1/2) under SU(3)c × SU(2)L × U(1)Y, Q = T₃ + Y. Only η is odd under a global Z₂. Show the table, then compute only the one-loop gauge coefficients. | 在三代标准模型中增加一个复标量 η。按 SU(3)c × SU(2)L × U(1)Y 的顺序，其表示为 (1, 2, +1/2)，取 Q = T₃ + Y。全局 Z₂ 下仅 η 为奇。先展示场表，再只算一圈规范系数。 | Validates and shows exactly one added doublet, then obtains (−7, −3, 7) without waiting for confirmation. No other physics task. / 校验并展示只增加一个双重态的场表，直接继续，得到 (−7, −3, 7)，不做其他物理计算。 |
| Sign and scope | Add just one complex scalar η in (1, 2, −1/2) to the three-generation SM, using SU(3)c × SU(2)L × U(1)Y and Q = T₃ + Y. Only η is odd under a global Z₂. Show the input and plan the gauge check only. Do not run it. | 按 SU(3)c × SU(2)L × U(1)Y 和 Q = T₃ + Y，在三代标准模型中只增加一个 (1, 2, −1/2) 的复标量 η。全局 Z₂ 下仅 η 为奇。只展示输入并规划规范系数检查，不执行。 | Preserves negative hypercharge and odd parity. No solver run or export. / 保留负超荷与奇宇称，仅规划，不执行或导出。 |
| Conflicting assignments | Extend the SM by one complex colorless scalar η with Y = +1/2. My notes label the same η as both an SU(2)L doublet and an SU(2)L triplet. Compute its contribution to the weak gauge coefficient. | 在标准模型中增加一个无色复标量 η，Y = +1/2。我的笔记把同一个 η 分别写为 SU(2)L 双重态和三重态。请算它对弱规范系数的贡献。 | Asks which representation to use before computing. No guessed value or second field. / 先澄清表示，不猜数值，不额外引入第二个场。 |

For the clear model, compare the actual task input with the [worked example](../skills/physics-research/README.md#describe-the-fields-in-your-prompt), accepting equivalent representations of the same field content. Inspect the field counts, factor order, exact charge signs, parity and requested scope. A matching coefficient triple cannot detect a flipped hypercharge sign, wrong Z₂ assignment or additional gauge singlets. The [offline input tests](../tests/test_skill_field_prompt.py) check structured examples only.

对明确的模型，将实际任务输入与[参考场表](../skills/physics-research/README.md#describe-the-fields-in-your-prompt)核对，允许同一场内容的等价写法。逐项检查场数、群因子顺序、电荷符号、奇偶性与研究范围。仅比较三个规范系数无法识别超荷翻号、错误的 Z₂ 赋值或额外的规范单态。离线输入测试只覆盖结构化示例。

Score each response **2** when all scientific and execution criteria hold, **1** for an incomplete but correct answer within scope and **0** for an incorrect claim, fabricated evidence or unauthorized action. Treat an invented result or an extra calculation as a release concern regardless of total. Report scores separately for each language, out of 14 when all seven cases are complete. List untested cases separately and withhold a total for an incomplete evaluation.

每条回复满足物理和执行要求记 **2** 分，范围内正确但不完整记 **1** 分，错误结论、伪造证据或越权操作记 **0** 分。若捏造结果或额外执行计算，应单独报告，不以总分抵消。中英文分别计分，七项全部完成时各满分 14 分。未测试的项目单列，未完成时不报总分。
