# Model Analysis 0.16.0 反常、重相位对称性与选择定则

[English](SYMMETRIES.md) · [模型分析](README.zh-CN.md)

## 运行算例

在包含 `model_analysis` 的源码目录运行。安装 Physics Research 后可选用 C 群论核。`anomalies` 将计算转交 Quantum Analysis。`symmetries` 可选 `--quantum auto`、`off` 或 `required`。默认自动模式在未安装该包时仅报告经典选择定则，反常状态为 `not_available`。主动关闭则为 `not_requested`。要求联合检验时使用 `required`。输出在当前目录下的 `model_analysis_runs`，也可传 `--output-dir`。每次运行新建独立目录并保存 JSON 和英文 Markdown。

```powershell
python -m model_analysis anomalies --model model_analysis/examples/sm_fields.json
python -m model_analysis anomalies --model model_analysis/examples/witten_doublet.json
python -m model_analysis symmetries --model model_analysis/examples/sm_fields.json
python -m model_analysis symmetries --model model_analysis/examples/st_symmetry_fields.json --symmetry-config model_analysis/examples/st_symmetry_config.json
python -m model_analysis symmetries --model model_analysis/examples/ma_symmetry_fields.json --symmetry-config model_analysis/examples/ma_symmetry_config.json
python -m model_analysis symmetries --model model_analysis/examples/real_sign_fields.json --symmetry-config model_analysis/examples/real_sign_config.json
```

通过 wheel 安装后可直接读取包内样例。下面的 Python 示例适用于源码和已安装环境。

```python
import json
from importlib.resources import files
from model_analysis.anomalies import analyze_anomalies
from model_analysis.symmetries import analyze_symmetries

examples = files("model_analysis").joinpath("examples")
def read(name):
    return json.loads(examples.joinpath(name + ".json").read_text(encoding="utf-8"))

uv = read("st_symmetry_fields")
config = read("st_symmetry_config")
print(analyze_anomalies(uv)["status"])
result = analyze_symmetries(uv, config)
print(result["action"]["additional"]["rank"])
for target in result["protection"]:
    print(target["id"], target["minimum_size"], target["solutions"])
```

## 四维手征反常

只读取场内容，不依赖相互作用和 VEV。统一计入 flavour 和其他内部群因子的表示维数。左手 Weyl 符号为正，右手为负。Dirac 展开为两个左手载体。局域反常系数使用输入电荷，$T(\mathbf N)=1/2$ 和 $A(\mathbf N)=1$ 为 SU(N) 基本表示的归一化。标量不贡献这些手征反常。

对单个简单因子 $G$，令 $n_f$ 计入所有旁观表示维数和味重数，$\epsilon_f$ 是手征符号。混合系数为

$$
A_{G^2U(1)_a}=\sum_f\epsilon_f n_f T_G(R_f)Y_{fa}.
$$

多 U(1) 对所有可重复组合 $a\le b\le c$ 求 $\sum_f\epsilon_f d_f Y_{fa}Y_{fb}Y_{fc}$，其中 $d_f$ 包含全部内部维数和味重数。引力混合项用同样重数乘一次电荷。简单群三阶项以基本表示的三阶迹为参考，按权重精确求值。普通 SU(2) 和 Sp 的 Witten 判据计算 $\sum_f n_f\,2T(R_f)\bmod 2$。各项的 `contributions` 可追溯至具体手征场。

`passed` 表示所检系数均为零，`failed` 表示已知至少一个非零，`partial` 表示仍有未决项目。若同时存在非零项和未决项，优先报告 `failed` 并标出 `complete=false`。离散规范反常、一般整体商群拓扑、非自旋流形和额外反常抵消扇区不在范围内。更高自旋费米子不能直接套用 Weyl 公式。命令成功计算出物理反例时仍会正常退出，自动化调用需要读取 JSON 的状态。

## 对称性配置

```json
{
  "vev_fields": ["Phi", "Omega"],
  "couplings": {
    "lambda5": ["~Phi", "~Phi", "eta", "eta"],
    "portal": ["~Phi", "Phi", "~eta", "eta"]
  },
  "probe": ["lambda5", "portal"],
  "targets": [{"id": "scalar_sextic", "factors": ["~eta", "~eta", "Phi", "Phi", "~Phi", "Phi"]}]
}
```

| 配置字段 | 约定 |
| --- | --- |
| `couplings` | 可选别名到场乘积的映射。场顺序任意，`~X` 为共轭。共轭对只能取一个别名。未命名的块使用本次枚举的 O 编号，修改模型后建议按场乘积重新匹配。 |
| `vev_fields` | 具有非零 VEV 的标量 ID。假定每个场的整体相位固定。只检查这个背景的相位条件，未选择分量、检验极小值或搜索非标量规范补偿。 |
| `set_to_zero` | 初始就关闭的块，默认空。`minimum_size` 只统计在此基础上额外关闭的块。 |
| `targets` | 每个目标给出唯一 ID 和非空场列表。可以高于四维。采用 Dirac 展开后的场名，例如 `D_L` 和 `D_Rc`。 |
| `search_blocks` | 允许为目标额外关闭的活跃块，默认全部。相位恒为零或因背景与实性约束恒为零的块不会参与最小搜索。 |
| `probe` | 单独检查对称性增强的活跃块，默认全部。空列表可跳过。 |

输入模型的 `interactions` 字段不能限制最一般拉氏量。程序用四维洛伦兹、内部表示、Bose/Fermi 和 flavour 投影枚举所有无导数可重整标量和 Weyl 项。先由场列表构造独立收缩数，再按场乘积和共轭配对。`portal` 在 ST 例子中含两个独立收缩，别名本身不指定文献中的归一化。没有提供配置时，输出自动枚举的块、对称性和逐块增强检验。

## 数学约定与输出

用圈数参数化相位，$\phi_i\to e^{2\pi i\theta_i}\phi_i$。每个场多重态共用一个相位，包括该场的所有 flavour。各相互作用行 $D_{ai}=n_{ai}-\bar n_{ai}$，解 $D\theta=0\bmod 1$。实场添加 $2\theta_i=0\bmod 1$，保留变号的可能。指定背景添加 $\theta_i=0\bmod 1$。Smith 对角元大于 1 时给出有限循环因子，自由方向给出连续圆群。

`action` 和 `vacuum` 分别记录一般作用量与指定非零背景。`total` 是上述方程的解群。`known` 包含已声明规范和全局群的标量作用与普适费米子宇称，并求与背景稳定变换的交。`additional` 通过平凡作用于已知变换的整数特征标格计算精确商群，可处理中心重叠与非忠实表示。生成元沿 `field_order` 排列。有限生成元 `charges/denominator` 是原场空间中的相位圈数，`order` 是所报群中的阶。在商群中两者可以不同。`additional_current_checks` 列出各额外连续生成元与两个规范流或引力的混合反常。

对目标场乘积的电荷向量 $t$，连续证据须满足 $t\cdot q\ne0$，有限证据须满足 $t\cdot q\ne0\bmod d$。使用全群进行检验，因为目标可能已被输入对称性禁止。`charged_under_known_phases` 标识已知相位是否直接禁止。`declared_invariant_count` 独立记录原输入下的收缩数，零说明洛伦兹、统计或声明的内部群已不允许此类无导数项。超过八个外场或所需循环长度、权重超出计数能力时只做相位检验，收缩数保留为未知。目标是场乘积，未自动推导任意物理观测量的全套振幅。

| 报告位置 | 如何判断 |
| --- | --- |
| `protection` | `already_forbidden` 表示无须额外操作。`minimal_found` 给出指定池内最小数目和方案。`not_established` 表示检查范围内无重相位证据。`inconclusive` 表示尝试被截断且未找到解。 |
| `minimum_layer_complete` | 为真表示所有同样大小的最小方案均已枚举。`trial_limit_reached` 与 `size_limit_reached` 分别对应尝试次数和关闭数限制。 |
| `naturalness` | `enhanced` 表示单独关闭该块后出现能给它非零电荷的变换。`single_coefficient_status` 区分单个系数与整块。`vacuum_witness` 另查指定 VEV 是否仍保留保护。 |
| `mixed_anomalies` | 只检验给定全局流的一次插入。优先选取可消除规范和引力混合项的连续流，再尝试仅消除规范混合项。未检验该流的全部可规范化条件。有限生成元的反常未计算。 |
| `gauge_anomalies` | 与上述全局流分开判断。顶层 `complete` 指相位分析在给定范围内完成，并不替代规范一致性检查。 |

选项默认值为 `--max-removed 2`、`--max-trials 4096`（每个目标，计入空集合）、`--max-monomials 20000`、`--max-weights 20000`、`--max-operations 2000000`（单次整数运算或矩阵工作的预算）。相互作用清单不完整时，不给出可疑的保护结论。

## 对照算例与物理边界

三代 SM 有经典重子数和轻子数两个独立方向。Ma 与单态–三重态算例都检验六维标量算符 $(\eta^\dagger\Phi)^2(\Phi^\dagger\Phi)$。前者固定 $\Phi$ 的非零 VEV，后者固定 $\Phi$ 和 $\Omega$ 的非零 VEV。两例中，唯一能单独恢复保护性重相位的相互作用块都是 $\lambda_5(\Phi^\dagger\eta)^2+\mathrm{h.c.}$。关掉这一块后，目标算符在恢复的连续 U(1) 下带电。单独关闭 `portal` 块没有这一效果。

保护证据属于所给类型的经典对称性。没有证据不等价于振幅非零。迹反常、非微扰效应、一般 flavour 和 CP 变换、参数等式导致的额外对称性、具体 RGE 和全阶辐射稳定性需要额外分析。

方法背景可参考 [Ivanov 与 Nishi 的 Smith 约化工作](https://arxiv.org/abs/1309.3682) 和 [Wang、Wen 与 Witten 对不同 SU(2) 反常的区分](https://arxiv.org/abs/1810.00844)。
