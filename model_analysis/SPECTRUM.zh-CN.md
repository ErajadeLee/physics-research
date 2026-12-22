# Model Analysis 0.9.0：tadpole、质量矩阵与质量基作用量

[English](SPECTRUM.md) · [模型分析](README.zh-CN.md)

新增 `spectrum` 主流程：从现有 `break` 输出，或从原模型及破缺输入，推导树级驻点方程、标量/规范/费米子质量矩阵、规范归一化质量基及该基下完整经典作用量。主流程不调用 Wolfram 或 UVBuilder；群论仍使用原来的 Python/C 后端。

## 安装和运行

在源码根目录运行：

```powershell
python -m pip install -r model_analysis/requirements-spectrum.txt
python -m model_analysis spectrum --model model_analysis/examples/spectrum_z2_fields.json --breaking model_analysis/examples/spectrum_z2_vev.json --spectrum-config model_analysis/examples/spectrum_z2_point.json
```

复用已生成的破缺报告，避免重新计算群论张量：

```powershell
python -m model_analysis spectrum --broken-model path/to/broken_model.json --spectrum-config point.json --output-dir results
```

每次计算单独输出 `spectrum.json` 和 `spectrum.tex`。JSON 保存完整矩阵及可计算的作用量表达图。TeX 为可读报告：大矩阵或作用量显示超出页数预算时会明确标注省略，完整结果始终以 JSON 为准。

不提供 `--spectrum-config` 时，输出符号 tadpole、质量矩阵和质量基的定义方程。一般参数下不自动求任意大矩阵的闭式本征向量；未确定的旋转明确标为 `requires_parameters`，整体状态为 `symbolic`。

## 参数输入

```json
{
  "parameters": {"v": 2, "c_V_2": "1/4"},
  "solve_tadpoles": ["c_V_1"],
  "tolerance": 1e-9
}
```

`parameters` 只接受报告已有的参数名称；值可为整数、浮点数、有理数或包含已知参数、`I`、`sqrt`、`conjugate`、`re`、`im`、`sin`、`cos` 的算术表达式。表达式由受限语法解析，不执行 Python 代码。精确计算建议用有理数字符串，避免浮点舍入。

`solve_tadpoles` 选择要消去的实标量势参数；当前支持关于这些参数的线性方程。解使用全部实标量方向的方程，包含没有 VEV 的场。非泛型解、未解条件和分母非零条件会保留；不枚举非线性 VEV 分支。不能同时给定并求解同一参数。

`basis` 可指定 `scalar`、`gauge`、`fermion` 的精确方阵，矩阵元素使用同样的算术语法。程序代入同一组参数，再验证其动能归一化与质量对角化。符号非负条件或定义域条件会显式返回。

VEV 幅度必须保持非零；更改为零时必须重新生成破缺模型，以免复用错误的剩余对称性。

## 计算约定

标量首先满足原表示的实性约束，再构造独立实坐标。复场使用 `(s_R+i s_I)/sqrt(2)`，非笛卡尔实表示保留准确动能度量。完整梯度给出 tadpole，Hessian 与动能度量一起定义质量：

$$t_i=\left.\frac{\partial V}{\partial s_i}\right|_0=0,\qquad H_{ij}=\left.\frac{\partial^2 V}{\partial s_i\partial s_j}\right|_0,\qquad H R=K R\,\mathrm{diag}(m_i^2).$$

规范质量由所有标量动能的背景双线性项自动提取，包括多个 VEV、实场的 `1/2` 系数、群生成元迹度量和多个 U(1) 的动能混合。原始 `g_factor` 未必等于教科书正交生成元规范下的耦合；必须结合报告的动能度量转换。

费米子从裸质量和 VEV 诱导的 Yukawa 双线性项自动提取，不要求预先声明质量块。全部表示为独立左手 Weyl 分量，采用

$$\mathcal L_m=-\frac12 M_{ij}(\chi_{i0}\chi_{j1}-\chi_{i1}\chi_{j0})+\mathrm{h.c.},\qquad U^\dagger K U=I,\quad U^T M U=\mathrm{diag}(m_i\ge0).$$

数值实现使用 NumPy；实玻色子求广义本征问题，复对称 Weyl 矩阵用 Takagi 分解，处理简并与零模，并验证矩阵重构残差。负标量质量平方保留，不能当作零质量。未知参数仅在相关质量/动能矩阵需要时才阻止该块的数值分解。统一 Weyl 质量基可以混合带相反电荷的分量；目前不自动重组为具确定电荷的四分量 Dirac 粒子。

本版同时校正了显式右手 Weyl 场的指标约定：其源分量为下标 dotted 基，`sigma_dual = bar_sigma.T`，与已有逐分量共轭和 epsilon 收缩相容。含显式右手场的旧版破缺报告须重新执行 `break`；不接受缺少此约定标记的旧数据。自动展开为两套左手 Weyl 的 Dirac 输入不受影响。

## 输出内容

| 字段 | 含义 |
| --- | --- |
| `stationarity.original_equations` | 参数赋值、消元前的全部 tadpole 方程 |
| `stationarity.equations` | 参数赋值、消元后的剩余条件及逐式状态 |
| `tadpole_solution` | 已求出的势参数及必要条件 |
| `scalar`, `gauge`, `fermion` | 坐标顺序、动能矩阵、质量矩阵；`symbolic` 保留代入前矩阵 |
| `mass_basis` | 定义 `old = rotation × new` 的矩阵、质量、方法与重构误差 |
| `goldstones` | 真实群轨道切向 `T_a v`、秩及驻点处 Hessian Ward 恒等式检查 |
| `mass_lagrangian` | 全部局部项、物质动能、背景导数混合及规范曲率在新场基下的因式化表达 |
| `vacuum_assessment` | 非驻点、负曲率驻点、严格局部极小或仅非负二次曲率 |

`mass_lagrangian` 的线性映射和有序乘积构成明确的表达图。非阿贝尔场强从已旋转的连接重新构造，包含其二次项；费米子乘积保留反交换次序。可用 `model_analysis.mass_lagrangian.expand_local_polynomial` 在资源预算内展开局部部分。一般高维模型使用因式化输出以避免无意义的组合膨胀。

JSON 的 `status=complete` 表示请求的计算已完成，不表示该背景一定是真空；必须同时读取 `stationarity` 和 `vacuum_assessment`。`partial` 不把缺失相互作用视作零。精确非零 tadpole 不会因为数值很小而自动认作驻点；浮点近零单独标记。参数不足的质量基只给出条件式定义，不宣称已得到显式旋转。

当前不做规范固定或幽灵项、Goldstone 的 unitary-gauge 删除、圈修正、极点质量、全局真空搜索和隧穿稳定性。零曲率方向仍可能需要高阶分析。

## 可复现实例

```powershell
python -m model_analysis spectrum --model model_analysis/examples/spectrum_ew_fields.json --breaking model_analysis/examples/spectrum_ew_vev.json --spectrum-config model_analysis/examples/spectrum_ew_point.json
python -m model_analysis spectrum --model model_analysis/examples/a4_triplet.json --breaking model_analysis/examples/a4_z3.json --spectrum-config model_analysis/examples/spectrum_a4_point.json
python -m model_analysis spectrum --model model_analysis/examples/su5_adjoint.json --breaking model_analysis/examples/su5_sm_vev.json --spectrum-config model_analysis/examples/spectrum_su5_point.json --max-components 6000
```

这些参数点仅用于验证算法，不是对实际物理参数的拟合。电弱例得到标量质量平方 `0,0,0,2`、规范质量平方 `0,0.5,0.5,0.59`；A4 例得到 `6,6,27`。SU(5) 例有 12 个 Goldstone，但另有负标量质量平方，故正确判为不稳定驻点。

## 算法参考

- [LAPACK：Generalized Symmetric Definite Eigenproblems](https://netlib.org/lapack/lug/node54.html)
- [Dreiner, Haber, Martin：Two-component spinor techniques，附录 D.2](https://arxiv.org/abs/0812.1594)
