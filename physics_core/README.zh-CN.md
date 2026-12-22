# Physics Core 0.7.0

[English](README.md)

[MINIMIZE](MINIMIZE.zh-CN.md) 介绍带坐标界的多起点搜索及二次型精确下界。[BACKGROUND](BACKGROUND.zh-CN.md) 介绍规范化分量作用量的数值导数、规范切向量和背景谱。数值搜索需 NumPy，背景谱还需 SymPy。

新增 `minimize_orthant2` 与 `python -m physics_core orthant2 --config physics_core/examples/orthant2.json`。以有理数比较二元正交域势能，保留简并与无界诊断。

新增[稀疏张量缩并与指标规范化](CONTRACTIONS.zh-CN.md)、[有限实多项式解和非负正交域](REAL_ALGEBRA.zh-CN.md)。`indices` 统一计算二次 Dynkin 指标和 Casimir，`component_action` 验证分量作用量标识。

用于两个分析程序与独立 RGE 引擎的公共 Python 包。只依赖 Python 3.10+ 的标准库，可选 C99 加速。安装和导入均不要求 Model Analysis、Quantum Analysis 或 Wolfram。

## 快速检查

从源码根目录安装整套程序，或直接在此目录运行后面几条命令。

```powershell
python -m pip install .
python -m physics_core scope
python -m physics_core --backend python group A 2 --labels 1 1
python -m physics_core backend
```

`A 2` 传入的是李代数族和秩。标签 `[1,1]` 是 SU(3) 的八维伴随表示。已有 JSON 时，可用 `python -m physics_core model --model fields.json` 打印规范化场表与标识。

## 一个模型供多个计算使用

```python
from physics_core import Model, LieGroup, validate_monomial
m = Model({"include_sm": True, "fields": []})
assert LieGroup("A", 2).dimension([1, 1]) == 8
assert Model.from_report(m.to_report()).model_id == m.model_id
table = m.to_document()
print(validate_monomial(table, ["ec", "~Phi", "L"])["invariant_count"])
```

- `Model.from_file(path)` 按 UTF-8 读取含显式群因子的 schema 2 或历史 SM 扩展场表，拒绝重复 JSON 键。`Model.from_document(m)` 可直接复用已验证的对象。
- `to_document()` 和 `source_document()` 返回相互独立的副本。`source_model_sha256` 使用排序且紧凑的原始 JSON，兼容旧报告。`model_id` 使用版本化的规范场表和外部有限群数据摘要。旧格式经过转换后可与同一张规范场表共享 ID。
- 字段顺序、场名、模型名、元数据、外部数据路径和表示约定都可能影响 ID。相等 ID 只保证相同模型输入，不能证明两个不同基底物理等价。不同参数点、真空、运行预算与任务配置需另行记录。
- `Model.from_report(report)` 复核 `structured_input` 与 `model_id`。它还原的是报告中的输入场表。破缺后需要检查 IR 时，必须给出相应的 IR 场表。不会从结果中的质量本征值猜测手征表示。
- `kind="finite"` 默认读取[随包提供的 UVBuilder 0.23.0 目录](data/PROVENANCE.md)。用 `from physics_core import finite_group` 和 `finite_group(12, 3).dimensions` 可直接查询 A₄ 的表示维数。非空的 `PHYSICS_FINITE_GROUPS` 可指定与内置快照 SHA-256 摘要相同的副本。路径或摘要错误时不会自动回退。
- 本地模型显式指定的 `data_file` 优先级最高，可用于自定义目录。相对路径以进程工作目录为准。文件变动使已有模型失效，重新构造模型后才可继续。跨机器传递此类模型时需同时保留自定义文件和路径约定。

## 共享的数值与代数接口

`LieGroup`、`FiniteGroup`、`Cyclotomic`、`rational`、`factor_representation`、`invariant_tensors`、`enumerate_interactions`、`smith_kernel` 由同一份实现提供。底层场表函数接收 `m.to_document()`。上层分析函数可直接接受 `m`。检查不变量重数时仍须留意 Lorentz 指标、交换对称性、味和共轭约定。

`native.configure("auto")` 优先使用 C99，缺少可用编译环境时回退到精确 Python。`native.configure("python")` 强制 Python，`native.configure("native")` 要求可加载本地库。加速只覆盖根系和 Weyl 维数等热点。用 `native.backend_status(load=True)` 检查实际后端和调用计数。可用 `PHYSICS_CORE_CC` 指定编译器，兼容 `MODEL_ANALYSIS_CC`。后端选择是进程级设置，建议在启动任务前确定。

同一套资源限制适用于两个程序。超过预算时检查 `ResourceLimit`、报告状态及诊断，不能把未完成的反常、收缩或谱计算看作零。

## 基底、张量和参数

```python
from physics_core import Basis, Model, ParameterPoint, rename_fields
m = Model({"include_sm": True, "fields": []})
b = Basis(m)
q = b.tensor_index("Q")
assert q.shape == (3, 2, 1, 3, 2, 1)
assert b.tensor_index("~Q").shape == (3, 1, 2, 3, 2, 1)
assert q.unflatten(q.flatten([2, 1, 0, 2, 1, 0])) == (2, 1, 0, 2, 1, 0)
point = ParameterPoint(b, {"unspecified": "independent"})
assert ParameterPoint.from_report(point.to_report()).point_id == point.point_id
other = rename_fields(m, {"Q": "Qnew"})
```

`basis` 命令接收 `--model`。`point` 还接收 `--config`。`Basis` 按相同表示和实性分块，`order` 给出全局味次序，`blocks` 给出每个块的成员。左、右 Lorentz 指标随后排列，内部因子保留原顺序。分量从 0 编号，最后一维变化最快。`~X` 为逐项共轭，左右 Lorentz 指标交换。实表示还须遵守编译器提供的实性矩阵。

`ParameterPoint` 可表示指定参数或参数族。参数选择支持 `parameters`、`matrices`、`real_symbols`、`unspecified`。`point_id` 绑定基底和前四项，`background_id` 额外绑定 `vevs`。未给背景时该字段为 null。输入旋转单独记录，完整配置另有摘要。表达式按原文记录，`1` 与 `"1"` 可能对应不同 ID。这里只校验结构和形状，作用量约束、矩阵 Hermitian 性、VEV 实性和算符名需由具体任务核验。

基底变换 `u = b.transform(rotations)` 可选，需 SymPy 1.13 或 1.14。约定旧场等于 $U$ 乘新场。`u.vector(v)` 返回 $U^\dagger v$，`u.bilinear(M)` 与 `u.bilinear(M, conjugated=False)` 分别给出 $U^\dagger M U$ 和 $U^T M U$。`u.inverse()` 给出逆变换，`u.then(v)` 按次序合成。矩阵均按全部味空间的顺序排列。给实场的块必须为实正交矩阵。输入使用整数、分数字符串、`I` 和精确根式。

## 0.4.0 新增工具

- [整数最低次数](INTEGER_MINIMUM.zh-CN.md)支持等式、同余、并列最小解与截断状态，只需标准库。
- [多项式方向导数](DIFFERENTIAL.zh-CN.md)复用普通理想和精确实点检验，使用 SymPy。
- 参数记录的 Python 入口为 relation_record、validate_relation_id 和 attach_relations。在两个进程之间传递模型、参数族、按序实变量和零关系。记录按原始输入校验，保留方程和变量顺序。

~~~powershell
python -m physics_core minimum-degree --config physics_core/examples/minimum_degree.json
python -m physics_core differential --config physics_core/examples/differential.json
~~~

## 0.3.0 公共代数与循环嵌入

[公共代数接口](ALGEBRA.zh-CN.md) 包含精确参数关系、普通多项式理想、秩的行列式条件、Hermitian 矩阵组的基底不变量与同时交织。需要 SymPy 1.13 或 1.14。未安装时仍能使用标准库路径和独立的量子分析。`python -m physics_core relations --config physics_core/examples/relations.json` 可在源码根目录复算理想约化。

`solve_phase_equations(rows, turns, dimension)` 求整数矩阵的非齐次相位方程 $D\theta=q\bmod 1$，相位单位为一整周。接受整数与分数，返回一组精确解、无解时的 `None`，或资源异常。此处只约束相位。

`cyclic_order`、`cyclic_subgroups`、`restrict_cyclic` 分别计算元素阶、枚举循环子群和限制整数特征标。序列顺序都遵循同一组输入因子。`CyclicEmbedding.from_document(uv, ir, mapping)` 验证生成元给出单射，绑定两端模型标识。`mapping` 可为下方两键对象、内存实例或 `to_report()` 的完整 JSON 记录。

```json
{"ir_factor":"H","uv_generator":{"A":2}}
```

例如 $A$ 的阶为 6，$H$ 的阶为 3，映射把 $H$ 的生成元送到 $A$ 的二次幂。未列出的 UV 循环因子坐标为零。`charge(reps)` 返回限制后的整数电荷。`to_document()` 只返回两键，`to_report()` 还带有模型 ID、阶、格式版本和嵌入 ID。跨任务保存推荐使用完整记录。记录核对数据一致性，不提供加密签名，也不证明真空实现或反常消失。
