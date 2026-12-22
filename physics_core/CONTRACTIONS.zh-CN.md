# Physics Core 0.5.0 · 稀疏张量缩并与虚指标规范化

[English](CONTRACTIONS.md)

## 输入和约定

用单个英文字母标记一个轴，大小写不同，分量从 0 开始。表达式中的逗号分隔张量，箭头右端列出自由指标及其输出顺序，留空时输出标量。每个指标在 dimensions 中声明一次正整数维数。

默认严格使用 Einstein 求和约定。每个自由指标在输入中出现一次，每个求和指标出现两次。同一张量内的重复指标只取对角分量。设置 strict=false 后，所有同名槽位都要求分量相同，未在输出中列出的指标都要求和。此模式允许提取对角线、按行求和或多个因子共享一个自由指标。

contract 处理显式给出的可交换标量系数。缺失分量按零处理。程序不隐含复共轭、度规、Grassmann 交换符号、对称张量的缺省排列或任何物理归一化。张量采用非正交基底时需显式加入所需的度规。使用模型中的 TensorIndex 时，可先用其 unflatten 方法将分量偏移还原为各轴的索引元组，并把 shape 中的维数对应到本次求和的指标名。

## Python 示例

~~~python
from fractions import Fraction
from physics_core.contractions import canonicalize_indices, contract

a = {(0, 1): Fraction(1, 3), (1, 1): 5}
b = {(1, 0): 2}
out = contract("ij,jk->ki", [a, b], dimensions={"i": 2, "j": 2, "k": 3})
assert out == {(0, 0): Fraction(2, 3), (0, 1): 10}
assert contract("ii->", [a], dimensions={"i": 2}) == {(): 5}
assert canonicalize_indices("iq,qk->ki") == "ia,ak->ki"
~~~

Python 接口接受整数、Fraction 和调用者构造的精确可交换 SymPy 表达式。零标量与零张量都以空映射返回，读取标量可用 out.get((), 0)。表达式中自由指标、槽位和张量顺序保持不变，虚指标按首次出现顺序使用仍空闲的 a 至 z 和 A 至 Z。该规范化仅处理虚指标重命名，不识别张量因子置换产生的其他等价式。

## 四阶张量

给定显式分量 $\lambda_{abcd}$，以下示例计算

$$
C_{abcd} = \sum_{e,f}\lambda_{abef}\lambda_{efcd}.
$$

~~~python
import sympy as sp
from physics_core.contractions import contract

lam = sp.Symbol("lam", real=True)
tensor = {(0, 0, 0, 0): lam, (1, 1, 1, 1): lam}
result = contract("abef,efcd->abcd", [tensor, tensor],
                  dimensions={s: 2 for s in "abcdef"})
assert result == {key: lam**2 for key in tensor}
~~~

这是一个缩并项。某个特定模型的一圈系数所需的外腿排列、系数和其他通道由使用该张量的物理程序决定。

## JSON 与命令行

在源码根目录执行

~~~powershell
python -m physics_core contract --config physics_core/examples/contract_trace.json
python -m physics_core contract --config physics_core/examples/contract_quartic.json
~~~

第一个示例只需要标准库，返回的标量为 $1/2$。第二个示例使用 SymPy 1.13 或 1.14。把张量写在 tensors 里并按名称复用，可以避免重复输入。也可以把分量列表直接写在 operands 对应位置。每项由索引数组和数值构成，重复坐标将被拒绝。

~~~json
{
  "expression": "abef,efcd->abcd",
  "dimensions": {"a": 2, "b": 2, "c": 2, "d": 2, "e": 2, "f": 2},
  "real_symbols": ["lam"],
  "tensors": {
    "quartic": [
      [[0, 0, 0, 0], "lam"],
      [[1, 1, 1, 1], "lam"]
    ]
  },
  "operands": ["quartic", "quartic"]
}
~~~

不声明符号时，分量可用整数或形如 "-3/4" 的有理数字符串。声明 real_symbols 后，调用 Physics Core 的受限多项式解析器。允许实符号、有理数、非负有理数的平方根、四则运算和非负整数幂。分母只能为非零常数。

| 报告字段 | 含义 |
| --- | --- |
| canonical_expression、index_map、canonical_dimensions | 规范化表达式、虚指标重命名表及对应的维数 |
| output、shape | 输出指标顺序及各轴维数 |
| result | 按输出坐标排序的非零分量。数值以字符串表示。标量的索引数组为空 |
| products | 匹配共享指标后实际执行的分量乘积数 |
| peak_entries、operations | 单个输入或中间结果的最大分量数、已计入预算的操作量 |

## 计算限制

最多接受 64 个张量和 1024 个表达式字符。按共享指标建立稀疏查找表，在所需的所有因子对同一指标都已参与乘积后对其求和。优先缩并具有共享指标的张量。实际耗时仍取决于支撑集和系数复杂度。

默认 max_operations 为 2,000,000，max_entries 为 500,000。前者限制校验、匹配、乘积和累加工作，后者限制单个稀疏输入或中间结果的条目数。有理数的分子和分母各限制为 8192 个二进制位。JSON 符号输入另受多项式预算限制，默认 max_degree 为 32，max_terms 为 5000。Python 直接传入的 SymPy 标量按符号对象参与乘加，不自动展开，内部代数化简耗时没有独立上限。

预算耗尽时，Python 的 contract 抛出 ResourceLimit。analyze_contraction 和 CLI 返回 status=partial、result=null 及诊断，避免将截断输出当作零张量。格式或坐标非法时直接报错。
