# Physics Core 0.3.0 · 精确代数接口

[English](ALGEBRA.md)

这些函数接收多项式、矩阵和明确的变量顺序。它们不读取作用量、选择经典候选解或给出反常判断。多项式和矩阵算法需要可选的 SymPy 1.13 或 1.14。原有模型、表示、相位方程和循环子群接口仍可只靠标准库运行。

## 参数关系

源码根目录运行

```powershell
python -m physics_core relations --config physics_core/examples/relations.json
```

示例中的 `relations` 是等于零的多项式。变量顺序决定字典序。写 `"x-y"` 表示 $x=y$，不写等号。

```python
from physics_core.algebra import PolynomialIdeal, analyze_relations

i = PolynomialIdeal(["x", "y"], ["x-y"])
assert i.contains("x**2-y**2")
assert str(i.reduce("x")) == "y"
r = analyze_relations({"real_symbols": ["x"], "relations": ["x**2"],
                       "queries": ["x", "x**3"]})
assert [q["member"] for q in r["queries"]] == [False, True]
```

`polynomial_expression(value, symbols)` 使用受限算术语法读取整数、已声明变量、四则运算和 `**` 非负整数幂。分母必须是非零常数。允许非负有理数的平方根，拒绝浮点、变量作分母和任意函数调用。Python 接口还接受受信任的 SymPy 实符号和实代数系数多项式。

`PolynomialIdeal` 在有理数或其有限实代数扩域上生成首一、约化的字典序 Gröbner 基。`reduce` 求多项式的正规余式。`contains` 只判断普通理想成员资格。例如 $x$ 在 $x^2=0$ 的整个实解集上为零，却不属于理想 $(x^2)$。本层不自动求实根理想。

| 报告字段 | 解释 |
| --- | --- |
| `status` | `complete` 表示完成约定的计算。`partial` 需要查阅 `diagnostics` |
| `unit_ideal` | 基为 $[1]$ 时方程矛盾，任意多项式都属于该理想 |
| `real_status` | `witnessed` 已给出精确实点。`empty` 有空集证据。`unknown` 目前无法决定 |
| `witness` | 通过全部基多项式回代的实点，或 null |
| `queries` | 输入多项式、正规余式和成员判断 |

$1+x^2+y^2=0$ 有复解而无实解。该例的 `unit_ideal` 为 false，`real_status` 为 `empty`。实点搜索先尝试小整数、线性消元和简单的一元代数根。找不到点时保留未知。由正系数偶次单项式与严格正的常数项组成的基多项式可直接证明实空集。

## 多参数矩阵秩

```python
from physics_core.algebra import rank_strata

r = rank_strata([["x", "y", 0], [0, "x", "y"]], ["x", "y"])
assert [s["rank_status"] for s in r["rank_at_most"]] == [
    "witnessed", "empty", "witnessed"
]
```

给定参数约束理想 $J$，矩阵 $A$ 的秩至多为 $r$ 的位置由 $J+I_{r+1}(A)$ 描述，$I_k$ 由所有 $k$ 阶子式生成。`rank_at_most[r]` 中的 `groebner_basis`、`real_status` 和 `witness` 对应这一闭集。`rank_status` 和 `rank_witness` 只对应秩恰好等于 $r$ 的部分。

上例中，秩至多为 0 与秩至多为 1 的理想分别为 $(x,y)$ 和 $(x^2,xy,y^2)$。两者的实零点集相同，因而不存在精确秩 1 的参数点。设较低秩的理想生成元为 $f_i$，在当前闭集方程上添加一个辅助变量 $z$ 与条件 $1-z\sum_i f_i^2=0$，即可检验排除较低秩后是否能证出矛盾。若扩充后的基为 $[1]$，精确秩层必为空。该检验不构成一般实代数可行性判定。

程序只除以非零常数主元，保留所有可能的退化参数值。每消去一个常数主元，原矩阵的秩比剩余矩阵多 1。随后移除恒零行列和常数成比例的重复行列。报告包含 `rank_offset`、`constant_pivots`、`reduced_shape`、`reduced_entries` 与 `minors`，便于复查降维过程。

## 基底不变量与共同酉变换

```python
import sympy as sp
from physics_core.algebra import basis_invariants, unitary_intertwiner

a = [sp.diag(1, 3), sp.Matrix([[0, sp.I], [-sp.I, 1]])]
v = sp.Matrix([[1, sp.I], [sp.I, 1]]) / sp.sqrt(2)
b = [v.H*m*v for m in a]
assert basis_invariants(a) == basis_invariants(b)
out = unitary_intertwiner(a, b)
assert out["status"] == "found"
u = out["matrix"]
assert all((u.H*m*u-n).applyfunc(sp.simplify) == sp.zeros(2)
           for m, n in zip(a, b))
```

输入为有序的同阶 Hermitian 数值矩阵组。支持整数、有理数和精确代数数。`real=True` 限定实对称输入和正交解。`basis_invariants` 返回特征多项式系数和矩阵两两乘积的迹。它们是必要条件，不能单凭相等确认酉相似。

`unitary_intertwiner` 寻找同时满足 $U^\dagger A_i U=B_i$ 的 $U$。先检查单位阵与简单的正交归一特征基，再求全部线性约束 $A_i V=V B_i$ 的公共核。对可逆的 $V$，$V^\dagger V$ 与每个 $B_i$ 对易，于是极分解的酉因子也满足交织条件。程序直接核验酉性和每一对矩阵的残差。

- `found` 给出精确的 SymPy 矩阵。
- `inequivalent` 要求已证实的不变量差异，或线性交织空间为零。该结论只针对提供的矩阵组和指定对应关系。
- `undetermined` 可能源自有限的候选尝试或未支持的精确分解。非平凡核中未找到可逆矩阵不能作为反证。

## 资源范围

多项式默认最高次数 32、每项多项式最多 5,000 个单项式、工作预算 200,000。`rank_strata` 默认最多枚举 4,096 个子式。`unitary_intertwiner` 默认最多 64 个候选，工作预算 200,000。基础函数超过预算抛出 `ResourceLimit`，`analyze_relations` 将其记录为 `partial`。次数、支持大小和工作量计数限制显式枚举与消元，不能代替操作系统的时间或内存限制。

## 长求和式

0.5.0 允许长多项式在最外层按加减号逐项处理。最多 4096 个字符，平坦求和的语法树最多 2048 个节点。单个操作数沿用 256 节点预算，所有分段共享次数、项数、运算量和有理数位数限制。嵌套乘积和函数调用不通过拆分获得额外权限。
