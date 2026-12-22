# Physics Core 0.5.0 · 实多项式和非负正交域

[English](REAL_ALGEBRA.md)

本模块提供可独立复用的数学工具。精确代数使用 SymPy 1.13 或 1.14，沿用普通多项式理想及其受限输入语法。

## 有限实解

将以下内容保存为 real_system.json。

~~~json
{
  "real_symbols": ["x", "y"],
  "relations": ["x**2-2", "y-x"],
  "nonnegative": ["x"]
}
~~~

~~~powershell
python -m physics_core real-solve --config real_system.json
~~~

返回唯一正分支 $x=y=\sqrt{2}$。relations 中的所有多项式须等于零，nonnegative 和 positive 中的所有多项式分别须非负和严格为正。两个后处理条件可省略。变量名及输入表达式遵守 ALGEBRA.md 的约定。

| 输出 | 含义 |
| --- | --- |
| status | complete 表示覆盖全部符合条件的实点或证明无解，partial 表示仅有部分证据 |
| real_status | witnessed 表示至少一组实点通过回代，empty 表示实点集合已证为空，unknown 表示实点存在性未定 |
| zero_dimensional | 对等式理想检查首项是否覆盖每个变量的某个纯幂。若单位理想或提前停止则可为空值 |
| solutions | 按输入变量排列的互异实点。partial 时保留已验证的见证点，不能据此确定总个数 |
| groebner_basis | 输入等式的字典序 Gröbner 基。符号不等式只用于在候选点上筛选 |

从最后一个变量开始，逐层选取一元消元式，逐个代入精确实根。每个候选须通过原始等式和不等式的完整回代。重数不计入点数。为避免浮点合并邻近根，高次有理多项式可输出 CRootOf，其第二个参数使用 SymPy 的根编号。输出文本供查看，不应直接用作新输入表达式。需要继续计算时保留原始 Python 对象。

~~~python
import sympy as sp
from physics_core.real_algebra import real_points, orthant_quadratic

x,y = sp.symbols("x y", real=True)
p = real_points([x,y], [x*x-2, y-x], nonnegative=[x])
assert p["solutions"] == [{x:sp.sqrt(2), y:sp.sqrt(2)}]

q = orthant_quadratic([[2,-2],[-2,2]], [-1,-1])
assert q["quadratic_minimum"] == 0
assert q["linear_on_minimizers"] == -1
assert q["bounded"] is False
~~~

若等式理想为正维，程序仍可证明部分情形无实点，或给出共同实点。未实现一般实根理想、正维解集分类或通用柱形代数分解。默认预算为 max_variables=8、max_points=256、max_degree=32、max_terms=5000、max_operations=200000。变量总数还有 32 的硬上限。高次代数扩域的一元消元式可能超出可处理范围。预算约束显式枚举和多项式操作，不能保证底层求根的执行时长。

## 非负正交域上的二次函数

orthant_quadratic 处理 $F(t)=t^THt/2+b^Tt$，其中 $t_i\geq0$，$H$ 是实对称矩阵。传入整数、有理数或精确实代数数。核心不接受将字符串当成矩阵元素执行。默认最多 8 个变量，可通过 max_variables 增至最多 12 个。超过资源预算会抛出 ResourceLimit。

先在 $\sum t_i=1$ 上寻找齐次二次型 $Q$ 的最小值。对每个非空正支撑 $S$ 求解

$$H_{SS}t_S=\mu\mathbf{1},\qquad \mathbf{1}^Tt_S=1.$$

最小值必在某个面内驻定。若该线性系统奇异，驻定族的齐次函数值相同，线性项在其闭包上的最小值可以在顶点取得。顶点必在较小支撑上，递归降到非奇异支撑即可覆盖。报告同时保留最小的 $Q$ 及这组最小点中最小的 $b^Tt$，并给出达到两项的 direction。

- 若 $\min Q<0$，沿检出的方向无下界。
- 若 $\min Q>0$，完整函数在正交域上趋于正无穷。
- 若 $\min Q=0$，检查零方向 $z$ 上的 $b^Tz$。若有负值，完整函数无下界。否则由 $Q(z)=0$ 和共正性得到 $Hz\geq0$。任一点可沿 $-z$ 移至某一边界，函数值不会上升。逐面归纳可知完整函数有可达的最低值。

最后求解各面 $H_{SS}t_S=-b_S$，可行的每个正支撑保留一个内部代表和仿射维数。奇异情形以正的辅助坐标齐次化，枚举核与单位单纯形相交得到的顶点。所有顶点的支撑并集覆盖全部坐标时，它们的平均点给出严格可行解。每个驻定族内的函数值相同。结果包括原点。检查外部不等式约束、量子场含义或真空属于上层调用方。
