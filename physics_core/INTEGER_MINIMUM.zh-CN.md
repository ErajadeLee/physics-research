# Physics Core 0.4.0 · 非负整数最低次数

[English](INTEGER_MINIMUM.md)

`minimum_degree` 在同一组变量上同时处理整数等式与同余约束。只使用 Python 标准库和 Core 现有的整数算法，不需要 SymPy。

## 输入约定

给定整数向量 $t$、列向量 $a_i$ 和各坐标模数 $m_j$，寻找

$$
d_{\min} = \min_{n_i\geq0,\ n_i\in\mathbb Z}\ \sum_i n_i,\qquad
t_j + \sum_i n_i (a_i)_j \equiv 0 \pmod{m_j}.
$$

$m_j=0$ 代表普通整数等式，$m_j=1$ 的行自动满足。列向量按变量顺序传入，可以重复或带负号。输入不自动添加反向列。整数使用 Python 的 `int`，布尔值、浮点和字符串都会被拒绝。

```python
from physics_core.integer_minimum import minimum_degree

r = minimum_degree(
    target=[-2, 1],
    columns=[[1, 1], [1, 1], [-1, -1], [0, 3]],
    moduli=[0, 3],
)
assert r["minimum_degree"] == 2
assert r["solutions"] == [[2, 0, 0, 0], [1, 1, 0, 0], [0, 2, 0, 0]]
assert r["solutions_complete"]

# 两个坐标必须同时改变，单独看每一行均可解。
s = minimum_degree([1, 0], [[1, 1]], [2, 2])
assert s["status"] == "impossible"
assert s["proof"]["kind"] == "smith_character"

# 给定次数范围内未找到解。
u = minimum_degree([-5], [[1]], [0], max_degree=4)
assert u["status"] == "undetermined"
assert u["proof"]["lower_bound"] == 5
```

## 结果与证据

| `status` | 结论 |
| --- | --- |
| `found` | `minimum_degree` 已证实，`solutions` 至少给出一个该阶解，每个解与列向量一一对应。`solutions_complete` 仅说明该阶的全部解是否列完。 |
| `impossible` | 在所有非负次数均无解，`solutions_complete` 为真。 |
| `undetermined` | 搜索受限或超过输入容量，`minimum_degree` 为空，不作全局无解判断。 |

证明记录在 `proof` 中。其 `kind` 给出判定依据。

- `zero_target` 表示零向量已经满足约束。
- `coordinate_gcd` 给出冲突坐标 `axis` 和该行系数连同模数的最大公约数 `divisor`。零除数代表该行系数全零且为等式。
- `one_sided` 表示某个整数等式中的所有非负变量贡献都不能把目标推向零。
- `smith_character` 给出整数方向 $p$ 和除数 $d$。所有 $p\cdot a_i$ 和 $p_jm_j$ 均被 $d$ 整除，但 $p\cdot t$ 不满足。当 $d=0$ 时检验相应内积是否严格等于零。程序对列向量与非零模数方向张成的格复用 Smith 约化。通过格检验后仍需检查非负性。
- `shortest_path` 使用加法生成图中的最短路证明最低次数。每一步加上一列，所有非零模数方向都取余，等式方向保持原值。宽度优先搜索首次到达 $-t$ 时，已知所有更低次数可达的状态。沿距离逐减的路径回溯，以非递减列下标避免同一指数向量的排列重复。相同列共用距离记录，列下标在输出中仍相互独立。
- `reachable_set_exhausted` 说明全部可达状态已穷尽，目标不在其中。

## 预算与适用范围

`max_degree` 默认为 12，可以设为零。`max_solutions` 默认为 256，`max_operations` 默认为 2,000,000，两者均为正整数。限制参数与输入整数至多 512 位二进制。对于 $r$ 个坐标和 $k$ 个变量，输入容量上限为 $r(k+2)+k\leq250000$。另有两项内存保护，最多保留 $\lfloor10^6/(r+10)\rfloor$ 个搜索状态和 $\lfloor10^6/(k+10)\rfloor$ 个输出解。大于容量的输入或搜索状态会返回未确定状态，输出截断时保留已证实的最小次数与已知解。

`operations_charged` 统计输入、格检验预算、搜索边以及回溯副本的工作单位。可选的稠密 Smith 预检适用于 2 至 8 个坐标、不超过 64 个不同非零列、模数与归约后的列元素均在 32 位以内的输入。其预算 `smith_reserved` 全额计入已用工作量，耗尽后继续受限搜索。预检和输出回溯各自都可以提前结束。输入验证、整数位运算成本和截断时从前驱恢复一个已有解不单独计费，故预算仅控制算法的主要枚举工作量。

这里只求满足指定约束的最低总次数，不检查任何具体物理系数是否非零。
