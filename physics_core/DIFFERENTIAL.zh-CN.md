# Physics Core 0.4.0 · 多项式方向导数与理想封闭性

[English](DIFFERENTIAL.md)

给定实坐标 $x_1,\dots,x_n$、多项式 $f_1,\dots,f_m$ 和向量场 $v$，程序计算

$$
D_v f_a=\sum_i v_i\,\partial_{x_i} f_a,\qquad
r_a=\operatorname{NF}_{I}(D_v f_a),\qquad I=\langle f_1,\dots,f_m\rangle.
$$

正规形使用字典序 Gröbner 基。若全部 $r_a=0$，乘积法则保证 $D_v I\subseteq I$。这也保证从实零点集出发的积分曲线在其存在区间内保持所有关系。若某个余式非零，普通理想不封闭。此时要判断实零点集是否不变，还需单独检查。

## 命令行

安装 SymPy 1.13 或 1.14 并将以下内容保存为 `field.json`。

```json
{
  "real_symbols": ["x", "y", "a"],
  "relations": ["x-y"],
  "direction": {"x": "x**2+a", "y": "y**2"},
  "points": [{"x": "1/2", "y": "1/2", "a": 3}]
}
```

```powershell
python -m physics_core differential --config field.json
```

本例中，$D_v(x-y)=x^2-y^2+a$ 的余式为 $a$。在指定点 $(1/2,1/2,3)$，关系为零且导数为 3，程序给出离开该集合的实点证据。若把 $a$ 也加到 `relations` 中，需补充坐标 $a$ 的方向分量。取 `"a": "a*x"` 时两项导数的余式均为零。原示例点已不满足新增关系，程序会在诊断中提示。

## Python 接口

```python
from physics_core.differential import analyze_differential, directional_derivative

d = directional_derivative("x*y", ["x", "y"], {"x": "x", "y": "-y"})
assert d == 0
r = analyze_differential({
    "real_symbols": ["x", "y"],
    "relations": ["x-y"],
    "direction": {"x": "x**2", "y": "y**2"}
})
assert r["ideal_closed"] and r["derivatives"][0]["remainder"] == "0"
```

- `directional_derivative` 返回精确 SymPy 表达式。缺少必要的方向分量时抛出 `ValueError`，超出预算时抛出 `ResourceLimit`。
- `analyze_differential` 返回可序列化的报告。每个 `relations` 元素表示一个置零的多项式。允许冗余生成元和零多项式。空列表给出零理想。
- 输入沿用 `ALGEBRA.md` 的精确算术语法。坐标名必须满足实符号命名规则。仅允许省略所有关系均不依赖的坐标方向。若方向已知为零，可显式填入整数 0。
- `points` 可选。每个点须给出所有坐标的精确实常数。省略坐标、使用浮点或含有变量时会报错。程序先按给定顺序核验用户点，再尝试稠密种子、线性主元消去、小整数格点及低次方程的实根。每个证据均回代原始方程。

## 结果解释

| 字段 | 含义 |
| --- | --- |
| `status` | `complete` 表示普通理想检查和约定的有限搜索已执行。缺少方向分量或超出计算预算会返回 `partial` |
| `missing_direction` | 参与关系但缺少方向分量的坐标名 |
| `derivatives` | 依输入顺序记录原关系、方向导数、正规余式与成员判定 |
| `ideal_closed` | 普通理想是否封闭。未完成该判定时为 `null` |
| `unit_ideal` | 若为真，基为 $[1]$，关系不相容 |
| `real_status` | `empty` 为已证明无实点，`witnessed` 为已验证非空，`unknown` 为存在性未定 |
| `witness` | 首个满足全部关系的实点 |
| `counterexample` | 通过全部关系且至少一个原始方向导数非零的实点。含坐标 `point`、按输入顺序列出的导数值 `values` 和来源 `source`。未找到时为 `null` |

例如 $I=\langle x^2\rangle$，$v_x=1$ 时余式 $2x$ 非零，但在唯一实点处一阶导数为零。这项一阶检查会报告普通理想不封闭，保留实点集不变性未定。另一个例子 $I=\langle x^2+y^2\rangle$，$v=(x,0)$ 的余式同样非零，而唯一实点恰好静止。两个例子说明单凭非零余式或采样中未找到反例均无法判定一般实零点集的不变性。

## 预算

配置文件接受 `max_degree`、`max_terms`、`max_operations`、`max_points`，默认分别为 32、5,000、200,000、128。Python 报告函数可用同名关键字覆盖上述数值。点数包含用户提供的点和后续自动检查的点。截断有限点搜索不构成空集证明。多项式预算沿用核心代数层的计数规则，不能保证系统实际耗时或峰值内存。
