# 有限区间内的数值极小化与二次型证书

[English](MINIMIZE.md)

Physics Core 0.7.0 提供两种入口。两者都使用 NumPy，导入 Core 时无需加载 NumPy。计算使用给定的有限上下界。边界之外的真空、有界性及量子修正需要另行分析。

## 二次目标的全局下界

```powershell
python -m physics_core quadratic-box --config physics_core/examples/box_flat.json
```

```json
{
  "matrix": [[2, 0], [0, 0]],
  "linear": [-2, 0],
  "constant": 0,
  "bounds": [[-2, 2], [-2, 2]],
  "starts": [[0, 0], [2, 1]]
}
```

同样的字典可传给 `physics_core.quadratic_box(config)`。目标为

$$
Q(x)=\tfrac12 x^T A x + b^T x + c,\qquad l_i\le x_i\le u_i.
$$

`matrix` 必须对称，`linear` 的长度为 1 至 32，`bounds` 每行给出一对端点。允许固定坐标。系数和端点可用整数、小数及分数字符串表示。浮点数按最短可往返的十进制表示转为有理数。省略 `constant` 默认为 0，省略 `starts` 依次选盒中心、下端点和上端点。可指定最多 256 个起点，以及 `tol` 和 `max_iter`。

示例的最低值为 −1，所有 $(1,t)$ 且 $-2\le t\le 2$ 都是解。程序给出一个代表点和方向区间。

| 输出 | 含义 |
| --- | --- |
| `certificate.global` | 有理数上界与下界严格相等，证明指定区间内的全局最小值 |
| `certificate.x`、`value`、`lower_bound`、`gap` | 证书点、该点的值、全局下界和差值，以精确有理数字符串给出 |
| `certificate.psd`、`rank` | 对矩阵作精确 Schur 消元，半正定时附秩 |
| `certificate.flat_directions` | 已证明最低点处的双向平坦方向。每个条目的区间只对沿该方向单独移动有效 |
| `flat_dimension` | 当前最低点所在面的双向平坦维数，可能低估包含其他面的简并集合维数 |
| `best`、`solutions` | 浮点摘要及各数值起点的结果。证书成立时 `best` 取证明点，`best_numeric` 保存原数值结果 |

先用投影拟牛顿法寻找候选，再根据活跃边界求解自由坐标的精确驻点方程。若 $A$ 半正定，取 $D=0$。否则选择非负对角阵 $D$，使 $A+D$ 对角占优且对角元非负。对任意可行 $y=x+\delta$ 都有

$$
Q(y)\ge Q(x)+\sum_i\left[(Ax+b)_i\delta_i-\tfrac12 D_{ii}\delta_i^2\right].
$$

逐项在两端点取较小值即可得到精确下界。若差值非零，状态为 `partial`，即使某个数值起点已经收敛也不作全局结论。核验证书时使用 `certificate.x`，浮点摘要可能存在舍入。平坦方向由所在面上 Hessian 的零空间给出。

## 一般光滑目标的局部搜索

```python
from physics_core import minimize_box

result = minimize_box(
    lambda x: (x[0]**2 - 1)**2,
    starts=[[-0.5], [0], [0.5]],
    bounds=[[-2, 2]],
    gradient=lambda x: [4*x[0]*(x[0]**2 - 1)],
    max_iter=400,
    tol=1e-7,
)
```

函数与可选梯度都接收 NumPy 向量。支持 1 至 512 维、1 至 4096 个起点。若省略梯度，在内部作中心差分，在边界附近作二阶单侧差分。固定坐标保持不变。投影逆 BFGS 配合回溯线搜索，以可行下降方向上的梯度无穷范数不超过绝对容差为收敛判据。建议自行选择特征尺度 $s$，传入 $x/s$ 与 $V/s^4$，相应梯度为原梯度除以 $s^3$。

`solutions` 按目标值排序，含 `start_index`、`x`、`value`、`converged`、`reason`、`projected_gradient`、`iterations` 和 `evaluations`。若初始目标非有限则跳过并记录诊断。所有起点均无有效目标时 `best` 为 `None`。若数值导数无效或搜索停滞，保留最后的有限候选并返回 `partial`。调用方应检查每个候选的收敛标志、完整梯度和 Hessian。

上例中的 $x=0$ 也是驻点，但曲率为负。固定的坐标或边界也可能掩盖非零梯度。通用搜索只检查一阶条件，`global_search` 始终为假。独立二次型任务另用 `certificate.global` 表示是否完成严格证明。
