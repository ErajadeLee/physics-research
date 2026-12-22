# 给定参数点的惰性双重态真空

[English](INERT_VACUUM.md) · [模型分析](README.zh-CN.md)

计算同超荷 $Y=1/2$ 的两个标量双重态 $H,\eta$ 的全局经典极小值。指定 $Z_2$ 使 $H$ 偶、$\eta$ 奇。只考虑这两个双重态的标量背景。含可独立取得 VEV 的第三个标量时，需要先论证限制到此子空间的有效性。尤其不能直接把单态–三重态模型的实三重态 VEV 丢掉后据此判定完整真空。

## 输入与调用

只需 Python 标准库与 Physics Core。以下示例中 $m_2^2<0$，但保持 $Z_2$ 的惰性极小值仍是全局最低点。

```python
from model_analysis.inert_vacuum import analyze_inert_vacuum

point = dict(m1sq=-1, m2sq=-0.5, lambda1=2, lambda2=2,
             lambda3=4, lambda4=-0.5, lambda5=-0.5)
result = analyze_inert_vacuum(point)
print(result["phase"], result["parity"], result["minimum"])
# inert preserved -0.25
```

输入必须包括以上七个实系数，质量平方采用相同单位。可使用整数、有限浮点数、十进制字符串或分数字符串。可另设 `tolerance`，默认值 $10^{-10}$，范围 $[0,1)$。内部将浮点数的十进制往返文本转为有理数，再对符号和能量次序做精确判断。容差用于标记接近简并的情况，不能为 RG 积分误差作保证。输出数值转换为有限浮点数。

| 配置文件 | 相 | $Z_2$ | 势能最低值 |
| --- | --- | --- | ---: |
| `inert_preserved.json` | 惰性 | 保持 | $-1/4$ |
| `inert_mixed.json` | 中性混合 | 破缺 | $-1/2$ |
| `inert_charged.json` | 正交双重态，电荷破缺 | 经规范补偿后保持 | $-1/3$ |
| `inert_degenerate.json` | 取向连续简并 | 未判定 | $-1/3$ |

## 规范轨道与候选极小值

以 $x=H^\dagger H$、$y=\eta^\dagger\eta$、$z=H^\dagger\eta$ 表示规范轨道。Gram 矩阵半正定的条件为 $x,y\ge0$ 和 $|z|^2\le xy$。每个这样的 Gram 矩阵都可以由两个双重态实现。相同 Gram 矩阵对应同一个电弱规范轨道，见 [Maniatis 等，附录 A](https://arxiv.org/abs/hep-ph/0605184)。

采用与 `rg_ma_one.json` 一致的树势归一化，所有 $\lambda_i$ 为实数。

$$
V=m_1^2x+m_2^2y+\tfrac12\lambda_1x^2+\tfrac12\lambda_2 y^2
+\lambda_3xy+\lambda_4 |z|^2+\lambda_5\operatorname{Re}(z^2).
$$

固定 $x,y$ 时，对相位和 $|z|$ 取极小值。记 $d=\lambda_4-|\lambda_5|$。

- $d<0$ 时，$|z|^2=xy$。若 $\lambda_5<0$，取实 $z$。若 $\lambda_5>0$，取纯虚 $z$。若 $\lambda_5=0$，相位任意。
- $d>0$ 时，$z=0$。当 $xy>0$ 时，双重态正交，原电磁 $U(1)$ 破缺。
- $d=0$ 时，取向简并。当 $xy>0$ 时，保持和破坏 $Z_2$ 的轨道可以同时达到最低值。

因此可以将 $\lambda_3$ 替换为 $k=\lambda_3+\min(0,d)$，在 $x,y\ge0$ 上求解二次函数的全局极小值。严格有界判据为

$$
\lambda_1>0,\quad \lambda_2>0,\quad
k>-\sqrt{\lambda_1\lambda_2}.
$$

共正性判据参见 [Kannike，第 3 节](https://arxiv.org/abs/1205.3781)。公共算法 `physics_core.orthant2.minimize_orthant2` 比较原点、两个轴上的极小值、正定 Hessian 对应的内部驻点。秩为一时检查是否整条线段取相同最低值。负曲率或平坦方向上的负斜率可给出逃逸射线。其余未满足严格判据的边界情况保留未判定。

## 如何解释结果

这里的真空判据是给定的 $Z_2$ 在**规范轨道上**是否保持。$Z_2$ 将 $z$ 变为 $-z$，故 $z\ne0$ 给出规范不变的破缺证据。只有 $\eta$ 取得 VEV 时，可用 $SU(2)$ 中心元补偿符号变化。两个非零双重态正交时，可用作用在双重态空间上的电弱变换固定 $H$ 并翻转 $\eta$。这两种情形仍然可能给出物理上不可接受的真空，不能把 `parity=preserved` 当成标准电弱真空的充分条件。判定常规惰性真空还要检查 `phase=inert`。

| 字段 | 含义 |
| --- | --- |
| `phase` | `origin`、`inert`、`eta_only`、`mixed`、`mixed_charged`、`degenerate`、`unbounded` 或 `undetermined` |
| `parity` | `preserved`、`broken` 或 `undetermined`。有相反判据的简并轨道、无界或数值敏感时保留未判定 |
| `strict_bfb`、`bounded_from_below` | 前者对应严格四次判据。后者给出完整势的下界判断，未知时为 null |
| `minimum`、`minima` | 全局最低势能与代表点。`continuum` 表示已识别的连续简并，代表数不能用于计数所有真空 |
| `inert` | $x=-m_1^2/\lambda_1>0$ 的惰性支及其带电、实中性、虚中性质量平方。该支可能是鞍点或亚稳态 |
| `diagnostics`、`status` | `partial` 要结合诊断读取。`complete` 也可能是找到了无下界的证明 |

此分析只适用于给定参数点的经典势。逐点输入跑动参数可发现值得复核的区域。仅改变重整化尺度不能单独证明物理相变或热历史中的宇宙学 $Z_2$ 破缺。还需讨论量子有效势、质量阈值和温度效应，参见 [Merle 与 Platscher](https://arxiv.org/abs/1502.03098) 和 [Alvarez 等](https://arxiv.org/abs/2110.04311)。
