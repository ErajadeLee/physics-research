# 同一模型的量子证据

[English](EVIDENCE.md)

evidence 在同一份物理模型上调度多个已有计算，分别记录规范反常、指定全局流的混合反常、单个循环因子的检查、外部经典保护结论和固定圈阶的重整化群检验。量子程序不依赖经典程序。只有请求 RG 检验时才会尝试载入独立的 Physics RGE 和符号依赖。

## 三个算例

下列命令从源码根目录运行。第一组只需安装 Physics Core 与 Quantum Analysis。

~~~powershell
python -m quantum_analysis evidence --model quantum_analysis/examples/sm_fields.json --config quantum_analysis/examples/evidence_sm.json
~~~

SM 的连续规范反常检验通过。示例同时要求从 $B,L$ 的有理线性组合中寻找能给六夸克场乘积 $(u^c d^c d^c)^2$ 非零电荷的流。所选方向与连续规范流的混合反常为零，但仍有混合引力反常。报告保留 anomaly_status=passed 和 current_status=failed。用户没有提供 RG 任务，rg_status 为 not_requested。

第二组从 SM 场表自动产生规范耦合的方程，再问超荷耦合为零时能否由给定阶的跑动重新生成。

~~~powershell
$g = python -m physics_rge gauge --model physics_rge/examples/gauge_sm.json | ConvertFrom-Json
python -m quantum_analysis evidence --model physics_rge/examples/gauge_sm.json --config quantum_analysis/examples/evidence_gauge.json --system $g.report_json
~~~

超荷耦合的一圈导数正比于 $g_Y^3$。在 $g_Y=0$ 处得到 rg_status=closed。这里只考察规范耦合子系统。

第三组从 Ma 模型的局域作用量先导出实 $\lambda_5=0$ 的经典保护证据，再读取 [Merle 和 Platscher，附录 A](https://arxiv.org/abs/1507.06314) 的一圈方程。

~~~powershell
$c = python -m model_analysis protection --model model_analysis/examples/ma_symmetry_fields.json --protection-config model_analysis/examples/protection_ma.json | ConvertFrom-Json
python -m quantum_analysis evidence --model model_analysis/examples/ma_symmetry_fields.json --config quantum_analysis/examples/evidence_ma.json --classical $c.report_json
~~~

得到 classical_status=protected、rg_status=closed。这个算例中用户没有单独指定要检查的全局流。经典保护和给定阶的 RG 保持性不能单独或联合推出全阶辐射保护。

## 配置和交接

Python 入口为 quantum_analysis.analyze_evidence(model, config, classical=None, system=None)。默认空对象只检查连续规范反常和该入口覆盖的 Witten 条件。以下选项可以独立组合。

| 字段 | 用途 |
| --- | --- |
| currents | 沿用原有 currents 输入，指定一个流或指定候选空间及目标场乘积 |
| discrete | 要逐个检验的循环因子 ID 列表。联合反常需要另用 joint |
| rg | 直接给出已有的 rg-stability 配置，也可仅给关系与测试点并另附完整方程报告 |
| max_weights、max_operations | 控制规范表示和流搜索预算。RG 检验预算在 rg 内单独给出 |

可选的 classical 须为有关系记录的完整 protection 报告。程序复核原始模型表、输入配置摘要、基底标识、参数族标识、逐项约束和关系标识。计算结论来自上游，程序不重新构造作用量，也无法认证报告作者。对于内嵌的方程，用户仍需保证变量、归一化和模型解释正确。

可选的 system 须为绑定同一模型的完整生成报告，同时需要指定待查关系。引擎复核方程和系统标识。若联合提供 classical 与 system，生成的方程还须与经典参数族标识一致。没有模型标识的抽象方程可单独用 Physics RGE 检验。

## 如何解读

- status=complete 表示所请求的计算完成，可同时包含反例。status=partial 表示存在未判定或未完成项目。后端缺失时保留其他已完成结果。
- anomaly_status 只对应原有连续规范反常入口。current_status 记录显式或选出的流。若候选空间内找不到带电方向则返回 no_direction。
- 经典保护生成元与所测试流未自动配对。即使场表相同，用户仍需单独检查二者的对应。
- rg_status 区分 closed、violated、undetermined、empty、incomplete、unavailable 和 not_requested。完整方程或反例见 rg。
- radiative_stability 只保留给定圈阶的结论。all_orders 为 not_established。程序没有计算阈值匹配、有限修正或更高圈效应。

## 同一参数族上的自动生成与经典保护

从源码根目录执行以下命令。选取 Ma 模型一个非零中性 Yukawa 与对应 Majorana 质量，保留顶夸克 Yukawa。所有关闭的项均纳入作用量回代。经典报告与分量作用量使用同一个参数族。

~~~powershell
$m = "model_analysis/examples/ma_symmetry_fields.json"
$a = python -m model_analysis export-rge --model $m --config model_analysis/examples/rg_ma_one.json | ConvertFrom-Json
$b = python -m physics_rge matter --action $a.report_json | ConvertFrom-Json
$c = python -m model_analysis protection --model $m --protection-config model_analysis/examples/protection_ma_one.json | ConvertFrom-Json
python -m quantum_analysis evidence --model $m --config quantum_analysis/examples/evidence_ma_one.json --system $b.report_json --classical $c.report_json
~~~

预期 anomaly_status、classical_status、rg_status 分别为 passed、protected、closed。
