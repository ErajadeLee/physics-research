# 参数关系是否由经典连续对称性要求

[English](PROTECTION.md)

使用与多参数分层一致的实仿射绑定和参数关系语法。可只给一个实参数。目标是检验在允许变动的参数族内，保持指定关系上的共同连续对称性是否强制这些关系成立。系统按未破缺的局域作用量计算，固定为零的其他耦合不会自动恢复。需安装 SymPy 1.13 或 1.14。

## 运行

在源码根目录运行下列命令。若仅安装了 wheel，请把示例输入路径改为对应模块下 examples 目录内的文件路径。

~~~powershell
python -m model_analysis protection --model model_analysis/examples/strata_triplet_model.json --protection-config model_analysis/examples/protection_partial.json
python -m model_analysis protection --model model_analysis/examples/st_symmetry_fields.json --protection-config model_analysis/examples/protection_st.json
$ma = python -m model_analysis protection --model model_analysis/examples/ma_symmetry_fields.json --protection-config model_analysis/examples/protection_ma.json | ConvertFrom-Json
python -m quantum_analysis rg-stability --config quantum_analysis/examples/rg_ma_lambda5.json --relations $ma.relations_json
~~~

首例是三个同电荷复标量，二次矩阵为 $\mathrm{diag}(x,y,0)$，其余相互作用固定为零。给定 $x=y$ 和 $x=2$ 时，第一条约束把两个场的独立相位扩展到共同的 $U(2)$ 旋转。保持该旋转要求简并，允许共同取值变化。输出 partly_protected，逐项证据中第一项的余式为 0，第二项仍含自由质量参数。若写成不同但等价的约束生成集，逐项判读可能改变。enforced_relations 始终列出实际导出的完整约束。

## 数学依据

以 $M(p)t=0$ 表示作用量的一阶不变条件，$p$ 为参数，$t$ 为动能基底变换生成元的实坐标。未绑定的独立耦合须显式选择 independent_mode=common，每个独立耦合的变分分别为零。规范群中已表示的连续方向从报告维数中扣除。

1. 在未加约束的整个参数族求共同生成元。
2. 将矩阵每个元素对输入理想 $I=\langle f_a\rangle$ 取正规余式。逐个单项式分离系数，取常数核 $K$。核中每个生成元都在约束集上保持作用量。
3. 将生成元逐个代回未施加参数关系的 $M(p)$，得到保持这些生成元的理想 $J=\langle (M K^\mathsf{T})_{ij}\rangle$。程序复核 $J\subseteq I$。该步骤可防止把对称性维数增加误读为所有附加方程都受到保护。
4. 逐项计算 $f_a$ 对 $J$ 的余式。只有输入域有实点、生成元确实增加且非平凡关系余式为零时，才对该关系报告保护证据。普通理想足以提供正证据，一般实根理想和随参数连续变化的生成元可能给出更强的结论。

| verdict | 解释 |
| --- | --- |
| protected | 所有非恒等关系都有上述证据 |
| partly_protected | 至少一条关系有证据，另有非恒等关系未获证实 |
| not_established | 此检查未能证明所列非平凡关系受保护 |
| empty、identity | 参数域已证为空或输入只含恒等式 |
| undetermined | 缺少实点证据或未完成计算 |

status 指计算是否按范围完成。即使 complete，也应查看 verdict、checks、enforced_relations 和 diagnostics。没有求解更大参数空间中补偿变化的可能性。未检验有限变换、真空、反常、量子修正或全阶稳定性。

## 数据交换

模型、参数族、实数变量顺序和零关系由独立的 relations_id 绑定。伴随文件 relations.json 通过公共接口生成，两个上层模块无需互相导入。更换模型、变量顺序或方程后须重算记录。校验用于检查交接一致性，不能认证文件作者或验证外部方程的物理来源。

family_symbols 是参与作用量的实参数。可选 spectators 列出仅在后续计算中用到的额外实变量，如规范耦合或 Yukawa 迹。real_symbols 是前两者依次连接的序列。旁观量不能出现在本项经典关系中。对应 β 函数允许只给实际求导所需的分量。

Ma 示例选择实 $\lambda_5$，取势能中 $\lambda_5(\Phi^\dagger\eta)^2/2+\mathrm{h.c.}$。编译后的共轭项系数 c_V_4 绑定为 lambda5/2。单态–三重态示例允许共轭块系数 c_V_10 为 $x+i y$。系数编号来自随附模型的编译结果，修改场表时需按场乘积和归一化重新核对。
