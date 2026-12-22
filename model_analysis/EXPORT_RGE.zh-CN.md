# 导出经典分量作用量

[English](EXPORT_RGE.md) · [模型分析](README.zh-CN.md)

`export-rge` 读取模型及其参数族，建立规范化的实标量坐标、势、左手 Weyl 质量矩阵和规范生成元。导出只需要 Physics Core、Model Analysis 和 SymPy。由下游 Physics RGE 生成方程。

```powershell
python -m model_analysis export-rge --model model_analysis/examples/rg_scalar_fields.json --config model_analysis/examples/rg_scalar.json
python -m model_analysis export-rge --model model_analysis/examples/sm_fields.json --config model_analysis/examples/rg_sm_top.json
python -m model_analysis export-rge --model model_analysis/examples/ma_symmetry_fields.json --config model_analysis/examples/rg_ma_one.json
```

参数族可用 `real_symbols`、`parameters`、`matrices` 和 `unspecified`。先用同一版本的 `lagrangian` 结果核对系数对应的具体不变量。不要把一个场表的内部系数编号直接套到另一个场表。指定 `unspecified` 为 `zero` 会显式关闭未列出的项，能否对一圈流封闭由下游检查。也可保留独立坐标，导出时自动改写内部保留名。

| 示例文件 | 系数约定 |
| --- | --- |
| `rg_scalar.json` | 实单态势 $m^2 s^2/2+\lambda s^4/24$ |
| `rg_sm_top.json` | $m^2 H^\dagger H+\lambda (H^\dagger H)^2$，只保留顶 Yukawa |
| `rg_ma_doublets.json` | $m_1^2 H^\dagger H+m_2^2\eta^\dagger\eta$，自耦合系数为 $\lambda_{1,2}/2$，混合项按 $\lambda_3,\lambda_4$ 及 $\lambda_5/2+\mathrm{h.c.}$ 的惯例，关闭 Yukawa 与费米子质量 |
| `rg_ma_one.json` | 上一行另加 $y_t,y_N,M_N$，其中 $c_{V,5}=\lambda_3$、$c_{V,6}=\lambda_3+\lambda_4$ 对应实际不变量基底 |

程序将标量动能通过 Cholesky 分解规范化，按复场实嵌入转换生成元，用 Dynkin 指标校准规范场的度量。对称 Weyl 矩阵复用质量模块的费米子排序及重复因子。规范协变微分项使用长根平方为二的归一化。当前多 U(1) 动能混合请单独走规范计算。

`status=complete` 表示成功导出给定局域作用量。`components.fields` 为实坐标名，`scalar_terms` 逐行记录幂次和系数，`weyl_entries` 为上三角的行、列、实部、虚部，`weyl_fields` 关联原场，`scalar_generators` 给出稀疏矩阵。`action_id` 绑定 `model_id`、`family_id` 与分量。输出中保留的 `bindings` 和 `coordinates` 可用于核查约定。
