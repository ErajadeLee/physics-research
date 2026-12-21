# Optional finite-group catalog / 可选有限群目录

The repository and its packages omit the UVBuilder catalog. Only calculations using a group of `kind="finite"` require catalog data. Lie groups, `kind="cyclic"` and tensors with explicit generators work without it. The software makes no network request to obtain a catalog.

仓库和发布包均不附带 UVBuilder 目录。只有 `kind="finite"` 的群因子查询需要外部数据。李群、`kind="cyclic"` 循环群以及显式给出生成元的张量计算可直接运行。程序不会联网获取目录。

## Reference data / 参考数据

- Origin · UVBuilder 0.23.0, `Data/FiniteGroups/BundledFiniteGroups.json`
- Format · `UVBuilderFiniteGroupBundle-v1`
- Coverage · 312 groups of order up to 60, with character tables, power maps and representation matrices
- SHA-256 · `5c0bed2d82391d6fcbe4708dad4de36d36bbd4ec2713f93ccc742434a8c95056`

Use a copy you have permission to access, stored **outside this checkout**. Redistribution rights have not been established. The hash identifies the expected file and grants no rights. Preserve its exact bytes and the order of its group and representation labels.

请自行确认文件使用权限并保存在**仓库外部**。再分发授权尚未确认。摘要只标识参考文件，不能证明授权。请保留文件原始字节和群、表示的原有编号。

## Configuration / 配置

Set the environment variable in the process launching the CLI, tests or local MCP server. Restart the server when changing the file. Replace the illustrative path with the absolute path of the authorized copy.

在运行 CLI、测试或本地 MCP 服务的环境中设置变量。请用实际文件的绝对路径替换示例路径。更换文件后，重启服务。

**PowerShell**

```powershell
$env:PHYSICS_FINITE_GROUPS = 'C:\data\BundledFiniteGroups.json'
python -m model_analysis finite 12 3 --tensor 4 4
```

**macOS / Linux**

```sh
export PHYSICS_FINITE_GROUPS=/path/to/BundledFiniteGroups.json
python -m model_analysis finite 12 3 --tensor 4 4
```

The A₄ example above uses catalog group (12, 3) and irrep 4. A missing, unreadable or different file produces a diagnostic. Tests that need this snapshot skip only when the variable is unset or empty. A wrong path or digest is an error.

该示例采用编号 (12, 3) 的 A₄ 群及其第 4 个不可约表示。文件缺失、不可读或摘要不符时会报告错误。只有变量缺省或为空时，依赖此目录的测试才会跳过。

## Custom catalogs / 自定义目录

For local Python and module CLI use, supply a compatible file directly as the group's `data_file` or call `physics_core.finite_group(order, catalog_id, data_file=...)`. This takes precedence over the environment variable. Explicit catalogs have their own digest in a `Model` snapshot. Validate the representation labels and conventions before reuse. Report contracts reject file paths in model data.

在本地 Python 或模块 CLI 中可通过群定义的 `data_file` 指定兼容目录，优先于环境变量。显式指定的文件按自身摘要绑定模型，需自行核对表示编号和约定。研究报告约定不接受模型中的外部文件路径。
