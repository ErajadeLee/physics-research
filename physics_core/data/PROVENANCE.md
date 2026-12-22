# UVBuilder finite-group catalog · UVBuilder 有限群目录

Physics Research includes an unmodified data snapshot from UVBuilder 0.23.0 with permission from UVBuilder developer Shi-Yu Li. The source ZIP, wheel and skill carry the same bytes. This permission concerns inclusion of the snapshot in Physics Research. It does not assign the project's Apache-2.0 license to UVBuilder or the data.

经 UVBuilder 开发者 Shi-Yu Li 同意，Physics Research 随附 UVBuilder 0.23.0 的原始数据快照。源码 ZIP、wheel 和技能包中的文件逐字节一致。授权范围为在 Physics Research 中随附此快照。项目未将自身的 Apache-2.0 许可证扩展到 UVBuilder 或其数据。

The terms in `LicenseRef-UVBuilder-Snapshot.txt` grant no additional downstream redistribution rights for this data, including in forks. The file is in the source root, the skill's `scripts/suite/` directory and the wheel's `.dist-info/licenses/` directory.

`LicenseRef-UVBuilder-Snapshot.txt` 记录了此快照的随包授权，不另行授予下游用户随分支或其他副本再分发数据的权利。可在源码根目录、技能包的 `scripts/suite/` 或 wheel 的 `.dist-info/licenses/` 目录中查看。

## Source · 来源

- UVBuilder 0.23.0 · `Data/FiniteGroups/BundledFiniteGroups.json`
- UVBuilder creators · Ping-Tao Chen, Gui-Jun Ding, Shi-Yu Li, Chang-Yuan Yao (as listed in `PacletInfo.wl`)
- Format · `UVBuilderFiniteGroupBundle-v1` · GAP 4.10.2
- SHA-256 · `5c0bed2d82391d6fcbe4708dad4de36d36bbd4ec2713f93ccc742434a8c95056`
- 2,628,522 bytes · 312 groups of order up to 60, with character tables, power maps and representation matrices

UVBuilder provides an offline generator in `tools/finite_groups.g` using GAP and SmallGrp, with Repsn for matrices of nonsolvable groups. The Python reader uses the JSON directly. No network, GAP, Wolfram runtime or UVBuilder installation is required.

目录包含 312 个阶不超过 60 的群及其特征标表、幂映射和表示矩阵。UVBuilder 的离线生成脚本使用 GAP 和 SmallGrp，非可解群的矩阵生成还需 Repsn。Python 直接读取 JSON，运行时无需联网，也无需安装上述工具或 UVBuilder。

## Example · 示例

```sh
python -m model_analysis finite 12 3 --tensor 4 4
```

In the bundled ordering, A₄ is (12, 3), S₄ is (24, 12) and A₅ is (60, 5). For A₄ the triplet has label 4. Its tensor square gives labels 1, 2 and 3 once each and label 4 twice.

内置编号为 A₄ (12, 3)、S₄ (24, 12)、A₅ (60, 5)。上例将两个 A₄ 三重态相乘，编号 1、2、3 的表示各出现一次，编号 4 的三重态出现两次。

## File selection · 文件选择

1. A model's explicit `data_file` or `physics_core.finite_group(order, catalog_id, data_file=...)` selects a compatible custom catalog. Check its label ordering. The model records its digest. Report contracts reject external model paths.
2. A nonempty `PHYSICS_FINITE_GROUPS` selects a local copy of the reference snapshot. It must match the SHA-256 above. An invalid override produces an error. Unset the variable to restore the default.
3. Otherwise the package reads and verifies the catalog beside this document. If it is missing or damaged, reinstall from a verified package.

显式 `data_file` 优先，可使用兼容的自定义数据。请核对表示编号，模型会记录该文件的摘要。报告约定不接受模型中的外部路径。其次可用非空的 `PHYSICS_FINITE_GROUPS` 指定同一份参考快照。路径错误或摘要不符会报错，清除变量即可恢复默认。未设置或值为空时，程序读取并校验与本文同目录的内置文件。文件缺失或损坏时请使用已校验的发行包重新安装。
