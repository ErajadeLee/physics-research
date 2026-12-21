# Using the skill and MCP · 技能和 MCP

## Build the local skill

From the source root, use the Python environment described in the [quickstart](../README.md). Neither command installs a skill or changes your client configuration.

```sh
python -B tools/package_physics_skill.py
python -I -B -X utf8 skills/physics-research/scripts/physics.py doctor
```

The ZIP in `dist/` contains a single `physics-research/` directory. The archive includes the five computational modules. The interpreter supplies dependencies. Extract to an empty test directory first. Choose `--out NEW.zip` when rebuilding. The builder refuses to overwrite an existing file.

The next commands assume you are in the extracted `physics-research` directory with a virtual environment active. The requirements installation needs a local package cache or access to a package index.

```sh
python -m pip install -r scripts/suite/requirements.txt
python -I -B -X utf8 scripts/physics.py doctor
python -I -B -X utf8 scripts/physics.py catalog
python -I -B -X utf8 scripts/physics.py mcp-config
```

`status=ready` means the required modules import and the three dependency versions fall in the supported ranges. `finite_catalog=not_configured` is normal. See [optional finite groups](../physics_core/data/PROVENANCE.md). For a permanent installation, use an empty `physics-research` slot in your Codex skills directory. Preserve any existing copy. Run `mcp-config` again from the permanent location. Review the printed configuration before merging it into a trusted project's settings.

On Windows the PowerShell launcher checks `PHYSICS_PYTHON`, then Python on PATH, then the local Codex runtime or `py -3`. Select an interpreter with the dependencies installed. On other systems use the absolute path of the environment's Python executable. Keep model files, reports and local client settings outside the skill.

## Research scope

The [skill](../skills/physics-research/SKILL.md) distinguishes planning, default field-table studies and explicitly requested tasks. The calculation engine runs locally. An AI client can transmit data externally depending on client settings.

- `python -m physics_dispatch.mcp_server` provides the four independent task tools. It does not enforce a session contract.
- `python -m physics_dispatch.mcp_server --report` lets the client initialize one session. Use `--report-contract CONTRACT.json` instead to bind a trusted contract on startup. For server configuration, omit the sample CLI `actions` from the contract.
- In a strict report session, `tasks` defines both the authorized tasks and the required coverage. `required_controls` defines which tasks require and allow comparisons. Previews can still describe optional questions. A new contract is needed to authorize more work.
- `report --inputs CONTRACT.json --plan-only` preflights the sequence without running the solvers. Check inputs, missing data, projected evidence references and the scope of controls. Actual receipts can still invalidate a comparison. See [report semantics](../physics_dispatch/REPORTING.md).

Example user request

> Use Physics Research to plan a study of my fields.json. List only the required checks and missing physical inputs. Stop before executing calculations or creating reports.

## 中文使用说明

在源码根目录运行上面的打包命令。ZIP 默认生成到 `dist/`。先解压到新的测试目录，然后在解压的 `physics-research` 内用所选 Python 环境安装 `scripts/suite/requirements.txt` 并运行 `doctor`。发行物不附带 Python 依赖或外部群数据。`finite_catalog=not_configured` 不影响常规计算。

安装时保留已有的同名技能。请在最终安装位置重新运行 `mcp-config`，核对输出后再决定是否写入可信项目配置。工具不会自动改动配置。敏感模型和报告应保存在技能目录外，使用 AI 客户端前要确认其数据处理设置。

普通 MCP 四工具接口独立执行任务。报告模式提供八个工具，默认严格限制任务和对照。需要研究者预置边界时，请使用 `--report-contract` 传入只含研究约定的 JSON，移除用于 CLI 回放的 `actions`。有关新会话和授权边界的说明见 [MCP](../physics_dispatch/MCP.md)。

提示词示例

> 请用 Physics Research 阅读我提供的 fields.json，仅制定研究计划。列出必需检验与缺失的物理输入，不执行计算，不导出报告。
