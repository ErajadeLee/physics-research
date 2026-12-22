# Using the Physics Research skill and MCP

[简体中文](#中文使用说明) · [Quickstart](../README.md) · [Local MCP](../physics_dispatch/MCP.md)

## Install the released skill

**Download `PhysicsResearch-Codex-1.1.0rc7.zip`.** On a machine with a compatible Codex runtime, extract the archive, place its single `physics-research/` folder as shown below and restart Codex. You can start a study without running a Python command, using pip, installing a wheel or building from source.

If upgrading, first move any older copy to a backup outside all skill search directories. Do not merge the two versions. Check the final path for an accidental extra directory level.

| Platform | Final location of the skill instructions |
| --- | --- |
| Windows | `$HOME\.codex\skills\physics-research\SKILL.md` |
| macOS or Linux | `$HOME/.agents/skills/physics-research/SKILL.md` |

The [skill](../skills/physics-research/SKILL.md) guides Codex through planning, calculations and interpretation. The ZIP includes all five Python modules under `scripts/suite/` and SymPy 1.14.0 and mpmath 1.3.0 under `scripts/vendor/`. The host provides Python 3.10+ and NumPy `>=1.24,<3`. The local calculations require no network connection. Codex or another AI client may contact an external service and transmit prompts or files. Check its data settings before using unpublished inputs.

Open your research project and start a new conversation. Keep models, generated reports and client settings outside the skill directory.

> $physics-research Read my fields.json. List the required checks and missing physical inputs. Stop before calculating or exporting a report.

## From a prompt to a checked field table

Codex can turn a natural-language description into a field table. The local CLI and Python API take structured inputs. You can start without preparing a file.

> $physics-research Extend the three-generation Standard Model by one complex scalar η in (1, 2, +1/2) under SU(3)c × SU(2)L × U(1)Y with Q = T₃ + Y. Only η is odd under a global Z₂. Show the inferred field table, then compute only the one-loop gauge coefficients.

Review the [reference table and task JSON](../skills/physics-research/README.md#describe-the-fields-in-your-prompt). Check the seven multiplet entries, including exactly one extra doublet. Verify group order, spin, reality, multiplicities, fermion chirality, hypercharge signs and the discrete charges. In the legacy format `z2=1` denotes odd parity and `z2=0` even parity. Codex should ask only about material ambiguities and proceed when assignments are clear. To review the input without computing, ask it to stop after showing the table.

The expected coefficients are $(-7,-3,7)$ in that gauge order. Neither a `ready` task plan nor the coefficients alone establish that Codex encoded the intended model. Reversing the new field's hypercharge sign or changing its parity leaves these one-loop coefficients unchanged.

- `report --model fields.json --plan-only` validates a raw field table and previews the default study. It performs no solver runs.
- `plan gauge --inputs gauge.json` and `run gauge --inputs gauge.json` take the field table under the top-level `model` key. Use the same input for both.
- A focused report preview can use `report --inputs contract.json --plan-only` with `model` and `"tasks": ["gauge"]`. The [sample contract](../examples/eta-study.json) is also included in the ZIP under `scripts/suite/examples/eta-study.json`. A request for coefficients alone needs no report.

## Optional installation checks

The launchers preserve your current directory. Run the appropriate command from your project. Replace `doctor` with `catalog` to see available tasks.

**Windows PowerShell**

```powershell
& "$HOME\.codex\skills\physics-research\scripts\physics.ps1" doctor
```

**macOS or Linux**

```sh
sh "$HOME/.agents/skills/physics-research/scripts/physics.sh" doctor
```

`doctor` checks the required modules, dependency versions and the [UVBuilder 0.23.0 catalog](../physics_core/data/PROVENANCE.md). A default installation should report `status=ready`, `finite_catalog=verified`, `finite_catalog_source=bundled` and `finite_group_count=312`. In `dependency_sources`, `sympy` and `mpmath` should read `bundled`, and `numpy` should read `host`.

A nonempty `PHYSICS_FINITE_GROUPS` selects `finite_catalog_source=environment`. The selected file must match the bundled snapshot's SHA-256 digest. If the path or digest is wrong, fix or unset the variable and run `doctor` again.

If Windows blocks the PowerShell script and you have verified the source of the extracted files, run the check directly with the compatible Codex Python runtime. This leaves the execution policy unchanged.

```powershell
& "$HOME\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe" -I -B -X utf8 "$HOME\.codex\skills\physics-research\scripts\physics.py" doctor
```

## Interpreter selection and fallback

For the installed ZIP, the launchers look for Python 3.10+ with NumPy `>=1.24,<3`. When `PHYSICS_PYTHON` is set, they try only that executable. Correct its path or unset the variable to resume automatic selection.

| System | Automatic search order for the ZIP |
| --- | --- |
| Windows | `$HOME\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe`, then the active virtual environment, `python` on PATH and `py -3` |
| macOS and Linux | `$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3`, then `bin/python` in that runtime, the active virtual environment, and finally `python3` and `python` on PATH |

If no compatible runtime is available, first look for an existing environment with both Python and NumPy. Otherwise, create a separate environment with Python 3.10+ and install `"numpy>=1.24,<3"` there. Python runs in isolated mode, so a user-site installation can be invisible. Set `PHYSICS_PYTHON` to the full interpreter path, then retry `doctor`. The skill supplies SymPy and mpmath. No changes to the Codex runtime are needed.

For example, if your project already has a suitable `.venv`, select it in PowerShell with `$env:PHYSICS_PYTHON = "$PWD\.venv\Scripts\python.exe"` or on macOS and Linux with `export PHYSICS_PYTHON="$PWD/.venv/bin/python"`. The variable must be visible to whichever process launches the skill, including Codex.

If you have Python 3.10+ but need NumPy, you can create a separate environment from the project directory. These fallback commands may require access to a package index. Skip them if `doctor` already reports `ready`.

**Windows PowerShell**

```powershell
python -m venv .venv
& ".\.venv\Scripts\python.exe" -m pip install "numpy>=1.24,<3"
$env:PHYSICS_PYTHON = "$PWD\.venv\Scripts\python.exe"
& "$HOME\.codex\skills\physics-research\scripts\physics.ps1" doctor
```

**macOS or Linux**

```sh
python3 -m venv .venv
.venv/bin/python -m pip install "numpy>=1.24,<3"
export PHYSICS_PYTHON="$PWD/.venv/bin/python"
sh "$HOME/.agents/skills/physics-research/scripts/physics.sh" doctor
```

## Optional MCP and research scope

After installing the skill in its final location, replace `doctor` with `mcp-config` to print a configuration for that interpreter and archive location. Review the settings before adding them to a trusted project. This command leaves your configuration unchanged.

- Replace `doctor` with `mcp` to start the local server. From a checkout or an installed wheel use `python -m physics_dispatch.mcp_server`. Both expose four independent task tools without a session contract.
- Append `--report` to let the client initialize one session. Use `--report-contract CONTRACT.json` instead to bind a trusted contract on startup. For server configuration, omit the sample CLI `actions` from the contract.
- In a strict report session, `tasks` defines both the authorized tasks and the required coverage. `required_controls` defines which tasks require and allow comparisons. Previews can still describe optional questions. A new contract is needed to authorize more work.
- `report --inputs CONTRACT.json --plan-only` preflights the sequence without running the solvers. Check inputs, missing data, projected evidence references and the scope of controls. Actual receipts can still invalidate a comparison. See [report semantics](../physics_dispatch/REPORTING.md).

## Build only from a source checkout

To **run the source checkout directly**, use an existing environment with all dependencies in [requirements.txt](../requirements.txt), or set `PHYSICS_PYTHON` to the interpreter in that environment. Source mode uses host NumPy, SymPy and mpmath. Without an explicit override, the source launchers look in the active virtual environment, then PATH, then the Codex runtime. Only the packaged skill has `scripts/vendor/`.

If you need a fresh skill ZIP from the full source, use a dedicated Python 3.10+ build environment and run both commands from the repository root. The first installs pinned wheels and may require a local cache or package index. Neither command installs the skill or changes client settings.

```sh
python -m pip install --only-binary=:all: --require-hashes --no-deps -r tools/skill-requirements.txt
python -B tools/package_physics_skill.py
```

The default output is `dist/PhysicsResearch-Codex-1.1.0rc7.zip`. The builder refuses to overwrite an existing archive. To rebuild, append `--out NEW.zip` with a fresh output path. For the [ordinary wheel or Python source installation](../README.md#2-run-the-python-suite-directly), use the standard calculation dependencies.

## 中文使用说明

### 安装已发布的技能

下载 `PhysicsResearch-Codex-1.1.0rc7.zip`，解压到空目录，保留完整的 `physics-research/` 文件夹。如果已有旧版，先将其移到所有技能搜索目录之外备份，不要合并新旧文件。将新版放到对应位置，核对下表中的完整路径，然后重启 Codex，打开研究项目。

| 系统 | 技能指令文件 |
| --- | --- |
| Windows | `$HOME\.codex\skills\physics-research\SKILL.md` |
| macOS 或 Linux | `$HOME/.agents/skills/physics-research/SKILL.md` |

技能指令负责引导 Codex 规划和解释结果。`scripts/suite/` 含五个 Python 模块，`scripts/vendor/` 含 SymPy 1.14.0 和 mpmath 1.3.0。宿主提供 Python 3.10+ 和 NumPy `>=1.24,<3`。如果 Codex 的运行环境兼容，解压放好并重启即可，无需手动运行 Python、使用 pip、安装 wheel 或从源码构建。

计算程序可离线执行。Codex 等 AI 客户端本身可能需要联网，也可能将输入发给服务端。请将模型与报告保存在技能目录外，使用未发表数据前先核对客户端的数据处理设置。

> $physics-research 请阅读我提供的 fields.json，仅制定研究计划。列出必需检验与缺失的物理输入，不执行计算，不导出报告。

### 直接描述模型

可以用自然语言把场及其表示告诉 Codex。它负责生成结构化场表。直接调用命令行或 Python 接口时，需要传入结构化数据。

> $physics-research 在三代标准模型中增加一个复标量 η。按 SU(3)c × SU(2)L × U(1)Y 的顺序，表示为 (1, 2, +1/2)，取 Q = T₃ + Y。全局 Z₂ 下只有 η 为奇。请先展示识别出的场表，然后只计算一圈规范系数。

[技能 README](../skills/physics-research/README.md#describe-the-fields-in-your-prompt) 给出了对应的两个完整 JSON。内置三代标准模型有六条场记录，加入一个复标量双重态后应有七条。请逐项核对群因子顺序、自旋、实性、味重数、费米子手性、超荷符号和离散荷。旧版场表用整数 `z2=1` 表示奇，`z2=0` 表示偶。信息明确时可直接继续，有实质歧义时再询问。若要自己先核对，可写明“只展示场表，到此停止”。

本例按上述顺序得到 $(-7,-3,7)$。把 η 的超荷改成负值或改变奇偶性，三个系数都可以保持不变。因此还要核对实际输入，不能只看系数或 `ready` 状态。

- `report --model fields.json --plan-only` 读取裸场表，校验模型并预览默认研究计划，不执行求解。
- `plan gauge --inputs gauge.json` 和 `run gauge --inputs gauge.json` 使用同一份任务输入，需将场表放在最外层的 `model` 键下。
- 若只预览一圈规范系数的报告计划，可在约定文件中并列写入 `model` 与 `"tasks": ["gauge"]`，然后使用 `report --inputs contract.json --plan-only`。[示例约定](../examples/eta-study.json)也随技能 ZIP 提供，位于 `scripts/suite/examples/eta-study.json`。单独计算系数无需生成报告。

### 可选自检和解释器选择

在 Windows PowerShell 中运行

```powershell
& "$HOME\.codex\skills\physics-research\scripts\physics.ps1" doctor
```

在 macOS 或 Linux 中运行

```sh
sh "$HOME/.agents/skills/physics-research/scripts/physics.sh" doctor
```

默认安装后，自检应显示 `status=ready`、`finite_catalog=verified`、`finite_catalog_source=bundled` 和 `finite_group_count=312`。在 `dependency_sources` 中，`sympy` 和 `mpmath` 应显示 `bundled`，`numpy` 应显示 `host`。

设置非空的 `PHYSICS_FINITE_GROUPS` 后，来源变为 `environment`，指定文件的 SHA-256 摘要必须与内置快照相同。路径或摘要错误时不会自动回退，请修正或清除该变量后重新自检。

若 Windows 阻止运行 `.ps1`，请先核对解压文件的来源。若本机装有兼容的 Codex 运行环境，可以直接运行下列命令自检，无需调整执行策略。

```powershell
& "$HOME\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe" -I -B -X utf8 "$HOME\.codex\skills\physics-research\scripts\physics.py" doctor
```

已安装的 ZIP 启动脚本先检查 `PHYSICS_PYTHON`。如已设置，则只尝试指定的解释器。路径有误或版本不兼容时，请更正或取消该变量以恢复自动选择。未设置时会依次查找以下位置。

- Windows 先试 `$HOME\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe`，再试已激活的虚拟环境，最后试 PATH 中的 `python` 和 `py -3`。
- macOS 和 Linux 先试 `$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3`，再试该运行环境下的 `bin/python` 和已激活的虚拟环境，最后试 PATH 中的 `python3`、`python`。

若未匹配到可用环境，可用 `PHYSICS_PYTHON` 指定已有 Python 解释器的完整路径，确保 Codex 也能读取该变量。若没有合适环境，可单独准备 Python 3.10+ 并在独立虚拟环境中安装 NumPy，无需修改 Codex 自带环境。启动脚本采用隔离模式，用户级安装的包可能不可见。命令示例见上方[解释器选择与回退](#interpreter-selection-and-fallback)。

### 可选 MCP 与研究范围

在最终安装位置使用上方自检命令，将 `doctor` 换成 `mcp-config` 可输出配置建议。请核对后再决定是否写入可信项目，工具不会自动修改配置。将 `doctor` 换成 `mcp` 可启动服务。从源码根目录或安装 wheel 后使用 `python -m physics_dispatch.mcp_server`。普通 MCP 四工具接口独立执行任务。追加 `--report` 后提供八个工具，默认严格限制任务和对照。需要预置研究范围时，改用 `--report-contract` 传入只含研究约定的 JSON，移除用于 CLI 回放的 `actions`。详见 [MCP](../physics_dispatch/MCP.zh-CN.md) 和[报告约定](../physics_dispatch/REPORTING.zh-CN.md)。

### 仅在需要从源码构建时执行

直接从源码运行时，优先使用已具备 [requirements.txt](../requirements.txt) 所列依赖的环境，也可用 `PHYSICS_PYTHON` 指定该环境的解释器。源码模式下，宿主环境提供 NumPy、SymPy 和 mpmath，技能 ZIP 才包含 `scripts/vendor/`。未指定解释器时，源码启动脚本依次检查已激活的虚拟环境、PATH 和 Codex 运行环境。

在独立的 Python 3.10+ 构建环境中进入源码根目录，按[构建步骤](#build-only-from-a-source-checkout)先安装锁定的构建依赖，再打包。安装可能需要访问软件源或缓存。默认生成 `dist/PhysicsResearch-Codex-1.1.0rc7.zip`，重复构建需用 `--out NEW.zip` 指定新文件。独立使用 wheel 或源码计算的安装方式见[中文快速入门](../README.zh-CN.md)。
