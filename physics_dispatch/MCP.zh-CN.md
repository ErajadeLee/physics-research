# 从 Codex 使用本地物理工具 · Local physics tools in Codex

[English](MCP.md)

本地 MCP 服务通过标准输入输出与客户端通信。默认提供四个工具，在启动服务的 Python 环境中计算。服务不开放命令执行、任意路径读写、HTTP 端口或模型 API 密钥接口。客户端可能会向模型转发工具参数或结果，使用敏感数据前请检查客户端的数据设置。

The local MCP server uses standard input and output. Its four default tools run in the server's Python environment. It exposes no shell, arbitrary file access, HTTP port or API key interface. Check the client's privacy settings before using sensitive data. The client may forward arguments or results to a model.

## 连接 · Connection

在项目根目录，用 Python 3.10 或更高版本的虚拟环境一次安装四个计算模块、调度器和依赖。

From the repository root, use a Python 3.10+ virtual environment to install all four calculation modules, the dispatcher and dependencies together.

```sh
python -m pip install .
```

在客户端的 MCP 设置中添加本地 stdio 服务。支持 TOML 的客户端可以使用下方示例。把 `command` 改为该虚拟环境的 Python 路径，把 `cwd` 改为项目根目录。Windows 路径用 TOML 单引号保留反斜杠。

Add a local stdio server in your client's MCP settings. The example below uses TOML. Replace `command` with the virtual environment's Python executable and `cwd` with the repository root. TOML single quotes preserve Windows backslashes.

```toml
[mcp_servers.physics]
command = 'C:\path\to\venv\Scripts\python.exe'
args = ["-B", "-m", "physics_dispatch.mcp_server"]
cwd = 'C:\path\to\physics-research'
startup_timeout_sec = 30
tool_timeout_sec = 180
```

也可以在图形界面填写相同的命令、参数和工作目录。客户端需要支持本地 stdio。启动后在工具列表中检查 `physics` 连接。单独运行服务会等待协议请求。

The same command, arguments and working directory work in a graphical client with local stdio support. Check the `physics` connection in the client's tool list. A standalone server waits for protocol requests.

## 研究报告模式 · Research report mode

需要限定 Agent 的研究范围时，在 `args` 中追加 `"--report-contract", "contract.json"`，由研究者预先指定[研究约定](REPORTING.zh-CN.md)。文件只放会话设置，动作列表 `actions` 留给离线命令行。默认严格模式仅允许 `tasks` 中的任务和 `required_controls` 中的对照。普通四工具模式无此限制。

To constrain the agent's research scope, append `"--report-contract", "contract.json"` to `args` to load the researcher's [contract](REPORTING.zh-CN.md). Include only session settings in this file. The offline CLI handles `actions`. Strict mode, the default, permits only the listed `tasks` and controls in `required_controls`. The ordinary four-tool mode runs without these restrictions.

也可以只追加 `"--report"`，此时首次提供模型的客户端能选择研究范围和 `scope_mode`。仅在信任客户端作此选择时使用。两种选项均增加四个报告工具。每个进程只保存一个会话，重启后清空。生成工具返回结构化报告，写入本地文件由宿主程序负责。

Alternatively, append `"--report"` only when the first client supplying a model via `physics_report_plan` is trusted to choose the scope and `scope_mode`. Both options add four report tools. Each process holds one in-memory session, cleared on restart. The generation tool returns a structured report. The host controls file export.

MCP 只返回结构化报告，宿主在导出时选择视图语言。默认英文，可通过 CLI 的 `report --language zh` 或 `report --language both` 生成中文或双语视图。

## 对话示例 · Example prompt

> 先调用 physics_catalog 检查当前模块和任务。对 Ma 模型分别判断 λ5=0 的一圈稳定性、惰性标量质量参数是否变号和真空中 Z2 是否保持。缺少输入时列出需要的参数。说明每个结论采用的计算近似。

> Start with physics_catalog. For the Ma model, distinguish one-loop stability of λ5=0, a sign change of the inert scalar mass parameter and preservation of Z2 in the vacuum. Identify missing inputs and the approximations behind each conclusion.

模型可以先调用 physics_catalog，再依据任务说明调用 physics_plan 和 physics_run。没有用户参数时，可以在用户要求演示时使用随包示例，明确标注示例假设。请检查各层的 status、诊断、计算范围和部分结果。传输成功只表示服务返回了报告。

Use `physics_catalog` to inspect tasks, then plan and run with `physics_plan` and `physics_run`. Use presets only for an explicitly requested illustration. Examine status, diagnostics, scope and partial results at every stage. Successful transport confirms delivery only.

## 本地验证与限制 · Offline checks and limits

在源码根目录运行以下测试，覆盖标准输入输出子进程、真实工具目录、版本协商、错误消息和取消通知。

Run the following tests from the repository root to exercise stdio subprocesses, tool schemas, protocol negotiation, error messages, cancellation and report scopes.

```powershell
python -B -m unittest discover -s tests -p test_physics_mcp.py -v
python -B -m unittest discover -s tests -p test_report_cli.py -v
```

- 传输为 UTF-8 单行 JSON-RPC 2.0。检测不到握手时可使用 2026-07-28 的逐请求元数据和 server/discover，也兼容 2025-11-25、2025-06-18 等旧版的 initialize 和 notifications/initialized。服务仅提供工具和 ping。
- 每次接收上限为 1 MiB，每条响应不超过 4 MiB。超限时请缩小任务或使用本地命令行导出完整报告。仅使用 JSON 数据，拒绝重复字段和非有限数值。
- 计算队列最多容纳 8 个未完成请求，按顺序运行。客户端取消请求时，服务跳过尚未开始的任务，抑制已启动计算的返回值。进行中的底层运算会继续到自身结束。客户端超时不等于引擎证明无解。
- 工具参数错误使用 isError 返回可修正的消息。输入格式、方法、工具名或协议版本错误返回 JSON-RPC 错误。客户端可自行决定是否重试。

The server uses one UTF-8 JSON-RPC 2.0 message per line. It supports discovery with per-request metadata for 2026-07-28 and initialization for older versions, including 2025-11-25 and 2025-06-18. Requests are limited to 1 MiB and responses to 4 MiB. Duplicate keys and nonfinite numbers are rejected. Up to eight outstanding calculations run serially. Cancellation skips queued work and suppresses the response of running work, which continues to completion. Tool argument errors return `isError`. Malformed requests, unknown tools and unsupported protocols return JSON-RPC errors.

## 参考文档 · References

- [Codex 的 MCP 配置](https://developers.openai.com/codex/mcp/)
- [2025-06-18 版的初始化流程](https://modelcontextprotocol.io/specification/2025-06-18/basic/lifecycle)
- [2026-07-28 版的标准流传输](https://modelcontextprotocol.io/specification/2026-07-28/basic/transports/stdio)、[能力发现](https://modelcontextprotocol.io/specification/2026-07-28/server/discover)与[工具调用](https://modelcontextprotocol.io/specification/2026-07-28/server/tools)
