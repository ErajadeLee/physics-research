# Connect a local MCP client

[简体中文](MCP.zh-CN.md) · [Task reference](README.md) · [Research contracts](REPORTING.md)

The Physics Dispatch MCP server runs local calculations over standard input and output. Use it when your AI client supports a local stdio server. The server provides no shell, general file access, HTTP listener or model API key interface. A connected client may forward tool arguments and results to an external service. Review its privacy settings before sharing unpublished models.

## Install and connect

If you installed the Python wheel in a Python 3.10+ virtual environment, use that environment's interpreter. From a source checkout, you can install the four calculation modules and dispatcher together with `python -m pip install .`.

For a client that supports TOML, replace `command` with the environment's Python executable and `cwd` with the working directory. TOML single quotes preserve Windows backslashes. On macOS or Linux, use an absolute path such as `/path/to/venv/bin/python`.

```toml
[mcp_servers.physics]
command = 'C:\path\to\venv\Scripts\python.exe'
args = ["-I", "-B", "-X", "utf8", "-m", "physics_dispatch.mcp_server"]
cwd = 'C:\path\to\project'
startup_timeout_sec = 30
tool_timeout_sec = 600
```

If you use the extracted Codex skill instead, install its dependencies and run `python -I -B -X utf8 scripts/physics.py mcp-config` from the skill directory. It prints a configuration for the embedded launcher with report mode enabled. Review it before adding it to the client. The launcher does not edit your settings. Regenerate the snippet after moving the skill.

Graphical clients can use the same command, arguments and working directory. Look for the `physics` connection in the client's tool list. When launched manually, the server waits for protocol messages.

## Choose the research scope

| Arguments to append | Tools | Who sets the scope |
| --- | ---: | --- |
| None | 4 | Each request selects an independent local task |
| `"--report-contract", "contract.json"` | 8 | The researcher supplies a fixed [contract](REPORTING.md) at startup |
| `"--report"` | 8 | The first client that supplies a model to `physics_report_plan` chooses the scope |

Use a preconfigured contract to restrict the agent to particular tasks and comparisons. Resolve relative paths against `cwd`. Supply only session settings in the contract file. Remove the CLI-only `actions` list if adapting a replay file. Strict mode permits the required tasks and only the controls in `required_controls`. Use `--report` only if you trust the client to choose the model and contract.

Each report server process holds one in-memory session. Restarting it clears the session. The report generation tool returns structured data. The host exports files separately, with English as the default language for the rendered views. The [report guide](REPORTING.md) describes language selection and replay.

## Try a planning request

> Use `physics_catalog` and `physics_plan` to plan the supplied Ma example. Explain which checks distinguish one-loop stability of λ₅ = 0, a change in sign of the inert scalar mass parameter and preservation of Z₂ in the vacuum. List missing inputs and stop before computing.

In ordinary mode, inspect `physics_catalog`, expand named inputs with `physics_example`, then plan and run with `physics_plan` and `physics_run`. For a bound session start by reading `physics_report_plan({})`. Use illustrative examples only when requested and allowed by the session. Check status, diagnostics, scope and partial results after each run.

## Transport and limits

- The server exchanges one UTF-8 JSON-RPC 2.0 message per line. It supports discovery with per-request metadata for 2026-07-28, and initialization for older versions including 2025-11-25 and 2025-06-18.
- Requests are limited to 1 MiB and responses to 4 MiB. Reduce the task or use the offline CLI to export large reports. The server rejects duplicate keys and nonfinite numbers.
- Up to eight outstanding calculations run serially. Cancellation skips queued work and suppresses a running calculation's response. The underlying solver can continue after the client times out.
- Tool argument errors return `isError`. Malformed requests, unknown tools and unsupported protocols return JSON-RPC errors.

## Offline checks

From a source checkout, run the following tests to exercise subprocess communication, tool schemas, negotiation, error handling, cancellation and report scope.

```sh
python -B -m unittest discover -s tests -p test_physics_mcp.py -v
python -B -m unittest discover -s tests -p test_report_cli.py -v
```

## References

- [MCP configuration in Codex](https://developers.openai.com/codex/mcp/)
- [Initialization in the 2025-06-18 protocol](https://modelcontextprotocol.io/specification/2025-06-18/basic/lifecycle)
- [Stdio in the 2026-07-28 protocol](https://modelcontextprotocol.io/specification/2026-07-28/basic/transports/stdio), [discovery](https://modelcontextprotocol.io/specification/2026-07-28/server/discover) and [tools](https://modelcontextprotocol.io/specification/2026-07-28/server/tools)
