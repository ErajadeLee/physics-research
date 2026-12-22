# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Read-only MCP stdio transport for the same tools exposed by physics_dispatch.api."""
from concurrent.futures import ThreadPoolExecutor
import json
import math
import sys
from threading import RLock


MODERN = "2026-07-28"
LEGACY = ("2025-11-25", "2025-06-18", "2025-03-26", "2024-11-05")
INFO = {"name": "physics-dispatch", "version": "0.19.0"}
PREFIX = "io.modelcontextprotocol/"
CAPABILITIES = {"tools": {}}
MAX_INPUT = 1 << 20
MAX_OUTPUT = 4 << 20
MAX_PENDING = 8


def _reject(value):
    raise ValueError("Invalid JSON number")


def _float(value):
    x = float(value)
    return x if math.isfinite(x) else _reject(value)


def _object(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("Duplicate property")
    return obj


def _json(value):
    return json.dumps(value, ensure_ascii=False, allow_nan=False, separators=(",", ":"))


def _rpc_error(rid, code, message, **details):
    error = {"code": code, "message": message}
    if details:
        error["data"] = details
    return {"jsonrpc": "2.0", "id": rid, "error": error}


def _result(rid, body, modern):
    if modern:
        body = {**body, "_meta": {PREFIX+"serverInfo": INFO}}
    return {"jsonrpc": "2.0", "id": rid, "result": body}


def _tool_result(rid, data, modern, structured):
    try:
        text = _json(data)
    except (ValueError, TypeError, RecursionError):
        return _rpc_error(rid, -32603, "Invalid JSON result")
    payload = {"isError": data.get("status") == "error",
               "content": [{"type": "text", "text": text}]}
    if structured:
        payload["structuredContent"] = data
    if modern:
        payload["resultType"] = "complete"
    return _result(rid, payload, modern)


def _wire(response):
    try:
        encoded = _json(response).encode("utf-8")
        if len(encoded) <= MAX_OUTPUT:
            return encoded + b"\n"
        message = "Response exceeds 4 MiB. Request a smaller calculation."
    except (ValueError, TypeError, RecursionError):
        message = "Result is not finite UTF-8 JSON."
    rid = response.get("id")
    return json.dumps(_rpc_error(rid, -32603, message)).encode("ascii") + b"\n"


class _Server:
    def __init__(self, output, catalog, invoke, executor):
        self.write_to = output
        self.invoke = invoke
        self.executor = executor
        self.version = None
        self.initialized = False
        self.lock = RLock()
        self.pending = {}
        self.catalog = catalog
        self.tools = self._schemas()

    def _schemas(self):
        tools = {}
        for item in self.catalog():
            name = item["name"]
            if name in tools:
                raise ValueError("Duplicate tool name.")
            tools[name] = {"name": name, "description": item["description"],
                           "inputSchema": item["parameters"]}
        return tools

    def send(self, response):
        wire = _wire(response)
        with self.lock:
            self.write_to.write(wire)
            self.write_to.flush()

    def _calculate(self, rid, name, arguments, modern, structured):
        with self.lock:
            if not self.pending[rid]:
                del self.pending[rid]
                return
        try:
            data = self.invoke(name, arguments)
            response = _tool_result(rid, data, modern, structured)
        except (ValueError, KeyError, TypeError, ArithmeticError) as exc:
            error = {"status": "error", "message": str(exc)[:1000]}
            response = _tool_result(rid, error, modern, structured)
        except Exception:
            response = _rpc_error(rid, -32603, "Calculation failed. Check installed packages and inputs.")
        with self.lock:
            if self.pending.pop(rid):
                self.send(response)

    def handle(self, request):
        if (not isinstance(request, dict) or request.get("jsonrpc") != "2.0"
                or not isinstance(request.get("method"), str)):
            return self.send(_rpc_error(None, -32600, "Invalid Request"))
        method = request["method"]
        params = request.get("params", {})
        if "id" not in request:
            if method == "notifications/initialized" and self.version:
                self.initialized = True
            if method == "notifications/cancelled" and isinstance(params, dict):
                key = params.get("requestId")
                with self.lock:
                    if type(key) in (str, int) and key in self.pending:
                        self.pending[key] = False
            return
        rid = request["id"]
        if type(rid) not in (str, int):
            return self.send(_rpc_error(None, -32600, "Expected a string or integer request ID"))
        if not isinstance(params, dict) or not isinstance(params.get("_meta", {}), dict):
            return self.send(_rpc_error(rid, -32602, "Expected object parameters"))
        meta = params.get("_meta", {})
        modern = PREFIX+"protocolVersion" in meta or method == "server/discover"
        if modern:
            version = meta.get(PREFIX+"protocolVersion")
            if not isinstance(version, str):
                return self.send(_rpc_error(rid, -32602, "Missing protocolVersion in _meta"))
            if version != MODERN:
                return self.send(_rpc_error(rid, -32022, "Unsupported protocol version",
                                            requested=version, supported=[MODERN, *LEGACY]))
            if not isinstance(meta.get(PREFIX+"clientCapabilities"), dict):
                return self.send(_rpc_error(rid, -32602, "Missing clientCapabilities in _meta"))
        if method == "server/discover":
            body = {"supportedVersions": [MODERN, *LEGACY], "capabilities": CAPABILITIES,
                    "resultType": "complete"}
        elif method == "initialize" and not modern:
            version = params.get("protocolVersion")
            if not isinstance(version, str):
                return self.send(_rpc_error(rid, -32602, "Missing protocolVersion"))
            if self.version:
                return self.send(_rpc_error(rid, -32600, "Already initialized"))
            self.version = version if version in LEGACY else LEGACY[0]
            body = {"protocolVersion": self.version, "capabilities": CAPABILITIES,
                    "serverInfo": INFO}
        elif method == "ping":
            body = {}
        elif not (modern or self.initialized):
            return self.send(_rpc_error(rid, -32002, "Initialize the server first"))
        elif method == "tools/list":
            if params.get("cursor"):
                return self.send(_rpc_error(rid, -32602, "Invalid cursor"))
            # In --report mode the first contract narrows the permitted tasks.
            # Invocation enforces the contract even if the client cached an older list.
            self.tools = self._schemas()
            body = {"tools": list(self.tools.values())}
            if modern:
                body["resultType"] = "complete"
        elif method == "tools/call":
            name = params.get("name")
            arguments = params.get("arguments", {})
            if not isinstance(name, str) or name not in self.tools:
                return self.send(_rpc_error(rid, -32602, "Unknown tool"))
            if not isinstance(arguments, dict):
                return self.send(_rpc_error(rid, -32602, "Tool arguments must be an object"))
            with self.lock:
                if rid in self.pending:
                    return self.send(_rpc_error(rid, -32600, "Duplicate pending request ID"))
                if len(self.pending) >= MAX_PENDING:
                    return self.send(_rpc_error(rid, -32000, "Calculation queue full"))
                self.pending[rid] = True
            structured = modern or self.version in LEGACY[:2]
            self.executor.submit(self._calculate, rid, name, arguments, modern, structured)
            return
        else:
            return self.send(_rpc_error(rid, -32601, "Method not found"))
        self.send(_result(rid, body, modern))


def serve(source, output, *, catalog=None, invoke=None):
    """Read bounded UTF-8 JSON lines and serialize scientific work on one worker."""
    if catalog is None or invoke is None:
        from .api import tools_catalog, invoke as dispatch
        catalog = catalog or tools_catalog
        invoke = invoke or dispatch
    with ThreadPoolExecutor(max_workers=1) as worker:
        server = _Server(output, catalog, invoke, worker)
        while line := source.readline(MAX_INPUT+1):
            if len(line) > MAX_INPUT:
                while line and not line.endswith(b"\n"):
                    line = source.readline(MAX_INPUT+1)
                server.send(_rpc_error(None, -32600, "Request exceeds 1 MiB"))
                continue
            try:
                request = json.loads(line.decode("utf-8"), parse_constant=_reject,
                                     parse_float=_float, object_pairs_hook=_object)
                # Reject isolated UTF-16 surrogate escapes, including in IDs.
                _json(request).encode("utf-8")
            except (ValueError, RecursionError):
                server.send(_rpc_error(None, -32700, "Parse error"))
                continue
            server.handle(request)


def main(argv=None):
    import argparse
    parser = argparse.ArgumentParser(description=__doc__, allow_abbrev=False)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--report", action="store_true", help="Enable one session initialized via physics_report_plan.")
    mode.add_argument("--report-contract", help="Enable one session with a local, preconfigured research contract.")
    args = parser.parse_args(argv)
    options = {}
    if args.report or args.report_contract:
        from physics_core import read_model_document
        from .reporting import ReportSession
        try:
            settings = read_model_document(args.report_contract) if args.report_contract else {}
            session = ReportSession(**settings)
        except (OSError, ValueError, TypeError, KeyError, RecursionError) as exc:
            parser.error(f"Cannot load the research contract. {exc}")
        if args.report_contract and not session.planned:
            parser.error("A preconfigured report contract needs a model.")
        options.update(catalog=session.tools_catalog, invoke=session.invoke)
    channel = sys.stdout.buffer
    sys.stdout = sys.stderr
    if sys.platform == "win32":
        # On Windows an initial NumPy DLL load in the worker can wait for
        # the CRT stdin lock held by the main thread's blocking pipe read.
        # Resolve it before the first read. Lightweight installs stay valid.
        try:
            import numpy
        except ImportError:
            pass
    try:
        serve(sys.stdin.buffer, channel, **options)
    except BrokenPipeError:
        pass


if __name__ == "__main__":
    main()
