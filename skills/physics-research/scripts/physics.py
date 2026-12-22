# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Offline Codex entry points for a source checkout or a packaged skill."""
import json
import os
import re
from pathlib import Path
import sys


SCRIPT = Path(__file__).resolve()
VENDOR = SCRIPT.parent / "vendor"
PACKAGES = ("physics_core", "model_analysis", "quantum_analysis", "physics_rge", "physics_dispatch")


def suite_root():
    # A packaged skill carries its own source. A development checkout uses live modules.
    embedded = SCRIPT.parent / "suite"
    if embedded.is_dir():
        root = embedded
    elif len(SCRIPT.parents) >= 4 and SCRIPT.parents[2].name == "skills":
        root = SCRIPT.parents[3]
    else:
        raise ValueError("Missing bundled suite. Extract the full physics-research archive.")
    if not all((root / name / "__init__.py").is_file() for name in PACKAGES):
        raise ValueError("The Physics Suite files are incomplete. Extract the full skill archive.")
    return root


def doctor(root):
    from importlib import import_module
    from physics_dispatch import invoke
    from physics_dispatch.reporting import ReportSession

    from physics_dispatch.release import environment
    from physics_core import finite_group_catalog

    bounds = {"numpy": ((1, 24), (3, 0)), "sympy": ((1, 13), (1, 15)), "mpmath": ((1, 3), (1, 4))}
    versions, missing, incompatible, sources = {}, [], [], {}
    for name in (*PACKAGES, "numpy", "sympy", "mpmath"):
        try:
            module = import_module(name)
            versions[name] = module.__version__
            if name in bounds:
                bundled = Path(module.__file__).resolve().is_relative_to(VENDOR)
                sources[name] = "bundled" if bundled else "host"
                low, high = bounds[name]
                match = re.match(r"(\d+)\.(\d+)", versions[name])
                expected = root == SCRIPT.parent / "suite" and name in ("sympy", "mpmath")
                if expected != bundled or not match or not low <= tuple(map(int, match.groups())) < high:
                    incompatible.append(name)
        except (ImportError, OSError):
            missing.append(name)
    catalog = invoke("physics_catalog", {})
    tools = [spec["name"] for spec in ReportSession().tools_catalog()]
    source = "environment" if os.environ.get("PHYSICS_FINITE_GROUPS") else "bundled"
    error = None
    try:
        count = len(finite_group_catalog())
        finite = "verified"
    except ValueError as exc:
        count, finite, error = 0, "invalid", str(exc)
    status = "needs_dependencies" if missing or incompatible else "invalid_catalog" if finite == "invalid" else "ready"
    print(json.dumps(dict(status=status, environment=environment(), finite_catalog=finite,
                          finite_catalog_source=source, finite_group_count=count, finite_catalog_error=error,
                          dependency_sources=sources, incompatible=incompatible,
                          python=sys.version.split()[0], suite=str(root), versions=versions,
                          missing=missing, tasks=len(catalog["tasks"]), examples=len(catalog["examples"]),
                          report_tools=tools), ensure_ascii=False, indent=2))
    return 0 if status == "ready" else 1


def main(args):
    if sys.version_info < (3, 10):
        raise ValueError("Physics Research needs Python 3.10 or later.")
    root = suite_root()
    if root == SCRIPT.parent / "suite":
        for name in ("sympy", "mpmath"):
            if not (VENDOR / name / "__init__.py").is_file():
                raise ValueError(f"Missing bundled {name}. Extract the complete skill ZIP into a new folder.")
        sys.path.insert(0, str(VENDOR))
    sys.path.insert(0, str(root))
    if args == ["doctor"]:
        return doctor(root)
    if args == ["mcp-config"]:
        # Print a project-local TOML snippet without touching Codex settings.
        print("[mcp_servers.physics]")
        print("command = " + json.dumps(sys.executable, ensure_ascii=False))
        print("args = " + json.dumps(["-I", "-B", "-X", "utf8", str(SCRIPT), "mcp", "--report"],
                                     ensure_ascii=False))
        print("startup_timeout_sec = 30")
        print("tool_timeout_sec = 600")
        return 0
    if args[:1] == ["mcp"]:
        from physics_dispatch.mcp_server import main as serve
        return serve(args[1:])
    from physics_dispatch.__main__ import main as dispatch
    return dispatch(args)


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv[1:]))
    except (ImportError, OSError, ValueError) as exc:
        print(json.dumps({"status": "error", "message": str(exc)}, ensure_ascii=False), file=sys.stderr)
        sys.exit(2)
