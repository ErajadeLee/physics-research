# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Distribution metadata for the five local physics modules."""
from hashlib import sha256
from importlib import import_module
from importlib.metadata import PackageNotFoundError, version
from pathlib import Path
import platform

VERSION = "1.1.0rc7"
MODULES = ("physics_core", "physics_dispatch", "model_analysis", "quantum_analysis", "physics_rge")
DEPENDENCIES = ("numpy", "sympy", "mpmath")


def code_digest():
    """Fingerprint code and input resources, independent of the install directory."""
    digest = sha256()
    for name in MODULES:
        root = Path(import_module(name).__file__).resolve().parent
        for path in sorted(root.rglob("*"), key=lambda p: p.relative_to(root).as_posix()):
            rel = path.relative_to(root)
            if "__pycache__" in rel.parts or "_build" in rel.parts:
                continue
            catalog = name == "physics_core" and rel.as_posix() == "data/BundledFiniteGroups.json"
            if not catalog and path.suffix not in {".py", ".c", ".h"} and not (
                    path.suffix == ".json" and (rel.parts[0] == "examples" or rel.as_posix() == "data/StandardModel.json")):
                continue
            data = path.read_bytes()
            if not catalog:
                data = data.replace(b"\r\n", b"\n")
            digest.update(f"{name}/{rel.as_posix()}\0".encode("utf8"))
            digest.update(sha256(data).digest())
    return digest.hexdigest()


def environment():
    """Capture portable version information without user names or machine paths."""
    dependencies = {}
    for name in DEPENDENCIES:
        try:
            dependencies[name] = version(name)
        except PackageNotFoundError:
            dependencies[name] = None
    return dict(distribution=VERSION, python=platform.python_version(),
                platform=platform.system(), machine=platform.machine(),
                modules={n: import_module(n).__version__ for n in MODULES},
                dependencies=dependencies, code_sha256=code_digest())
