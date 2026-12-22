# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Build and call the portable C99 group kernel, preserving exact Python results."""

from __future__ import annotations

import ctypes
import hashlib
import math
import os
from pathlib import Path
import platform
import shutil
import subprocess
import threading
import uuid


_library = None
_reason = None
_lock = threading.Lock()
_mode = "auto"
_stats = {"root_calls": 0, "dimension_u64": 0, "dimension_bigint": 0, "python_fallbacks": 0}
_directory = Path(__file__).resolve().parent


def configure(mode="auto"):
    """Choose auto/native/python explicitly for reproducible calculations."""
    global _mode, _reason
    if mode not in {"auto", "native", "python"}:
        raise ValueError("backend must be auto, native, or python.")
    _mode = mode
    if mode == "native" and _library is None:
        _reason = None


def _build():
    source = _directory / "native" / "group_core.c"
    header = source.with_suffix(".h")
    digest = hashlib.sha256(source.read_bytes() + header.read_bytes()
                            + platform.platform().encode()).hexdigest()[:16]
    suffix = ".dll" if os.name == "nt" else ".dylib" if platform.system() == "Darwin" else ".so"
    build = _directory / "_build"
    build.mkdir(exist_ok=True)
    target = build / ("group_core_" + digest + suffix)
    if target.is_file():
        return target
    compiler = (os.environ.get("PHYSICS_CORE_CC") or os.environ.get("MODEL_ANALYSIS_CC")
                or shutil.which("gcc") or shutil.which("clang"))
    if not compiler:
        raise OSError("A C99 compiler is required to build the native group kernel.")
    temporary = build / ("group_core_" + uuid.uuid4().hex + suffix)
    link_flag = "-dynamiclib" if platform.system() == "Darwin" else "-shared"
    flags = ["-O2", "-std=c99", "-Wall", "-Wextra", "-Werror", link_flag]
    if os.name != "nt":
        flags.append("-fPIC")
    command = [compiler, *flags, str(source), "-o", str(temporary)]
    try:
        completed = subprocess.run(command, capture_output=True, text=True, timeout=60)
        if completed.returncode:
            raise OSError("Native compilation failed. " + completed.stderr.strip())
        try:
            os.replace(temporary, target)
        except PermissionError:
            if not target.is_file():
                raise
        return target
    finally:
        temporary.unlink(missing_ok=True)


def _load():
    global _library, _reason
    if _mode == "python":
        return None
    with _lock:
        if _library is not None:
            return _library
        if _reason is None:
            try:
                library = ctypes.CDLL(str(_build()))
                integer = ctypes.POINTER(ctypes.c_int)
                wide = ctypes.POINTER(ctypes.c_int64)
                library.ma_root_system.argtypes = [ctypes.c_int, integer, ctypes.c_int, integer, integer]
                library.ma_root_system.restype = ctypes.c_int
                signature = [ctypes.c_int, ctypes.c_int, integer, integer, wide]
                library.ma_dimension_u64.argtypes = signature + [ctypes.POINTER(ctypes.c_uint64)]
                library.ma_dimension_u64.restype = ctypes.c_int
                library.ma_weyl_factors.argtypes = signature + [wide, wide]
                library.ma_weyl_factors.restype = ctypes.c_int
                _library = library
            except (OSError, subprocess.SubprocessError) as error:
                _reason = str(error)
        if _library is None and _mode == "native":
            raise OSError(_reason or "The native backend is unavailable.")
        return _library


def backend_status(load=False):
    if load:
        _load()
    return {"mode": _mode, "native_loaded": _library is not None,
            "diagnostic": _reason, "statistics": dict(_stats)}


def root_system(cartan, capacity=None):
    library = _load()
    if library is None:
        _stats["python_fallbacks"] += 1
        return None
    rank = len(cartan)
    if not rank or any(len(row) != rank for row in cartan):
        raise ValueError("The Cartan matrix must be square.")
    flattened = tuple(value for row in cartan for value in row)
    if any(type(value) is not int or not -(2**31) <= value < 2**31 for value in flattened):
        raise ValueError("Native Cartan entries must be signed 32-bit integers.")
    if any(cartan[i][i] != 2 for i in range(rank)) or any(
        cartan[i][j] > 0 or (cartan[i][j] == 0) != (cartan[j][i] == 0)
        for i in range(rank) for j in range(rank) if i != j
    ):
        raise ValueError("A Cartan matrix needs diagonal 2, nonpositive off-diagonal entries and symmetric zero positions.")
    matrix = (ctypes.c_int * len(flattened))(*flattened)
    exact_capacity = capacity is not None
    if exact_capacity and (type(capacity) is not int or capacity < 2 * rank):
        raise ValueError("The root buffer needs room for both signs of every simple root.")
    capacity = capacity if exact_capacity else max(64, 2 * rank)
    while capacity * rank <= 16_000_000:
        values = (ctypes.c_int * (capacity * rank))()
        count = ctypes.c_int()
        status = library.ma_root_system(rank, matrix, capacity, values, ctypes.byref(count))
        if status == 3:
            if exact_capacity:
                raise ArithmeticError("Root closure exceeded the declared finite root count.")
            capacity *= 2
            continue
        if status:
            raise ArithmeticError(f"Native root closure failed with status {status}.")
        _stats["root_calls"] += 1
        return [tuple(values[i * rank:(i + 1) * rank]) for i in range(count.value)]
    raise MemoryError("The native root buffer budget was exhausted.")


def weyl_dimension(labels, roots, d_scaled):
    rank, count = len(labels), len(roots)
    if not rank or not count or len(d_scaled) != rank or any(len(root) != rank for root in roots):
        raise ValueError("Weyl arrays must have matching nonzero rank and root count.")
    if any(type(label) is not int or label < 0 for label in labels):
        raise ValueError("Dynkin labels must be nonnegative integers.")
    if any(type(value) is not int or not 0 < value < 2**31 for value in d_scaled):
        raise ValueError("Root-length scales must be positive signed 32-bit integers.")
    if any(type(value) is not int or not 0 <= value < 2**31 for root in roots for value in root) or any(not any(root) for root in roots):
        raise ValueError("Positive-root coordinates must be nonnegative signed 32-bit integers, with no zero root.")
    library = _load()
    if library is None or any(not 0 <= label < 2**63 for label in labels):
        _stats["python_fallbacks"] += 1
        return None
    root_values = (ctypes.c_int * (rank * count))(*(value for row in roots for value in row))
    lengths = (ctypes.c_int * rank)(*d_scaled)
    highest = (ctypes.c_int64 * rank)(*labels)
    result = ctypes.c_uint64()
    status = library.ma_dimension_u64(rank, count, root_values, lengths, highest, ctypes.byref(result))
    if status == 0:
        _stats["dimension_u64"] += 1
        return int(result.value)
    if status != 2:
        raise ArithmeticError(f"Native dimension failed with status {status}.")
    numerators = (ctypes.c_int64 * count)()
    denominators = (ctypes.c_int64 * count)()
    status = library.ma_weyl_factors(rank, count, root_values, lengths, highest, numerators, denominators)
    if status == 2:
        _stats["python_fallbacks"] += 1
        return None
    if status:
        raise ArithmeticError(f"Native Weyl factors failed with status {status}.")
    numerator, denominator = math.prod(numerators), math.prod(denominators)
    answer, remainder = divmod(numerator, denominator)
    if remainder or answer <= 0:
        raise ArithmeticError("The exact Weyl product was not a positive integer.")
    _stats["dimension_bigint"] += 1
    return answer
