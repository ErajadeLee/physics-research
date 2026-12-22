# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""An opt-in UVBuilder reference interface, loaded only by an explicit caller."""

from __future__ import annotations

import json
from pathlib import Path
import subprocess


def interface_description():
    return {"name": "UVBuilder", "optional": True, "in_main_flow": False,
            "operations": ["dimension", "tensor_product"],
            "transport": "explicit subprocess with exact integer/rational JSON",
            "required_by_default": False}


class UVBuilderAdapter:
    def __init__(self, source_directory, executable):
        self.source_directory = Path(source_directory).resolve()
        self.executable = str(executable)

    def calculate(self, operation, family, rank, labels, right=None, timeout=30):
        from ..lie import LieGroup
        algebra = LieGroup(family, rank)
        labels = list(algebra._labels(labels))
        right = list(algebra._labels(right)) if right is not None else None
        if operation not in {"dimension", "tensor_product"}:
            raise ValueError("Unsupported optional UVBuilder operation.")
        source = json.dumps(str(self.source_directory / "LieAlgebraCore.m").replace("\\", "/"))
        group = "{" + json.dumps(algebra.family) + "," + str(rank) + "}"
        left = "{" + ",".join(map(str, labels)) + "}"
        code = "Get[" + source + "];"
        if operation == "dimension":
            expression = "UVBuilder`LieAlgebraCore`LieWeylDimension[" + left + "," + group + "]"
        else:
            if right is None:
                raise ValueError("tensor_product needs right Dynkin labels.")
            source = json.dumps(str(self.source_directory / "Representations.m").replace("\\", "/"))
            code += "Get[" + source + "];"
            second = "{" + ",".join(map(str, right)) + "}"
            expression = "(UVBuilder`Representations`LieTensorProduct[" + left + "," + second + "," + group + "]/.Rule->List)"
        code += 'Print["UVB_JSON:"<>ExportString[' + expression + ',"RawJSON","Compact"->True]];Quit[];'
        process = subprocess.run([self.executable, "-noinit", "-noprompt", "-run", code],
                                 capture_output=True, text=True, timeout=timeout)
        if process.returncode:
            raise OSError(f"Optional UVBuilder process exited with {process.returncode}.")
        for line in process.stdout.splitlines():
            text = json.loads(line) if line.strip().startswith('"') else line
            if text.startswith("UVB_JSON:"):
                return json.loads(text[len("UVB_JSON:"):])
        raise OSError("The optional UVBuilder process returned no result.")
