#!/bin/sh
# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

# Keep the caller's working directory and reserve stdin for the actual request.
set -eu
case $0 in
    *\\*) scripts=$(dirname "$0") ;;  # Native Windows path passed to Git sh
    */*) scripts=${0%/*} ;;
    *) scripts=. ;;
esac
entry=$scripts/physics.py
required='Python 3.10+ with NumPy >=1.24,<3'
if [ -d "$scripts/suite" ]; then
    mode=skill
else
    mode=source
    required="$required, SymPy >=1.13,<1.15 and mpmath >=1.3,<1.4"
fi
probe="import sys
if sys.version_info < (3, 10):
    sys.exit(1)
def check(name, low, high):
    version = __import__(name).__version__
    if not low <= tuple(map(int, version.split('.')[:2])) < high:
        sys.exit(1)
check('numpy', (1, 24), (3, 0))
if sys.argv[1] == 'source':
    check('sympy', (1, 13), (1, 15))
    check('mpmath', (1, 3), (1, 4))"

try_python() {
    python=$1
    shift
    if "$python" -I -B -X utf8 -c "$probe" "$mode" </dev/null >/dev/null 2>&1; then
        exec "$python" -I -B -X utf8 "$entry" "$@"
    fi
}

if [ -n "${PHYSICS_PYTHON:-}" ]; then
    try_python "$PHYSICS_PYTHON" "$@"
    echo "Physics Research requires $required. Check PHYSICS_PYTHON or unset it to enable automatic selection." >&2
    exit 2
fi

try_codex() {
    if [ -n "${HOME:-}" ]; then
        runtime=$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/python
        try_python "$runtime/bin/python3" "$@"
        try_python "$runtime/bin/python" "$@"
    fi
}

# Only the standalone skill carries its own SymPy and mpmath.
if [ "$mode" = skill ]; then try_codex "$@"; fi
if [ -n "${VIRTUAL_ENV:-}" ]; then
    try_python "$VIRTUAL_ENV/bin/python" "$@"
fi
try_python python3 "$@"
try_python python "$@"
if [ "$mode" = source ]; then try_codex "$@"; fi
echo "Physics Research could not find $required. Set PHYSICS_PYTHON to a compatible Python executable." >&2
exit 2
