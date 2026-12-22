# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

# Keep the caller's working directory and reserve stdin for the actual request.
$ErrorActionPreference = 'Stop'
$PSNativeCommandUseErrorActionPreference = $false
$entry = Join-Path $PSScriptRoot 'physics.py'
$bundled = Join-Path $HOME '.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe'
$packaged = Test-Path -LiteralPath (Join-Path $PSScriptRoot 'suite') -PathType Container
$required = 'Python 3.10+ with NumPy >=1.24,<3'
if (-not $packaged) { $required += ', SymPy >=1.13,<1.15 and mpmath >=1.3,<1.4' }
$probe = @'
import sys
if sys.version_info < (3, 10):
    sys.exit(1)
def check(name, low, high):
    version = __import__(name).__version__
    if not low <= tuple(map(int, version.split('.')[:2])) < high:
        sys.exit(1)
check('numpy', (1, 24), (3, 0))
if sys.argv[1] == 'source':
    check('sympy', (1, 13), (1, 15))
    check('mpmath', (1, 3), (1, 4))
'@
$mode = if ($packaged) { 'skill' } else { 'source' }

function Test-PhysicsPython {
    param([string]$Executable, [string[]]$Options = @())
    # Avoid launching Microsoft Store aliases or an install-on-demand launcher.
    if (-not $Executable -or $Executable -match '[\\/]Microsoft[\\/]WindowsApps[\\/](python3?|py)\.exe$') {
        return $false
    }
    try {
        if ($Options) {
            if ($env:PYLAUNCHER_ALWAYS_INSTALL -or $env:PYLAUNCHER_ALLOW_INSTALL) { return $false }
            # The legacy py launcher writes its inventory heading to stderr.
            $ErrorActionPreference = 'Continue'
            if (-not (& $Executable -0p 2>$null | Where-Object { $_ -match '^\s*-(V:)?3\.' })) { return $false }
            $ErrorActionPreference = 'Stop'
        }
        $null | & $Executable @Options -I -B -X utf8 -c $probe $mode *> $null
        return $LASTEXITCODE -eq 0
    } catch {
        return $false
    }
}

$candidates = @()
if ($env:PHYSICS_PYTHON) {
    if ($env:PHYSICS_PYTHON -notmatch '[*?]') {
        $candidates += Get-Command $env:PHYSICS_PYTHON -CommandType Application -ErrorAction SilentlyContinue |
            Select-Object -First 1 -ExpandProperty Source
    }
} else {
    # Only the standalone skill carries its own SymPy and mpmath.
    if ($packaged) { $candidates += $bundled }
    if ($env:VIRTUAL_ENV) { $candidates += [IO.Path]::Combine($env:VIRTUAL_ENV, 'Scripts\python.exe') }
    foreach ($name in 'python.exe', 'py.exe') {
        $candidates += Get-Command $name -All -CommandType Application -ErrorAction SilentlyContinue |
            Select-Object -ExpandProperty Source
    }
    if (-not $packaged) { $candidates += $bundled }
}
$exe = $null
foreach ($candidate in $candidates | Select-Object -Unique) {
    if (-not $candidate -or -not (Test-Path -LiteralPath $candidate -PathType Leaf -ErrorAction SilentlyContinue)) { continue }
    $prefix = @()
    if ([IO.Path]::GetFileName($candidate) -eq 'py.exe') { $prefix = @('-3') }
    if (Test-PhysicsPython $candidate $prefix) {
        $exe = $candidate
        break
    }
}
if (-not $exe) {
    if ($env:PHYSICS_PYTHON) {
        [Console]::Error.WriteLine("Physics Research requires $required. Check PHYSICS_PYTHON or unset it to enable automatic selection.")
    } else {
        [Console]::Error.WriteLine("Physics Research could not find $required. Set PHYSICS_PYTHON to a compatible Python executable.")
    }
    exit 2
}
$prior = [Console]::OutputEncoding
try {
    [Console]::OutputEncoding = [System.Text.UTF8Encoding]::new($false)
    if ($MyInvocation.ExpectingInput) {
        $OutputEncoding = [Console]::OutputEncoding
        $input | & $exe @prefix -I -B -X utf8 $entry @args
    } else {
        & $exe @prefix -I -B -X utf8 $entry @args
    }
    $code = $LASTEXITCODE
} finally {
    [Console]::OutputEncoding = $prior
}
exit $code
