# Prefer the selected environment. Leave paths relative to the caller's workspace.
$ErrorActionPreference = 'Stop'
$entry = Join-Path $PSScriptRoot 'physics.py'
$bundled = Join-Path $HOME '.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe'
$prefix = @()
if ($env:PHYSICS_PYTHON) { $exe = $env:PHYSICS_PYTHON }
elseif (Get-Command python -CommandType Application -ErrorAction SilentlyContinue) {
    $exe = (Get-Command python -CommandType Application | Select-Object -First 1).Source
} elseif (Test-Path -LiteralPath $bundled -PathType Leaf) { $exe = $bundled }
else {
    $exe = (Get-Command py -CommandType Application -ErrorAction Stop).Source
    $prefix = @('-3')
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
