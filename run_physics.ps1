# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

# Delegate to the same launcher in both the checkout and the extracted skill.
$ErrorActionPreference = 'Stop'
$entry = Join-Path $PSScriptRoot 'skills\physics-research\scripts\physics.ps1'
if (-not (Test-Path -LiteralPath $entry -PathType Leaf)) {
    $entry = Join-Path $PSScriptRoot '..\physics.ps1'
}
if ($MyInvocation.ExpectingInput) {
    $input | & $entry @args
} else {
    & $entry @args
}
exit $LASTEXITCODE
