param(
    [string]$CompilerBin,
    [ValidateSet('astral','caster','sister','caster-dist')]
    [string[]]$Targets = @('astral','caster','sister','caster-dist'),
    [string]$Python = 'python'
)
$ErrorActionPreference = 'Stop'
$arguments = @('-B', (Join-Path $PSScriptRoot 'build.py'))
if ($CompilerBin) { $arguments += @('--compiler-bin', $CompilerBin) }
& $Python @arguments @Targets
if ($LASTEXITCODE -ne 0) { throw "ASTER-PS build failed with exit code $LASTEXITCODE" }
