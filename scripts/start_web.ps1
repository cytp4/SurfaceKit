param([int]$Port = 8765, [switch]$NoBrowser)
$ErrorActionPreference = 'Stop'
$webRepo = Split-Path $PSScriptRoot -Parent
$webPython = & (Join-Path $PSScriptRoot 'desktop_web.ps1') -CheckOnly
Push-Location -LiteralPath $webRepo
try {
    $webArgs = @('-B','-m','surface_workflow.web','--port',"$Port")
    if ($NoBrowser) { $webArgs += '--no-browser' }
    & $webPython @webArgs
} finally { Pop-Location }
