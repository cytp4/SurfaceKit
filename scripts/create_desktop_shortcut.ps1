param([string]$Destination)
$ErrorActionPreference = 'Stop'
$shortcutRepo = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..')).Path
if (-not $Destination) { $Destination = [Environment]::GetFolderPath('Desktop') }
if (-not $Destination -or -not (Test-Path -LiteralPath $Destination -PathType Container)) {
    throw 'Desktop directory not found. Pass -Destination with an existing folder.'
}
$shortcutDir = (Resolve-Path -LiteralPath $Destination).Path
$shortcutTarget = Join-Path $env:WINDIR 'System32\wscript.exe'
$shortcutArguments = '"' + (Join-Path $shortcutRepo 'Open_SurfaceKit_Web.vbs') + '"'
$shortcutShell = New-Object -ComObject WScript.Shell
$shortcutPath = Join-Path $shortcutDir 'SurfaceKit Web.lnk'
$shortcutIndex = 2
while (Test-Path -LiteralPath $shortcutPath) {
    $existing = $shortcutShell.CreateShortcut($shortcutPath)
    if ($existing.TargetPath -eq $shortcutTarget -and $existing.Arguments -eq $shortcutArguments) { break }
    $shortcutPath = Join-Path $shortcutDir ("SurfaceKit Web ($shortcutIndex).lnk")
    $shortcutIndex++
}
$shortcut = $shortcutShell.CreateShortcut($shortcutPath)
$shortcut.TargetPath = $shortcutTarget
$shortcut.Arguments = $shortcutArguments
$shortcut.WorkingDirectory = $shortcutRepo
$shortcut.Description = 'Open the SurfaceKit scientific web workbench'
$shortcut.WindowStyle = 7
$shortcutIcon = Join-Path $shortcutRepo 'docs\web_workbench\surfacekit.ico'
if (Test-Path -LiteralPath $shortcutIcon) { $shortcut.IconLocation = "$shortcutIcon,0" }
$shortcut.Save()
Write-Host "[OK] Created $shortcutPath"
