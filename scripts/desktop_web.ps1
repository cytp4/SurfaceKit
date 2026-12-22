param(
    [string]$Python,
    [string]$ConfigPath,
    [switch]$Configure,
    [switch]$Stop,
    [switch]$CheckOnly
)
$ErrorActionPreference = 'Stop'
$desktopRepo = (Resolve-Path -LiteralPath (Join-Path $PSScriptRoot '..')).Path
if (-not $ConfigPath) {
    $ConfigPath = Join-Path ([Environment]::GetFolderPath('LocalApplicationData')) 'SurfaceKit\web-python.txt'
}

try {
    # Explicit paths and the per-user setting support environments outside the
    # synchronized checkout. Never install packages during a normal click.
    $desktopCandidates = @()
    if ($Python) { $desktopCandidates += $Python }
    elseif ($env:SURFACEKIT_PYTHON) { $desktopCandidates += $env:SURFACEKIT_PYTHON }
    elseif (Test-Path -LiteralPath $ConfigPath -PathType Leaf) {
        $desktopCandidates += (Get-Content -LiteralPath $ConfigPath -Raw -Encoding UTF8).Trim()
    } else {
        $desktopCandidates += Join-Path $desktopRepo '.venv\Scripts\python.exe'
        $desktopPy = Get-Command py.exe -ErrorAction SilentlyContinue
        if ($desktopPy) {
            # A stale Windows launcher can exist without a registered Python.
            # Its stderr must not abort discovery of the usable local venv.
            try {
                $desktopDiscovered = & $desktopPy.Source -3 -B -c 'import sys; print(sys.executable)' 2>$null
                if ($LASTEXITCODE -eq 0) { $desktopCandidates += $desktopDiscovered }
            } catch {}
        }
        $desktopCommand = Get-Command python.exe -ErrorAction SilentlyContinue
        if ($desktopCommand) { $desktopCandidates += $desktopCommand.Source }
    }
    $desktopPython = $null
    $desktopProbe = "import sys,importlib.util; modules=('fastapi','uvicorn','httpx','asyncssh','keyring','pydantic','ase','pymatgen','numpy','scipy','matplotlib'); sys.exit(0 if sys.version_info >= (3,11) and all(importlib.util.find_spec(m) for m in modules) else 1)"
    foreach ($desktopCandidate in $desktopCandidates) {
        $desktopCandidate = [Environment]::ExpandEnvironmentVariables($desktopCandidate.Trim('"'))
        if (-not (Test-Path -LiteralPath $desktopCandidate -PathType Leaf)) { continue }
        $desktopCandidate = (Resolve-Path -LiteralPath $desktopCandidate).Path
        # Probe with console Python even when the configured executable is pythonw.
        if ([IO.Path]::GetFileName($desktopCandidate) -ieq 'pythonw.exe') {
            $desktopCandidate = Join-Path (Split-Path -Parent $desktopCandidate) 'python.exe'
        }
        if (-not (Test-Path -LiteralPath $desktopCandidate -PathType Leaf)) { continue }
        try {
            & $desktopCandidate -B -c $desktopProbe 2>$null
            if ($LASTEXITCODE -eq 0) { $desktopPython = $desktopCandidate; break }
        } catch {}
    }
    if (-not $desktopPython) {
        throw 'No Python 3.11+ environment with SurfaceKit web dependencies was found. See README_WEB.md. Configure an existing environment with: powershell -File scripts\desktop_web.ps1 -Configure -Python <path-to-python.exe>'
    }
    $desktopPythonw = Join-Path (Split-Path -Parent $desktopPython) 'pythonw.exe'
    if (-not (Test-Path -LiteralPath $desktopPythonw -PathType Leaf)) {
        throw "Windowless Python is missing: $desktopPythonw"
    }
    if ($CheckOnly) { Write-Output $desktopPython; exit 0 }
    if ($Configure) {
        $desktopConfigDir = Split-Path -Parent $ConfigPath
        New-Item -ItemType Directory -Path $desktopConfigDir -Force | Out-Null
        Set-Content -LiteralPath $ConfigPath -Value $desktopPython -Encoding UTF8
        & (Join-Path $PSScriptRoot 'create_desktop_shortcut.ps1')
        Write-Host "[OK] SurfaceKit Python: $desktopPython"
        exit 0
    }
    $desktopArguments = @('-B', ('"' + (Join-Path $PSScriptRoot 'launch_web.pyw') + '"'))
    if ($Stop) { $desktopArguments += '--stop' }
    Start-Process -FilePath $desktopPythonw -ArgumentList $desktopArguments -WorkingDirectory $desktopRepo -WindowStyle Hidden
} catch {
    if ($CheckOnly -or $Configure) { throw }
    Add-Type -AssemblyName System.Windows.Forms
    [System.Windows.Forms.MessageBox]::Show($_.Exception.Message, 'SurfaceKit Web', 'OK', 'Error') | Out-Null
    exit 1
}
