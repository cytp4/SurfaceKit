param(
    [string]$VersionDate = (Get-Date -Format "yyyyMMdd"),
    [string]$ReleaseVersion,
    [switch]$NoVersionBump
)

$ErrorActionPreference = "Stop"
$repo = Resolve-Path (Join-Path $PSScriptRoot "..")
$dist = Join-Path $repo "dist"
$releaseDir = Join-Path $repo "releases"

function Write-Utf8NoBom([string]$Path, [string]$Content) {
    $encoding = New-Object System.Text.UTF8Encoding($false)
    [System.IO.File]::WriteAllText($Path, $Content, $encoding)
}

function Read-Utf8([string]$Path) {
    return [System.IO.File]::ReadAllText($Path, [System.Text.Encoding]::UTF8)
}

function Read-ProjectVersion {
    $pyproject = Read-Utf8 (Join-Path $repo "pyproject.toml")
    $match = [regex]::Match($pyproject, '(?m)^version\s*=\s*"(\d+\.\d+\.\d+)"\s*$')
    if (-not $match.Success) {
        throw "Could not read a three-part version from pyproject.toml."
    }
    return $match.Groups[1].Value
}

function Set-ReleaseVersion([string]$Version) {
    if ($Version -notmatch '^\d+\.\d+\.\d+$') {
        throw "ReleaseVersion must use MAJOR.MINOR.PATCH, for example 0.1.2."
    }

    $pyprojectPath = Join-Path $repo "pyproject.toml"
    $pyproject = Read-Utf8 $pyprojectPath
    $pyproject = [regex]::Replace($pyproject, '(?m)^version\s*=\s*"\d+\.\d+\.\d+"\s*$', "version = `"$Version`"")
    Write-Utf8NoBom $pyprojectPath $pyproject

    $versionModulePath = Join-Path $repo "surface_workflow/version.py"
    $versionModule = Read-Utf8 $versionModulePath
    $versionModule = [regex]::Replace($versionModule, '(?m)^__version__\s*=\s*"\d+\.\d+\.\d+"\s*$', "__version__ = `"$Version`"")
    Write-Utf8NoBom $versionModulePath $versionModule
    Write-Utf8NoBom (Join-Path $repo "VERSION") ($Version + [Environment]::NewLine)

    $displayFiles = @(
        "HANDOFF.md",
        "README_DEPLOY_LINUX.md",
        "README_BINARY_LINUX.md",
        "docs/simatkit_v0.1_user_manual_zh.tex",
        "docs/CODEX_CONTEXT.md"
    )
    $archiveName = "surfacekit-linux-deploy-$VersionDate-simatkit-v$Version.zip"
    foreach ($relativePath in $displayFiles) {
        $path = Join-Path $repo $relativePath
        $content = Read-Utf8 $path
        $content = [regex]::Replace($content, 'SiMatKit v\d+\.\d+(?:\.\d+)?', "SiMatKit v$Version")
        $content = [regex]::Replace(
            $content,
            'surfacekit-linux-deploy-\d{8}-simatkit-v\d+\.\d+(?:\.\d+)?(?:-r\d+)?\.zip',
            $archiveName
        )
        Write-Utf8NoBom $path $content
    }
}

$currentVersion = Read-ProjectVersion
if ($NoVersionBump) {
    if ($ReleaseVersion) {
        throw "Use either -NoVersionBump or -ReleaseVersion, not both."
    }
    $packageVersion = $currentVersion
} elseif ($ReleaseVersion) {
    $packageVersion = $ReleaseVersion
} else {
    $parts = $currentVersion.Split('.')
    $packageVersion = "{0}.{1}.{2}" -f $parts[0], $parts[1], ([int]$parts[2] + 1)
}

if (-not $NoVersionBump) {
    Set-ReleaseVersion $packageVersion
}
Write-Host "[INFO] Packaging SiMatKit v$packageVersion (previous project version: v$currentVersion)."

$stageRoot = Join-Path $dist ("surfacekit-linux-stage-" + [System.Guid]::NewGuid().ToString("N"))
$stage = Join-Path $stageRoot "surfacekit"
$zipName = "surfacekit-linux-deploy-$VersionDate-simatkit-v$packageVersion.zip"
$zipPath = Join-Path $releaseDir $zipName
$checksumPath = $zipPath + ".sha256"

# Publish from a fixed allowlist and exclude private data even when it has
# been copied underneath an allowlisted directory.
$privateDeployParts = '(^|/)(__pycache__|\.pytest_cache|\.venv|\.swf|\.surfacekit-web|\.surfacekit-credentials|credentials|\.ssh|\.aws|\.git|node_modules|analysis|generated|generated_clusters|generated_surface_slabs|inputs|runs|backup)(/|$)'
$privateDeployNames = '^(?:\.env(?:\..*)?|\.pmgrc\.ya?ml|mp[-_]api[-_]key(?:\..*)?|credentials(?:\..*)?|POTCAR|.+\.sqlite3?-(?:wal|shm))$'
$mpLiteralPattern = '(?im)\b(?:mp_api_key|materials_project_api_key|mapi_key|pmg_mapi_key|api_key|apikey)["'']?\s*[:=]\s*["''][A-Za-z0-9_-]{16,}["'']|\bMPRester\s*\(\s*["''][A-Za-z0-9_-]{16,}["'']'

try {
New-Item -ItemType Directory -Path $stage | Out-Null
New-Item -ItemType Directory -Path $dist -Force | Out-Null
New-Item -ItemType Directory -Path $releaseDir -Force | Out-Null

$items = Get-Content (Join-Path $repo "MANIFEST_DEPLOY.txt") | Where-Object {
    $_.Trim() -and -not $_.Trim().StartsWith("#")
}

foreach ($item in $items) {
    $rel = $item.Trim().TrimEnd("/")
    $src = Join-Path $repo $rel
    if (-not (Test-Path $src)) {
        Write-Host "[WARN] Missing manifest item: $rel"
        continue
    }
    $dst = Join-Path $stage $rel
    if ((Get-Item $src).PSIsContainer) {
        New-Item -ItemType Directory -Path $dst -Force | Out-Null
        Copy-Item -LiteralPath $src -Destination (Split-Path $dst -Parent) -Recurse -Force
    } else {
        New-Item -ItemType Directory -Path (Split-Path $dst -Parent) -Force | Out-Null
        Copy-Item -LiteralPath $src -Destination $dst -Force
    }
}

Get-ChildItem -Path $stage -Recurse -File -Force | Where-Object {
    $_.Name -like "*.pyc" -or $_.Name -like "*.pyo"
} | ForEach-Object {
    $_.IsReadOnly = $false
    Remove-Item -LiteralPath $_.FullName -Force -ErrorAction SilentlyContinue
}

Get-ChildItem -Path $stage -Recurse -Directory -Force | Where-Object {
    $_.Name -eq "__pycache__" -or $_.Name -eq ".pytest_cache"
} | Sort-Object FullName -Descending | ForEach-Object {
    Remove-Item -LiteralPath $_.FullName -Recurse -Force -ErrorAction SilentlyContinue
}

$publishFiles = @(Get-ChildItem -Path $stage -Recurse -File -Force | Where-Object {
    $relative = $_.FullName.Substring($stageRoot.Length + 1).Replace("\", "/")
    $relative -notmatch $privateDeployParts -and $_.Name -notmatch $privateDeployNames -and
    $_.Extension -notin @('.pyc', '.pyo', '.aux', '.log', '.out', '.toc', '.db', '.sqlite', '.sqlite3', '.pem', '.key', '.pfx', '.lnk')
})
foreach ($file in $publishFiles) {
    if ($file.Extension -in @('.py', '.pyw', '.js', '.mjs', '.ts', '.tsx', '.toml', '.json', '.yaml', '.yml', '.ps1', '.sh', '.md', '.txt', '.html')) {
        if ([regex]::IsMatch((Read-Utf8 $file.FullName), $mpLiteralPattern)) {
            $relative = $file.FullName.Substring($stageRoot.Length + 1).Replace("\", "/")
            throw "Possible hardcoded API credential in $relative. Remove it before packaging."
        }
    }
}

if (Test-Path $zipPath) {
    Remove-Item -LiteralPath $zipPath -Force
}
if (Test-Path $checksumPath) {
    Remove-Item -LiteralPath $checksumPath -Force
}
Add-Type -AssemblyName System.IO.Compression
Add-Type -AssemblyName System.IO.Compression.FileSystem
$zip = [System.IO.Compression.ZipFile]::Open($zipPath, [System.IO.Compression.ZipArchiveMode]::Create)
try {
    $publishFiles | ForEach-Object {
        $rel = $_.FullName.Substring($stageRoot.Length + 1).Replace("\", "/")
        [System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($zip, $_.FullName, $rel) | Out-Null
    }
}
finally {
    $zip.Dispose()
}
}
finally {
    if (Test-Path -LiteralPath $stageRoot) {
        Remove-Item -LiteralPath $stageRoot -Recurse -Force -ErrorAction SilentlyContinue
    }
}
$hash = (Get-FileHash -LiteralPath $zipPath -Algorithm SHA256).Hash.ToLowerInvariant()
Write-Utf8NoBom $checksumPath ("$hash  $zipName" + [Environment]::NewLine)
Write-Host "[OK] Wrote $zipPath"
Write-Host "[OK] Wrote $checksumPath"
