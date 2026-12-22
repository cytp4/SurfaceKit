param([string]$OutputPath = (Join-Path $PSScriptRoot '..\docs\web_workbench\surfacekit.ico'))
$ErrorActionPreference = 'Stop'
Add-Type -AssemblyName System.Drawing
$iconBitmap = New-Object System.Drawing.Bitmap 64,64
$iconGraphics = [System.Drawing.Graphics]::FromImage($iconBitmap)
$iconGraphics.SmoothingMode = [System.Drawing.Drawing2D.SmoothingMode]::AntiAlias
$iconGraphics.Clear([System.Drawing.Color]::Transparent)
$iconShape = New-Object System.Drawing.Drawing2D.GraphicsPath
$iconShape.AddArc(2,2,20,20,180,90)
$iconShape.AddArc(42,2,20,20,270,90)
$iconShape.AddArc(42,42,20,20,0,90)
$iconShape.AddArc(2,42,20,20,90,90)
$iconShape.CloseFigure()
$iconBrush = New-Object System.Drawing.SolidBrush ([System.Drawing.Color]::FromArgb(21,109,99))
$iconGraphics.FillPath($iconBrush,$iconShape)
$iconFont = New-Object System.Drawing.Font 'Segoe UI',36,([System.Drawing.FontStyle]::Bold),([System.Drawing.GraphicsUnit]::Pixel)
$iconFormat = New-Object System.Drawing.StringFormat
$iconFormat.Alignment = [System.Drawing.StringAlignment]::Center
$iconFormat.LineAlignment = [System.Drawing.StringAlignment]::Center
$iconGraphics.DrawString('S',$iconFont,[System.Drawing.Brushes]::White,(New-Object System.Drawing.RectangleF 0,0,64,64),$iconFormat)
$iconHandle = $iconBitmap.GetHicon()
$icon = [System.Drawing.Icon]::FromHandle($iconHandle)
$iconStream = [System.IO.File]::Create([System.IO.Path]::GetFullPath($OutputPath))
try { $icon.Save($iconStream) } finally {
    $iconStream.Dispose();$icon.Dispose();$iconFont.Dispose();$iconFormat.Dispose()
    $iconBrush.Dispose();$iconShape.Dispose();$iconGraphics.Dispose();$iconBitmap.Dispose()
}
Write-Host "[OK] Created $OutputPath"
