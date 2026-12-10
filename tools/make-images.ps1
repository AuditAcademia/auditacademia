# Regenerates the touch icon (Windows). The share cards are drawn by tools/make-share-images.mjs.
#   powershell -ExecutionPolicy Bypass -File tools\make-images.ps1
Add-Type -AssemblyName System.Drawing
$dir = Join-Path (Split-Path -Parent $PSScriptRoot) "src\static"
$ink = [System.Drawing.ColorTranslator]::FromHtml("#16150f")
$paper = [System.Drawing.ColorTranslator]::FromHtml("#fcfcfa")
$hl = [System.Drawing.ColorTranslator]::FromHtml("#ffe45c")
$muted = [System.Drawing.ColorTranslator]::FromHtml("#68655b")

$hlB = New-Object System.Drawing.SolidBrush $hl

# Touch icon, 180 x 180
$ico = New-Object System.Drawing.Bitmap 180, 180
$g = [System.Drawing.Graphics]::FromImage($ico)
$g.SmoothingMode = "AntiAlias"
$g.Clear($ink)
$g.FillRectangle($hlB, 28, 102, 124, 38)
$pen = New-Object System.Drawing.Pen $paper, 18
$pen.StartCap = "Round"; $pen.EndCap = "Round"; $pen.LineJoin = "Round"
$pts = [System.Drawing.Point[]]@((New-Object System.Drawing.Point 48, 88), (New-Object System.Drawing.Point 76, 116), (New-Object System.Drawing.Point 132, 48))
$g.DrawLines($pen, $pts)
$ico.Save((Join-Path $dir "apple-touch-icon.png"), [System.Drawing.Imaging.ImageFormat]::Png)
$g.Dispose(); $ico.Dispose()
"Wrote apple-touch-icon.png to $dir"
