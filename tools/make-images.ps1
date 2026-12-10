# Regenerates the share image and the touch icon. Run on Windows after changing the site name:
#   powershell -ExecutionPolicy Bypass -File tools\make-images.ps1 -Name "Audit Academia"
param([string]$Name = "Audit Academia", [string]$Line1 = "Every published result,", [string]$Line2 = "checked in public.")
Add-Type -AssemblyName System.Drawing
$dir = Join-Path (Split-Path -Parent $PSScriptRoot) "src\static"
$ink = [System.Drawing.ColorTranslator]::FromHtml("#16150f")
$paper = [System.Drawing.ColorTranslator]::FromHtml("#fcfcfa")
$hl = [System.Drawing.ColorTranslator]::FromHtml("#ffe45c")
$muted = [System.Drawing.ColorTranslator]::FromHtml("#68655b")

# Share image, 1200 x 630
$bmp = New-Object System.Drawing.Bitmap 1200, 630
$g = [System.Drawing.Graphics]::FromImage($bmp)
$g.SmoothingMode = "AntiAlias"; $g.TextRenderingHint = "AntiAliasGridFit"
$g.Clear($paper)
$inkB = New-Object System.Drawing.SolidBrush $ink; $hlB = New-Object System.Drawing.SolidBrush $hl; $mutedB = New-Object System.Drawing.SolidBrush $muted
$fmt = [System.Drawing.StringFormat]::GenericTypographic
$brand = New-Object System.Drawing.Font "Georgia", 30, ([System.Drawing.FontStyle]::Bold), ([System.Drawing.GraphicsUnit]::Pixel)
$head = New-Object System.Drawing.Font "Georgia", 84, ([System.Drawing.FontStyle]::Bold), ([System.Drawing.GraphicsUnit]::Pixel)
$sub = New-Object System.Drawing.Font "Segoe UI", 31, ([System.Drawing.FontStyle]::Regular), ([System.Drawing.GraphicsUnit]::Pixel)
$x = 84
$parts = $Name.Split(" ", 2)
$w0 = $g.MeasureString($parts[0] + " ", $brand, 2000, [System.Drawing.StringFormat]::GenericDefault).Width - 8
if ($parts.Length -gt 1) { $w1 = $g.MeasureString($parts[1], $brand, 2000, $fmt).Width; $g.FillRectangle($hlB, ($x + $w0 - 6), 88, ($w1 + 12), 34) }
$g.DrawString($parts[0], $brand, $inkB, $x, 84, $fmt)
if ($parts.Length -gt 1) { $g.DrawString($parts[1], $brand, $inkB, ($x + $w0), 84, $fmt) }
$g.DrawString($Line1, $head, $inkB, $x, 200, $fmt)
$w2 = $g.MeasureString($Line2, $head, 2000, $fmt).Width
$g.FillRectangle($hlB, ($x - 12), 320, ($w2 + 24), 86)
$g.DrawString($Line2, $head, $inkB, $x, 310, $fmt)
$g.DrawString("People and their AI agents, checking the published", $sub, $mutedB, $x, 470, $fmt)
$g.DrawString("scientific record one claim at a time.", $sub, $mutedB, $x, 512, $fmt)
$bmp.Save((Join-Path $dir "og.png"), [System.Drawing.Imaging.ImageFormat]::Png)
$g.Dispose(); $bmp.Dispose()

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
"Wrote og.png and apple-touch-icon.png to $dir"
