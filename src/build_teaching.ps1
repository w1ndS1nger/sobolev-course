param([string]$XeLaTeX = 'xelatex', [switch]$TeachingOnly)
$ErrorActionPreference = 'Stop'
$projectRoot = Split-Path -Parent $PSScriptRoot
Set-Location -LiteralPath $projectRoot
if (-not (Get-Command $XeLaTeX -ErrorAction SilentlyContinue)) {
    throw 'XeLaTeX not found. Supply -XeLaTeX with its absolute path.'
}
# ctex fontset=windows requires Windows SimSun/SimHei/KaiTi/FangSong fonts.
# Build from project root: figure paths intentionally reference existing results.
New-Item -ItemType Directory -Force -Path '.qa/teaching' | Out-Null
python delivery/latex/build_figures.py
if ($LASTEXITCODE -ne 0) { throw 'Figure generation failed.' }
# Slides and notes are self-contained: no paper auxiliary file is required.
$documents = @('heart_slides','heart_lecture')
if (-not $TeachingOnly) { $documents = @('heart_poisson_report') + $documents }
foreach ($name in $documents) {
    for ($pass = 1; $pass -le 2; $pass++) {
        & $XeLaTeX -interaction=nonstopmode -halt-on-error '-output-directory=.qa/teaching' "delivery/latex/$name.tex" | Out-File -LiteralPath ".qa/teaching/$name-build.txt" -Encoding utf8
        if ($LASTEXITCODE -ne 0) { throw "XeLaTeX failed for $name; inspect .qa/teaching/$name.log" }
    }
    $outputName = switch ($name) {
        'heart_slides' { 'heart_paper_slides' }
        'heart_lecture' { 'heart_paper_lecture' }
        default { $name }
    }
    Copy-Item -LiteralPath ".qa/teaching/$name.pdf" -Destination "delivery/$outputName.pdf" -Force
}
