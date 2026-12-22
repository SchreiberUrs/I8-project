[CmdletBinding()]
param(
    [ValidateSet('working','blocked','waiting','stopped')][string]$Status,
    [string]$Instruction,
    [string]$Progress,
    [string]$NextStep
)
$ErrorActionPreference = 'Stop'
[Console]::OutputEncoding = [System.Text.UTF8Encoding]::new($false)
$track = Split-Path -Parent $PSScriptRoot
$loopDir = Split-Path -Parent $track
$stateFile = Join-Path $track 'STATE.json'
$state = Get-Content -Raw -Encoding UTF8 -LiteralPath $stateFile | ConvertFrom-Json
$stops = @(@($loopDir,$track) | ForEach-Object { Join-Path $_ 'STOP' } | Where-Object { Test-Path -LiteralPath $_ })
$pauses = @(@($loopDir,$track) | ForEach-Object { Join-Path $_ 'PAUSE' } | Where-Object { Test-Path -LiteralPath $_ })
$inbox = @(Get-ChildItem -LiteralPath (Join-Path $track 'inbox') -File | Sort-Object Name | ForEach-Object Name)
$reports = @(Get-ChildItem -LiteralPath (Join-Path $track 'outbox') -File -Filter 'REPORT-E-*.md' | Sort-Object Name | ForEach-Object BaseName)
if ($stops.Count -gt 0 -and $Status -ne 'stopped') {
    [ordered]@{control='STOP'; paths=$stops; state=$state; inbox=$inbox} | ConvertTo-Json -Depth 4
    return
}
if ($Status -eq 'stopped' -and $stops.Count -eq 0) { throw 'Stopped status requires a STOP switch.' }
if ($Instruction) { $state.instruction = $Instruction }
if ($Status) { $state.status = $Status }
if ($Progress) { $state.progress = $Progress }
if ($NextStep) { $state.next_step = $NextStep }
if ($pauses.Count -gt 0 -and $Status -ne 'stopped') {
    $state.status = 'waiting'
    $state.progress = 'paused'
    $state.next_step = 'Poll controls and inbox in five minutes.'
}
$state.updated_utc = [DateTime]::UtcNow.ToString("yyyy-MM-ddTHH:mm:ssZ")
$state.reports_written = [object[]]$reports
$json = ($state | ConvertTo-Json -Depth 3) + [Environment]::NewLine
$staged = Join-Path $PSScriptRoot 'heartbeat.pending'
[IO.File]::WriteAllText($staged,$json,[System.Text.UTF8Encoding]::new($false))
$backup = Join-Path $PSScriptRoot 'heartbeat.previous'
[IO.File]::Replace($staged,$stateFile,$backup)
[ordered]@{stop=$stops; pause=$pauses; state=$state; inbox=$inbox} | ConvertTo-Json -Depth 4