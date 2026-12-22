[CmdletBinding()]
param(
    [Parameter(Mandatory)][DateTimeOffset]$HandoffDueUtc,
    [string[]]$ReadNotes = @()
)

$ErrorActionPreference = 'Stop'
$track = Split-Path -Parent $PSScriptRoot
$loopDir = Split-Path -Parent $track
$inboxDir = Join-Path $track 'inbox'
$statePath = Join-Path $track 'STATE.json'
$heartbeat = Join-Path $PSScriptRoot 'track_state.ps1'
$state = Get-Content -Raw -LiteralPath $statePath -Encoding UTF8 | ConvertFrom-Json
$latestReport = @($state.reports_written) | Select-Object -Last 1
$progress = "Posted $latestReport. Polling the controller's inbox."
$nextStep = 'Read the next instruction in numerical order and observe PAUSE or STOP.'
$stopFiles = @(Join-Path $loopDir 'STOP') + @(Join-Path $track 'STOP')
$pauseFiles = @(Join-Path $loopDir 'PAUSE') + @(Join-Path $track 'PAUSE')

function Any-SwitchFile([string[]]$Paths) {
    foreach ($path in $Paths) {
        if ([IO.File]::Exists($path)) { return $true }
    }
    return $false
}

while ($true) {
    $pollBegan = [DateTimeOffset]::UtcNow
    $reply = & $heartbeat -Status waiting -Progress $progress -NextStep $nextStep | Out-String | ConvertFrom-Json
    if ($reply.control -eq 'STOP') {
        [ordered]@{ event = 'STOP'; paths = $reply.paths; state = $reply.state } | ConvertTo-Json -Depth 4
        return
    }
    $paused = @($reply.pause).Count -gt 0
    if (-not $paused) {
        $pending = @()
        $unreadNotes = @()
        foreach ($name in $reply.inbox) {
            if ($name -match '^INSTR-E-(\d{4})\.md$') {
                if ("REPORT-E-$($Matches[1])" -notin $reply.state.reports_written) { $pending += $name }
            } else {
                $digest = (Get-FileHash -LiteralPath (Join-Path $inboxDir $name) -Algorithm SHA256).Hash
                if (("$name/$digest") -notin $ReadNotes) { $unreadNotes += $name }
            }
        }
        if ($pending.Count -gt 0 -or $unreadNotes.Count -gt 0) {
            [ordered]@{ event = 'inbox'; instructions = $pending; notes = $unreadNotes; state = $reply.state } | ConvertTo-Json -Depth 4
            return
        }
    }
    if ([DateTimeOffset]::UtcNow -ge $HandoffDueUtc) {
        [ordered]@{ event = 'handoff_due'; paused = $paused; state = $reply.state } | ConvertTo-Json -Depth 4
        return
    }
    $nextPoll = $pollBegan.AddSeconds(295)
    if ($HandoffDueUtc -lt $nextPoll) { $nextPoll = $HandoffDueUtc }
    while ([DateTimeOffset]::UtcNow -lt $nextPoll) {
        $remaining = ($nextPoll - [DateTimeOffset]::UtcNow).TotalSeconds
        Start-Sleep -Milliseconds ([Math]::Max(1, [int](1000 * [Math]::Min(30, $remaining))))
        if ((Any-SwitchFile $stopFiles) -or ((Any-SwitchFile $pauseFiles) -ne $paused)) { break }
    }
}
