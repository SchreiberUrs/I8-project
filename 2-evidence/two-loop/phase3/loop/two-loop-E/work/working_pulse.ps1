[CmdletBinding()]
param([Parameter(Mandatory)][string]$Instruction)
$ErrorActionPreference = 'Stop'
$trackDir = Split-Path -Parent $PSScriptRoot
$loopDir = Split-Path -Parent $trackDir
$statePath = Join-Path $trackDir 'STATE.json'
$heartbeat = Join-Path $PSScriptRoot 'track_state.ps1'
while ($true) {
    $state = Get-Content -Raw -Encoding UTF8 -LiteralPath $statePath | ConvertFrom-Json
    if ($state.instruction -ne $Instruction -or $state.status -ne 'working') { return }
    $stop = (Test-Path -LiteralPath (Join-Path $trackDir 'STOP')) -or (Test-Path -LiteralPath (Join-Path $loopDir 'STOP'))
    $pause = (Test-Path -LiteralPath (Join-Path $trackDir 'PAUSE')) -or (Test-Path -LiteralPath (Join-Path $loopDir 'PAUSE'))
    $age = ([DateTimeOffset]::UtcNow - ([DateTimeOffset]$state.updated_utc)).TotalSeconds
    if ($stop -or $pause -or $age -ge 240) {
        try {
            $reply = & $heartbeat | Out-String | ConvertFrom-Json
            if ($stop -or $pause -or $reply.control -eq 'STOP' -or $reply.state.status -ne 'working') {
                $reply | ConvertTo-Json -Depth 5
                return
            }
        } catch [System.IO.IOException] {
            # Dropbox or an in-flight manual status change can briefly hold the atomic files.
            Start-Sleep -Seconds 2
            continue
        }
    }
    Start-Sleep -Seconds 20
}
