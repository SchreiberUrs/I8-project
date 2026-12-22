param([int]$WorkerId,[string]$Suffix,[string]$Checkpoint,[string]$Mark,[int[]]$Flags)
$ErrorActionPreference='Stop'
$env:OPENBLAS_NUM_THREADS='1'
$env:OMP_NUM_THREADS='1'
function Control {
    if (Test-Path -LiteralPath '../STOP','./STOP','../PAUSE','./PAUSE' | Where-Object { $_ }) { throw 'Loop control file present' }
}
function OwningWorker {
    $entry=Get-CimInstance Win32_Process -Filter ("ProcessId = " + $WorkerId)
    if ($null -eq $entry) { return $null }
    if (($entry.Name -ne 'python.exe') -or (-not $entry.CommandLine.EndsWith($Suffix,[StringComparison]::OrdinalIgnoreCase))) { throw 'Original worker identity changed' }
    return $entry
}
Control
$initial=OwningWorker
if ($null -eq $initial) { throw 'Expected contact worker is absent' }
while ($true) {
    Control
    $z=$null
    try { $z=Get-Content -Raw -LiteralPath $Checkpoint | ConvertFrom-Json } catch { Start-Sleep -Seconds 2; continue }
    if ($null -ne $z.summary.PSObject.Properties[$Mark]) { break }
    if ($null -eq (OwningWorker)) { throw 'Original worker ended before saving its assigned mark' }
    Start-Sleep -Seconds 8
}
Control
$last=OwningWorker
if ($null -ne $last) {
    if ($initial.CreationDate -ne $last.CreationDate) { throw 'PID has been reused' }
    # The complete assigned block is durable. The other process owns the next block.
    Stop-Process -Id $WorkerId
    Wait-Process -Id $WorkerId -ErrorAction SilentlyContinue
}
foreach ($f in $Flags) {
    Control
    & '<private-archive>/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/python.exe' -X utf8 -B work/A0011_ordinary.py $f 3 6 5 4
    if ($LASTEXITCODE) { throw ('Ordinary exact flag failed '+$f) }
}
