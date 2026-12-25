
$ErrorActionPreference = 'Stop'
$driver = Join-Path $PSScriptRoot 'lab.py'
$arguments = $args
if ($arguments.Count -eq 0) {
    $arguments = @('run')
}
if ($MyInvocation.ExpectingInput) {
    $input | & python $driver @arguments
} else {
    & python $driver @arguments
}
exit $LASTEXITCODE
