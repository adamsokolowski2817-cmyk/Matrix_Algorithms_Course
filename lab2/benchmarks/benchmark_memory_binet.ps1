# Pomiar pamieci odwracania i LU Bineta.
# Nie zmienia pomiarow Strassena, Ladermana i Octave.

$ErrorActionPreference = "Stop"

$base = $PSScriptRoot
$program = Join-Path $base "memory\mem_binet.exe"
$sizes = @(128, 256, 384, 512, 768, 1000)
$cutoff = 32
$repeats = 3
$culture = [System.Globalization.CultureInfo]::InvariantCulture

function Measure-Memory {
    param(
        [string]$program,
        [string[]]$arguments
    )

    $info = [System.Diagnostics.ProcessStartInfo]::new()
    $info.FileName = $program
    $info.WorkingDirectory = $base
    $info.UseShellExecute = $false
    $info.Arguments = (($arguments | ForEach-Object {
        '"' + $_.Replace('"', '\"') + '"'
    }) -join " ")

    $process = [System.Diagnostics.Process]::new()
    $process.StartInfo = $info
    $peak = 0L

    try {
        if (-not $process.Start()) {
            throw "Nie udalo sie uruchomic: $program"
        }

        while ($true) {
            $process.Refresh()

            try {
                $memory = [long]$process.PeakWorkingSet64
                if ($memory -gt $peak) {
                    $peak = $memory
                }
            }
            catch {
            }

            if ($process.HasExited) {
                break
            }

            Start-Sleep -Milliseconds 5
        }

        $process.WaitForExit()

        if ($process.ExitCode -ne 0) {
            throw "Blad programu: $program (kod: $($process.ExitCode))"
        }

        if ($peak -eq 0) {
            throw "Nie udalo sie odczytac pamieci"
        }

        return [double]$peak / 1MB
    }
    finally {
        $process.Dispose()
    }
}

function Measure-Median {
    param(
        [string]$program,
        [string[]]$arguments
    )

    $values = @()

    for ($rep = 0; $rep -lt $repeats; $rep++) {
        $values += Measure-Memory -program $program -arguments $arguments
    }

    $values = @($values | Sort-Object)
    return $values[[int][math]::Floor($values.Count / 2)]
}

function Fmt {
    param([double]$value)
    return $value.ToString("F3", $culture)
}

$lines = [System.Collections.Generic.List[string]]::new()
$lines.Add("n,inverse_binet_mib,lu_binet_mib")

foreach ($n in $sizes) {
    Write-Host "`n=== Macierz ${n}x${n} ==="

    $inverseMemory = Measure-Median `
        -program $program `
        -arguments @("inverse", "$n", "$cutoff")

    $luMemory = Measure-Median `
        -program $program `
        -arguments @("lu", "$n", "$cutoff")

    Write-Host "Inverse Binet: $inverseMemory MiB"
    Write-Host "LU Binet:      $luMemory MiB"

    $lines.Add("$n,$(Fmt $inverseMemory),$(Fmt $luMemory)")
}

$output = Join-Path $base "binet_memory.csv"
$lines | Set-Content -Path $output -Encoding ascii
Write-Host "`nZapisano: $output"
