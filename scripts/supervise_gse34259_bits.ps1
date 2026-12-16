$ErrorActionPreference = 'Stop'

$project = 'C:\Users\yunar\Desktop\1214\IS_endothelial_program'
$dest = Join-Path $project 'data\raw\GSE34259\raw_scans'
$statusPath = Join-Path $project 'logs\gse34259_bits_supervisor_status.json'

for ($cycle = 0; $cycle -lt 720; $cycle++) {
    $jobs = @(Get-BitsTransfer -Name 'GSE34259_*' -ErrorAction SilentlyContinue)
    foreach ($job in $jobs) {
        if ($job.JobState.ToString() -eq 'Transferred') {
            try { Complete-BitsTransfer -BitsJob $job -ErrorAction Stop } catch {}
        } elseif (
            ($job.JobState.ToString() -in @('TransientError', 'Error')) -and
            ($job.BytesTransferred -eq 0) -and
            ($cycle % 4 -eq 0)
        ) {
            # Re-create stalled zero-byte connections with the asynchronous
            # Start path. Resume-BitsTransfer can block the supervisor on NCBI.
            $source = $job.FileList.RemoteName
            $local = $job.FileList.LocalName
            $display = $job.DisplayName
            try {
                Remove-BitsTransfer -BitsJob $job -ErrorAction Stop
                $null = Start-BitsTransfer -Source $source -Destination $local -Asynchronous -DisplayName $display
            } catch {}
        }
    }

    $testFile = Join-Path $dest 'GSM846018_BITS_test.txt.gz'
    $testFinal = Join-Path $dest 'GSM846018_US83400191_251485038524_S01_GE1-v5_10_Apr08_1_3.txt.gz'
    if ((Test-Path -LiteralPath $testFile) -and -not (Test-Path -LiteralPath $testFinal)) {
        try { Move-Item -LiteralPath $testFile -Destination $testFinal -ErrorAction Stop } catch {}
    }

    $current = @(Get-BitsTransfer -Name 'GSE34259_*' -ErrorAction SilentlyContinue)
    $rows = @($current | ForEach-Object {
        [pscustomobject]@{
            name = $_.DisplayName
            state = $_.JobState.ToString()
            transferred = $_.BytesTransferred.ToString()
            total = $_.BytesTotal.ToString()
        }
    })
    $payload = [pscustomobject]@{
        updated = (Get-Date).ToString('yyyy-MM-dd HH:mm:ss')
        cycle = $cycle
        active_jobs = $current.Count
        jobs = $rows
    }
    $payload | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath $statusPath -Encoding UTF8

    if ($current.Count -eq 0) {
        $files = @(Get-ChildItem -LiteralPath $dest -File -Filter 'GSM*.txt.gz')
        $finalPayload = [pscustomobject]@{
            updated = (Get-Date).ToString('yyyy-MM-dd HH:mm:ss')
            status = 'downloads_complete'
            file_count = $files.Count
            total_bytes = [int64](($files | Measure-Object Length -Sum).Sum)
        }
        $finalPayload | ConvertTo-Json -Depth 5 | Set-Content -LiteralPath $statusPath -Encoding UTF8
        break
    }
    Start-Sleep -Seconds 15
}
