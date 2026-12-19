# Separate verified native runner; production original remains unchanged.
[CmdletBinding()]
param(
    [Parameter(Mandatory=$true)][Alias('ModelPath')][string]$MasterModelPath,
    [Parameter(Mandatory=$true)][Alias('CasesCsv')][string]$StrategiesCsv,
    [Parameter(Mandatory=$true)][string]$OutputDirectory,
    [ValidateSet('trials','samplestrials')][string]$Mode='trials',
    [ValidateRange(1,100000000)][int]$Trials=10000,
    [ValidateRange(1,100000000)][int]$Samples=10000,
    [ValidateRange(1,64000)][int]$Seed=20253,
    [ValidateRange(1,256)][int]$Threads=1,
    [switch]$Resume
)
$ErrorActionPreference='Stop'
$env:PSModulePath=(Join-Path $PSHOME 'Modules')+[IO.Path]::PathSeparator+$env:PSModulePath
if($PSVersionTable.PSVersion.Major -gt 5){
    $arguments=@('-NoProfile','-STA','-ExecutionPolicy','Bypass','-File',$PSCommandPath,
        '-MasterModelPath',$MasterModelPath,'-StrategiesCsv',$StrategiesCsv,'-OutputDirectory',$OutputDirectory,
        '-Mode',$Mode,'-Trials',$Trials,'-Samples',$Samples,'-Seed',$Seed,'-Threads',$Threads)
    if($Resume){$arguments+='-Resume'}
    & (Join-Path $env:WINDIR 'System32\WindowsPowerShell\v1.0\powershell.exe') @arguments
    exit $LASTEXITCODE
}
function Hash-Bytes([byte[]]$Bytes){$algorithm=[Security.Cryptography.SHA256]::Create();try{return ([BitConverter]::ToString($algorithm.ComputeHash($Bytes))).Replace('-','').ToLowerInvariant()}finally{$algorithm.Dispose()}}
function Hash-File([string]$Path){$algorithm=[Security.Cryptography.SHA256]::Create();$stream=[IO.File]::OpenRead($Path);try{return ([BitConverter]::ToString($algorithm.ComputeHash($stream))).Replace('-','').ToLowerInvariant()}finally{$stream.Dispose();$algorithm.Dispose()}}
$verificationHelperPath=Join-Path $PSScriptRoot 'treeage_verified_io.ps1'
$verificationHelperHash=Hash-File $verificationHelperPath
. $verificationHelperPath
function Complete-TreeAgeExecution($Tree,$Manifest){
    $Manifest.analysis_results_completed=[bool]$Manifest.success
    $Manifest.analysis_error=$Manifest.error
    $Manifest.cleanup_success=$true
    $Manifest.execution_model_close_attempted=($null -ne $Tree)
    $Manifest.execution_model_closed_without_save=$null
    $Manifest.execution_model_close_return_value=$null
    $Manifest.execution_model_close_return_type=$null
    $Manifest.execution_model_close_warning=$null
    if($null -ne $Tree){
        try{
            $closed=$Tree.close_()
            $Manifest.execution_model_close_return_value=[string]$closed
            if($null -ne $closed){$Manifest.execution_model_close_return_type=$closed.GetType().FullName}
            if($closed -isnot [bool]){throw 'Native close_() did not return the documented Boolean result; closure is not verified.'}
            $Manifest.execution_model_closed_without_save=$closed
            if(-not $closed){throw 'Native close_() returned false; the execution model may still be open. Exported results were retained.'}
        }catch{
            $Manifest.cleanup_success=$false
            $Manifest.execution_model_closed_without_save=$false
            $Manifest.execution_model_close_warning=$_.Exception.Message
            $Manifest.success=$false
            $Manifest.error=(@($Manifest.analysis_error,$Manifest.execution_model_close_warning) | Where-Object {-not [string]::IsNullOrWhiteSpace($_)}) -join ' | '
        }
    }
    $Manifest.completion_status=if($Manifest.analysis_results_completed){if($Manifest.cleanup_success){'results_complete_cleanup_complete'}else{'results_complete_cleanup_failed'}}else{'analysis_incomplete'}
}
function Native-Status($Report){
    $id=[string]$Report.getReportId();if([string]::IsNullOrWhiteSpace($id)){throw 'Native report has empty ID; inspect TreeAge model/log.'}
    $status=[int]$Report.getStatus().getCode();if($status -ne 0){throw ("Native report {0} failed, status {1}: {2}" -f $id,$status,$Report.getMessage())}
    return $id
}
function Read-NativeTable($Report){
    [void](Native-Status $Report)
    $table=$Report.getTextReport();if($null -eq $table){throw 'Native report has no text table.'}
    $headers=@($table.getHeaders());$rawRows=@($table.getRows());$rows=[Collections.Generic.List[object]]::new()
    foreach($rawRow in $rawRows){$item=[ordered]@{};for($j=0;$j -lt $headers.Count;$j++){$header=[string]$headers[$j];if($item.Contains($header)){throw "Duplicate native header $header"};$item[$header]=$rawRow[$j]};$rows.Add([pscustomobject]$item)}
    return @{headers=$headers;rows=$rows.ToArray()}
}
function Assert-FinitePayoffs($Rows,$Payoffs,[string]$Context){
    $rowIndex=0
    foreach($row in $Rows){$rowIndex++;foreach($name in $Payoffs){
        $number=0.0;$value=[string]$row.$name
        if(-not [double]::TryParse($value,[Globalization.NumberStyles]::Float,[Globalization.CultureInfo]::InvariantCulture,[ref]$number) -or [double]::IsNaN($number) -or [double]::IsInfinity($number)){
            throw "Non-finite or invalid payoff '$name', row $rowIndex, $Context`: '$value'"
        }
    }}
}
$MasterModelPath=[IO.Path]::GetFullPath($MasterModelPath);$StrategiesCsv=[IO.Path]::GetFullPath($StrategiesCsv);$OutputDirectory=[IO.Path]::GetFullPath($OutputDirectory)
[void][IO.Directory]::CreateDirectory($OutputDirectory)
$sourceModelPath=$MasterModelPath;$sourceModelHash=Hash-File $sourceModelPath
# The 2022 bridge ignored seedValue alone in the earlier native diagnostic.
# Freeze the requested generator seed in a dedicated input copy without altering
# the source model. The non-preference model content must remain identical.
[xml]$seededModel=Get-Content -LiteralPath $sourceModelPath -Raw
$seedPreference=$seededModel.SelectSingleNode('//*[local-name()="Preference"][@Name="generatorSeed"]')
if($null -eq $seedPreference){throw 'Master model lacks generatorSeed preference.'}
$sourceSeed=[int]$seedPreference.Value
if($sourceSeed -ne $Seed){
    $treeForCheck=$seededModel.SelectSingleNode('//*[local-name()="Tree"]')
    $cloneBefore=$treeForCheck.CloneNode($true)
    foreach($pref in @($cloneBefore.SelectNodes('./*[local-name()="PreferenceSet"]'))){[void]$cloneBefore.RemoveChild($pref)}
    $beforeHash=Hash-Bytes ([Text.Encoding]::UTF8.GetBytes($cloneBefore.OuterXml))
    $seedPreference.SetAttribute('Value',[string]$Seed)
    $cloneAfter=$treeForCheck.CloneNode($true)
    foreach($pref in @($cloneAfter.SelectNodes('./*[local-name()="PreferenceSet"]'))){[void]$cloneAfter.RemoveChild($pref)}
    $afterHash=Hash-Bytes ([Text.Encoding]::UTF8.GetBytes($cloneAfter.OuterXml))
    if($beforeHash -ne $afterHash){throw 'Seed preparation altered non-preference model content.'}
    $seededPath=Join-Path $OutputDirectory 'native_seeded_model.trex'
    if(Test-Path -LiteralPath $seededPath){
        [xml]$savedSeeded=Get-Content -LiteralPath $seededPath -Raw
        if($savedSeeded.OuterXml -ne $seededModel.OuterXml){throw 'Existing seeded model differs; use a new output directory.'}
    }else{$seededModel.Save($seededPath)}
    $MasterModelPath=$seededPath
}
# Always open an immutable content-addressed copy, even when the source seed
# already matches. getTree(path) does not promise forced disk reload.
if((Hash-File $sourceModelPath) -ne $sourceModelHash){throw 'Source model changed while preparing the seeded execution copy.'}
$executionCopy=New-TreeAgeExecutionCopy $MasterModelPath (Join-Path $OutputDirectory 'execution_models')
$MasterModelPath=$executionCopy.path
$logPath=Join-Path $OutputDirectory 'batch.progress.log';$manifestPath=Join-Path $OutputDirectory 'batch.manifest.json'
if((Test-Path -LiteralPath $manifestPath) -and -not $Resume){throw 'Batch manifest already exists; use a new directory or -Resume.'}
function Log-Batch([string]$Message){$line=[DateTimeOffset]::Now.ToString('o')+' '+$Message;$line | Add-Content -LiteralPath $logPath -Encoding UTF8;Write-Output $line}
$clock=[Diagnostics.Stopwatch]::StartNew();$modelHash=Hash-File $MasterModelPath;$runnerHash=Hash-File $PSCommandPath
$sampleCount=if($Mode -eq 'trials'){0}else{$Samples}
$batch=[ordered]@{success=$false;engine='TreeAge Pro Healthcare official COM';model_path=$MasterModelPath;model_sha256=$modelHash;
    source_model_path=$sourceModelPath;source_model_sha256=$sourceModelHash;source_generator_seed=$sourceSeed;executed_generator_seed=$Seed;
    verification_helper_path=$verificationHelperPath;verification_helper_sha256=$verificationHelperHash;execution_copy=$executionCopy;
    strategies_csv=$StrategiesCsv;strategies_sha256=(Hash-File $StrategiesCsv);runner_sha256=$runnerHash;mode=$Mode;trials=$Trials;samples=$sampleCount;seed=$Seed;threads=$Threads;
    started_at=[DateTimeOffset]::Now.ToString('o');completed_strategy_ids=@();resumed_strategy_ids=@();error=$null}
$tree=$null;$defaults=@{};$overrideColumns=@();$current=$null;$currentPath=$null;$firstDistributionHash=$null;$meanRows=@()
try{
    [xml]$model=Get-Content -LiteralPath $MasterModelPath -Raw
    $rootXml=$model.SelectSingleNode('/*[local-name()="XMI"]/*[local-name()="Tree"]/*[local-name()="Node"][1]')
    foreach($definition in $rootXml.SelectNodes('./*[local-name()="Definition"]')){$defaults[[string]$definition.Variable]=[string]$definition.Value}
    $strategies=@(Import-Csv -LiteralPath $StrategiesCsv);if($strategies.Count -eq 0){throw 'StrategiesCsv is empty.'}
    $headers=@($strategies[0].PSObject.Properties.Name)
    $idColumn=if($headers -contains 'strategy_id'){'strategy_id'}elseif($headers -contains 'case_id'){'case_id'}else{throw 'CSV requires strategy_id or case_id.'}
    $overrideColumns=@($headers | Where-Object {$_ -ne $idColumn -and $_ -notlike 'meta_*'})
    foreach($variable in $overrideColumns){if(-not $defaults.ContainsKey($variable)){throw "CSV override does not name an existing root variable: $variable"}}
    $enabledPreference=$model.SelectSingleNode('//*[local-name()="Preference"][@Name="numberOfEnabledPayoffs"]')
    if($null -eq $enabledPreference){throw 'Missing numberOfEnabledPayoffs preference.'}
    $payoffCount=[int]$enabledPreference.Value
    $expectedPayoffs=@(foreach($k in 1..$payoffCount){
        $p=$model.SelectSingleNode(('//*[local-name()="Preference"][@Name="customPayoffName{0}"]' -f $k))
        if($null -eq $p -or [string]::IsNullOrWhiteSpace([string]$p.Value)){throw "Missing custom name for payoff $k"}
        [string]$p.Value
    })
    if($Mode -eq 'samplestrials' -and @($model.SelectNodes('//*[local-name()="Distribution"][@SamplingRate="Sample2ndOrderPSA"]')).Count -eq 0){
        throw 'Samples & Trials requested, but this model has no native second-order distributions. Configure PSA inputs before running.'
    }
    $batch.expected_payoff_headers=$expectedPayoffs;$batch.requested_strategies=$strategies.Count;$batch.override_columns=$overrideColumns
    $batch.saved_monte_preferences=@($model.SelectNodes('//*[local-name()="Preference"]') | Where-Object {$_.Name -match '(?i)(seed|monte|thread|calculateExtra|EnabledPayoff)'} | ForEach-Object {[ordered]@{name=[string]$_.Name;value=[string]$_.Value}})
    $app=New-Object -ComObject TreeAgeProOI.ApplicationObj;if(-not $app.isValid()){throw 'TreeAge must already be running.'}
    $batch.treeage_version=[string]$app.getTreeAgeProVersion();$tree=$app.getTree($MasterModelPath)
    if(-not $tree.isValid()){throw 'Invalid master model.'}
    $batch.native_loaded_model_verification=Assert-TreeAgeLoadedModel $tree $model $MasterModelPath (Join-Path $OutputDirectory 'native_input_verification')
    $analysisParams=New-Object -ComObject TreeAgeProOI.ParamsObj
    $analysisParams.put('samples',[string]$sampleCount);$analysisParams.put('trials',[string]$Trials);$analysisParams.put('voiSamples','0');$analysisParams.put('threads',[string]$Threads);$analysisParams.put('seedValue',[string]$Seed)
    $analysisParams.put('OIUseTreePreferenceFormatting','false');$analysisParams.put('OIDecimalDigits','12')
    $exportParams=New-Object -ComObject TreeAgeProOI.ParamsObj
    $exportParams.put('OIUseTreePreferenceFormatting','false');$exportParams.put('OIDecimalDigits','12');$exportParams.put('startIteration','1')
    $exportParams.put('endIteration',[string]$(if($Mode -eq 'trials'){$Trials}else{$Samples}))
    foreach($strategy in $strategies){
        $id=[string]$strategy.$idColumn
        if($id -notmatch '^[A-Za-z0-9][A-Za-z0-9_.-]*$'){throw "strategy_id must be a safe ASCII filename: $id"}
        $prefix=Join-Path $OutputDirectory $id;$currentPath=$prefix+'.manifest.json'
        $overrides=[ordered]@{}
        foreach($variable in $overrideColumns){$definition=[string]$strategy.$variable;if([string]::IsNullOrWhiteSpace($definition)){$definition=$defaults[$variable]};$overrides[$variable]=$definition}
        $overrideJson=$overrides | ConvertTo-Json -Compress
        if(Test-Path -LiteralPath $currentPath){
            $existing=Get-Content -LiteralPath $currentPath -Raw | ConvertFrom-Json
            if(-not $Resume){throw "Existing strategy manifest: $id"}
            $existingOverrides=$existing.root_variable_overrides | ConvertTo-Json -Compress
            if(-not $existing.success -or $existing.model_sha256 -ne $modelHash -or $existing.runner_sha256 -ne $runnerHash -or $existing.verification_helper_sha256 -ne $verificationHelperHash -or $existing.mode -ne $Mode -or $existing.trials -ne $Trials -or $existing.samples -ne $sampleCount -or $existing.seed -ne $Seed -or $existing.threads -ne $Threads -or $existingOverrides -ne $overrideJson){throw "Cannot resume mismatched/failed strategy $id; use a new directory."}
            foreach($pair in @(@('all_data_path','all_data_sha256'),@('rptx_path','rptx_sha256'),@('summary_path','summary_sha256'),@('applied_root_definition_audit_path','applied_root_definition_audit_sha256'))){if(-not(Test-Path -LiteralPath $existing.($pair[0])) -or (Hash-File $existing.($pair[0])) -ne $existing.($pair[1])){throw "Resume file integrity failure for $id"}}
            $batch.resumed_strategy_ids+=,$id;$batch.completed_strategy_ids+=,$id
            if($Mode -eq 'trials'){
                if(-not $existing.patient_distribution_sha256){throw "Cannot verify individual input draws in resumed strategy $id"}
                if(-not $firstDistributionHash){$firstDistributionHash=$existing.patient_distribution_sha256}
                if($existing.patient_distribution_sha256 -ne $firstDistributionHash){throw "Resumed individual input draws differ from first strategy: $id"}
            }
            $meanRows+=,$existing.mean_results
            Log-Batch ('Resumed verified '+$id)
            continue
        }
        $current=[ordered]@{success=$false;strategy_id=$id;engine=$batch.engine;treeage_version=$batch.treeage_version;model_path=$MasterModelPath;model_sha256=$modelHash;runner_sha256=$runnerHash;
            verification_helper_path=$verificationHelperPath;verification_helper_sha256=$verificationHelperHash;
            source_model_path=$sourceModelPath;source_model_sha256=$sourceModelHash;executed_generator_seed=$Seed;
            root_variable_overrides=$overrides;mode=$Mode;trials=$Trials;samples=$sampleCount;seed=$Seed;threads=$Threads;started_at=[DateTimeOffset]::Now.ToString('o');error=$null}
        foreach($variable in $overrideColumns){$tree.defineRootVariable($variable,$overrides[$variable])}
        $expectedApplied=[ordered]@{};foreach($name in $defaults.Keys){$expectedApplied[$name]=$defaults[$name]};foreach($name in $overrides.Keys){$expectedApplied[$name]=$overrides[$name]}
        $appliedPath=$prefix+'.native_root_definitions.json'
        $appliedAudit=Assert-TreeAgeRootDefinitions $tree $expectedApplied ([string]$rootXml.NameID) $appliedPath
        $current.applied_root_definition_audit_path=$appliedPath;$current.applied_root_definition_audit_sha256=Hash-File $appliedPath
        Log-Batch ("Starting {0}, native {1}, samples={2}, trials={3}" -f $id,$Mode,$sampleCount,$Trials)
        $simulationClock=[Diagnostics.Stopwatch]::StartNew()
        $report=$tree.runAnalysis('monteCarlo',$analysisParams,$tree.getRoot())
        $current.analysis_report_id=Native-Status $report;$current.analysis_status_code=0;$current.analysis_elapsed_seconds=$simulationClock.Elapsed.TotalSeconds
        $save=New-Object -ComObject TreeAgeProOI.ParamsObj;$save.put('RPTX_FILENAME',$prefix+'.rptx');$saveStatus=$report.saveAsRptx($save)
        if($saveStatus.getCode() -ne 0){throw "Native RPTX save failed for $id"}
        $current.rptx_path=$prefix+'.rptx';$current.rptx_sha256=Hash-File ($prefix+'.rptx')
        $all=Read-NativeTable ($report.createReport('montecarlo-all-values-union-text',$exportParams))
        foreach($name in $expectedPayoffs){if($all.headers -notcontains $name){throw "Native all-data missing payoff '$name' in $id"}}
        $expectedRows=if($Mode -eq 'trials'){$Trials}else{$Samples}
        if($all.rows.Count -ne $expectedRows){throw "Unexpected all-data row count $($all.rows.Count); expected $expectedRows"}
        Assert-FinitePayoffs $all.rows $expectedPayoffs "all-data strategy $id"
        $all.rows | Export-Csv -LiteralPath ($prefix+'.all_data.csv') -NoTypeInformation -Encoding UTF8
        $current.all_data_path=$prefix+'.all_data.csv';$current.all_data_sha256=Hash-File ($prefix+'.all_data.csv');$current.all_data_headers=$all.headers;$current.all_data_rows=$all.rows.Count
        $stats=Read-NativeTable ($report.createReport('montecarlo-all-stats-union-text',$exportParams))
        $stats.rows | Export-Csv -LiteralPath ($prefix+'.summary.csv') -NoTypeInformation -Encoding UTF8
        $current.summary_path=$prefix+'.summary.csv';$current.summary_sha256=Hash-File ($prefix+'.summary.csv')
        $profileRequired=@('dist_person','profile_position','profile_row','profile_age0','profile_risk5','profile_guide0','profile_sex','profile_ever_smoker','profile_under50','profile_guide_features')
        $distributionHeaders=@($profileRequired | Where-Object {$all.headers -contains $_})
        $current.patient_distribution_columns=$distributionHeaders
        $current.distribution_row_semantics=if($Mode -eq 'trials'){'One individual trial per row; ordered hashes verify dist_person, original source-row ID, table position and all baseline joint attributes across strategies.'}else{'One outer parameter sample per row; first-order distribution and profile tracker columns may be inner-trial averages. Their hashes do not verify matched individual patients.'}
        $current.patient_distributions_match_first_strategy=$null
        if($distributionHeaders.Count -eq $profileRequired.Count){
            $buffer=[Text.StringBuilder]::new()
            foreach($row in $all.rows){foreach($name in $distributionHeaders){[void]$buffer.Append([string]$row.$name);[void]$buffer.Append('|')};[void]$buffer.Append("`n")}
            $current.patient_distribution_sha256=Hash-Bytes ([Text.Encoding]::UTF8.GetBytes($buffer.ToString()))
            if($Mode -eq 'trials'){
                if(-not $firstDistributionHash){$firstDistributionHash=$current.patient_distribution_sha256}
                $current.patient_distributions_match_first_strategy=($current.patient_distribution_sha256 -eq $firstDistributionHash)
                if(-not $current.patient_distributions_match_first_strategy){throw "Individual input draws differ from first strategy: $id"}
            }
        }
        elseif($Mode -eq 'trials'){throw "Cannot verify all required individual-profile columns for $id; missing: $(@($profileRequired|Where-Object{$all.headers -notcontains $_}) -join ',')"}
        $mean=@($stats.rows | Where-Object {$_.Statistic -eq 'Mean'})[0]
        if($null -eq $mean){throw "Native summary has no Mean row for $id"}
        Assert-FinitePayoffs @($mean) $expectedPayoffs "mean strategy $id"
        $meanResult=[ordered]@{strategy_id=$id;mode=$Mode;trials=$Trials;samples=$sampleCount;seed=$Seed}
        foreach($name in $expectedPayoffs){$meanResult[$name]=$mean.$name}
        $current.mean_results=[pscustomobject]$meanResult;$meanRows+=[pscustomobject]$meanResult
        $meanRows | Export-Csv -LiteralPath (Join-Path $OutputDirectory 'batch.means.csv') -NoTypeInformation -Encoding UTF8
        $current.success=$true;$current.finished_at=[DateTimeOffset]::Now.ToString('o')
        $current | ConvertTo-Json -Depth 10 | Set-Content -LiteralPath $currentPath -Encoding UTF8
        $batch.completed_strategy_ids+=,$id
        Log-Batch ("Completed {0}; native seconds={1:N2}; rows={2}; patient draws match first={3}" -f $id,$current.analysis_elapsed_seconds,$current.all_data_rows,$current.patient_distributions_match_first_strategy)
        $current=$null
        $batch | ConvertTo-Json -Depth 10 | Set-Content -LiteralPath $manifestPath -Encoding UTF8
    }
    $meanRows | Export-Csv -LiteralPath (Join-Path $OutputDirectory 'batch.means.csv') -NoTypeInformation -Encoding UTF8
    $batch.success=$true
}catch{
    $batch.error=$_.Exception.Message
    if($null -ne $current){$current.error=$_.Exception.Message;$current.finished_at=[DateTimeOffset]::Now.ToString('o');$current | ConvertTo-Json -Depth 10 | Set-Content -LiteralPath $currentPath -Encoding UTF8}
    Log-Batch ('ERROR: '+$_.Exception.Message)
}finally{
    if($null -ne $tree){
        foreach($variable in $overrideColumns){try{$tree.defineRootVariable($variable,$defaults[$variable])}catch{}}
    }
    Complete-TreeAgeExecution $tree $batch
    if((Hash-File $verificationHelperPath) -ne $verificationHelperHash){$batch.success=$false;$batch.error='Verification helper changed during the run.'}
    if((Hash-File $MasterModelPath) -ne $modelHash){$batch.success=$false;$batch.error='Execution model changed during the run.'}
    $batch.source_model_sha256_at_finish=Hash-File $sourceModelPath
    $batch.source_model_unchanged=($batch.source_model_sha256_at_finish -eq $sourceModelHash)
    if(-not $batch.source_model_unchanged){$batch.success=$false;$batch.error='Source model changed during the run.'}
    if($batch.analysis_results_completed -and $batch.cleanup_success -and -not $batch.success){$batch.completion_status='results_complete_integrity_failed'}
    $batch.finished_at=[DateTimeOffset]::Now.ToString('o');$batch.elapsed_seconds=$clock.Elapsed.TotalSeconds
    $batch | ConvertTo-Json -Depth 10 | Set-Content -LiteralPath $manifestPath -Encoding UTF8
}
if(-not $batch.success){exit 1}
exit 0
