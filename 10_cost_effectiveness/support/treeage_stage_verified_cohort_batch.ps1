# Separate verified cohort runner, including nonroot Markov targets.
[CmdletBinding()]
param(
    [Parameter(Mandatory=$true)][Alias('ModelPath')][string]$MasterModelPath,
    [Parameter(Mandatory=$true)][string]$CasesCsv,
    [Parameter(Mandatory=$true)][string]$OutPrefix,
    [string]$PayoffSets='1,2,3,4,5,6,7,8,9',
    [string]$AnalysisNodeId='',
    [switch]$SaveLastRptx
)
$ErrorActionPreference='Stop'
$env:PSModulePath=(Join-Path $PSHOME 'Modules')+[IO.Path]::PathSeparator+$env:PSModulePath
if($PSVersionTable.PSVersion.Major -gt 5) {
    $batchArguments=@('-NoProfile','-STA','-ExecutionPolicy','Bypass','-File',$PSCommandPath,
        '-MasterModelPath',$MasterModelPath,'-CasesCsv',$CasesCsv,'-OutPrefix',$OutPrefix,'-PayoffSets',$PayoffSets)
    if($AnalysisNodeId){$batchArguments+=@('-AnalysisNodeId',$AnalysisNodeId)}
    if($SaveLastRptx){$batchArguments+='-SaveLastRptx'}
    & (Join-Path $env:WINDIR 'System32\WindowsPowerShell\v1.0\powershell.exe') @batchArguments
    exit $LASTEXITCODE
}
function Get-BatchSha256([string]$Path){
    $algorithm=[Security.Cryptography.SHA256]::Create();$stream=[IO.File]::OpenRead($Path)
    try{return ([BitConverter]::ToString($algorithm.ComputeHash($stream))).Replace('-','').ToLowerInvariant()}
    finally{$stream.Dispose();$algorithm.Dispose()}
}
function Parse-Number($Value){return [double]::Parse([string]$Value,[Globalization.CultureInfo]::InvariantCulture)}
$verificationHelperPath=Join-Path $PSScriptRoot 'treeage_verified_io.ps1'
$verificationHelperHash=Get-BatchSha256 $verificationHelperPath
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
$MasterModelPath=[IO.Path]::GetFullPath($MasterModelPath)
$CasesCsv=[IO.Path]::GetFullPath($CasesCsv)
$OutPrefix=[IO.Path]::GetFullPath($OutPrefix)
[void][IO.Directory]::CreateDirectory((Split-Path -Parent $OutPrefix))
if(Test-Path -LiteralPath ($OutPrefix+'.manifest.json')){throw 'Use a new OutPrefix; batch manifest exists.'}
$sourceModelPath=$MasterModelPath;$sourceModelHash=Get-BatchSha256 $sourceModelPath
$executionCopy=New-TreeAgeExecutionCopy $MasterModelPath ($OutPrefix+'.execution_models')
$MasterModelPath=$executionCopy.path
$clock=[Diagnostics.Stopwatch]::StartNew()
$manifest=[ordered]@{success=$false;engine='TreeAge Pro Healthcare 2022 official COM';analysis='markov';
    started_at=[DateTimeOffset]::Now.ToString('o');model_path=$MasterModelPath;model_sha256=(Get-BatchSha256 $MasterModelPath);
    source_model_path=$sourceModelPath;source_model_sha256=$sourceModelHash;execution_copy=$executionCopy;
    verification_helper_path=$verificationHelperPath;verification_helper_sha256=$verificationHelperHash;analysis_node_id=$AnalysisNodeId;
    cases_csv=$CasesCsv;cases_sha256=(Get-BatchSha256 $CasesCsv);runner_sha256=(Get-BatchSha256 $PSCommandPath);
    output_csv=$OutPrefix+'.csv';compact_csv=$OutPrefix+'.compact.csv';payoff_sets=$PayoffSets;completed_cases=0;error=$null;all_status_codes=@();
    case_root_readback_path=$OutPrefix+'.native_root_overrides.jsonl';case_root_readback_count=0}
$tree=$null;$defaults=@{};$changedVariables=@()
try {
    [xml]$model=Get-Content -LiteralPath $MasterModelPath -Raw
    $modelRoot=$model.SelectSingleNode('/*[local-name()="XMI"]/*[local-name()="Tree"]/*[local-name()="Node"][1]')
    foreach($definition in $modelRoot.SelectNodes('./*[local-name()="Definition"]')){$defaults[[string]$definition.Variable]=[string]$definition.Value}
    $cases=@(Import-Csv -LiteralPath $CasesCsv)
    if($cases.Count -lt 1){throw 'CasesCsv is empty.'}
    $headers=@($cases[0].PSObject.Properties.Name)
    $changedVariables=@($headers | Where-Object {$_ -ne 'case_id'})
    foreach($variable in $changedVariables){if(-not $defaults.ContainsKey($variable)){throw "CSV column is not an existing root variable: $variable"}}
    if(-not $defaults.ContainsKey('n_cycles')){throw 'Master model must define n_cycles.'}
    $sets=@($PayoffSets.Split(',') | ForEach-Object {[int]$_.Trim()})
    if(@($sets | Where-Object {$_ -lt 1 -or $_ -gt 9}).Count -gt 0){throw 'PayoffSets must be comma-separated integers 1..9.'}
    $manifest.requested_cases=$cases.Count
    $manifest.override_variables=$changedVariables
    $app=New-Object -ComObject TreeAgeProOI.ApplicationObj
    if(-not $app.isValid()){throw 'TreeAge must already be running.'}
    $manifest.treeage_version=[string]$app.getTreeAgeProVersion()
    $tree=$app.getTree($MasterModelPath)
    if(-not $tree.isValid()){throw 'Invalid TreeAge model.'}
    $manifest.native_loaded_model_verification=Assert-TreeAgeLoadedModel $tree $model $MasterModelPath ($OutPrefix+'.native_input_verification')
    $analysisNode=if($AnalysisNodeId){$tree.getNodeById($AnalysisNodeId)}else{$tree.getRoot()}
    if($null -eq $analysisNode -or -not $analysisNode.isValid()){throw "Invalid analysis node: $AnalysisNodeId"}
    $manifest.resolved_analysis_node_id=[string]$analysisNode.getNameId()
    $params=New-Object -ComObject TreeAgeProOI.ParamsObj
    $params.put('OIUseTreePreferenceFormatting','false');$params.put('OIDecimalDigits','12')
    $manifest.calculation_method=[string]$tree.getCalculationMethod()
    $manifest.payoff_source='TOTALATTRIBUTEk at final STAGE=n_cycles; one native cohort run per case; repeated per-state totals are not summed'
    $manifest.compact_payoff_timing='State probabilities are at cycle entry. payoffk_through_cycle is native TOTALATTRIBUTEk. payoffk_at_entry = TOTALATTRIBUTEk - STAGEATTRIBUTEk; valid for this model with zero state rewards and event transition rewards. Use at_entry values for attained-age CIF differences.'
    $nonzeroStateRewards=@($model.SelectNodes('//*[local-name()="StateReward"]/*[@Value]') | Where-Object {$_.Value -ne '0' -and $_.Value -ne '0.0' -and $_.Value -ne ''})
    if($nonzeroStateRewards.Count -gt 0){throw 'This compact entry-time payoff calculation requires zero state rewards; model contains nonzero state rewards.'}
    $lastProgress=[Diagnostics.Stopwatch]::StartNew()
    $index=0
    foreach($case in $cases){
        $index++
        foreach($variable in $changedVariables){
            $definition=[string]$case.$variable
            if([string]::IsNullOrWhiteSpace($definition)){$definition=$defaults[$variable]}
            $tree.defineRootVariable($variable,$definition)
        }
        $applied=[ordered]@{}
        foreach($variable in $changedVariables){$v=[string]$case.$variable;if([string]::IsNullOrWhiteSpace($v)){$v=$defaults[$variable]};$applied[$variable]=$v}
        $appliedAudit=Assert-TreeAgeRootDefinitions $tree $applied ([string]$modelRoot.NameID) ''
        $caseReadback=[ordered]@{case_index=$index;case_id=[string]$case.case_id;audit=$appliedAudit}
        $caseReadbackLine=$caseReadback | ConvertTo-Json -Depth 8 -Compress
        if($index -eq 1){$caseReadbackLine | Set-Content -LiteralPath $manifest.case_root_readback_path -Encoding UTF8}
        else{$caseReadbackLine | Add-Content -LiteralPath $manifest.case_root_readback_path -Encoding UTF8}
        $manifest.case_root_readback_count=$index
        $cyclesDefinition=$defaults['n_cycles']
        if($headers -contains 'n_cycles' -and -not [string]::IsNullOrWhiteSpace([string]$case.n_cycles)){$cyclesDefinition=[string]$case.n_cycles}
        $nCycles=Parse-Number $cyclesDefinition
        if($nCycles -ne [math]::Floor($nCycles) -or $nCycles -lt 0){throw 'n_cycles must be a nonnegative integer literal in master/CSV.'}
        $caseId=if($headers -contains 'case_id'){[string]$case.case_id}else{[string]$index}
        $caseTimer=[Diagnostics.Stopwatch]::StartNew()
        $report=$tree.runAnalysis('markov',$params,$analysisNode)
        $reportId=[string]$report.getReportId()
        if([string]::IsNullOrWhiteSpace($reportId)){throw "Case ${caseId}: empty native report; inspect TreeAge model/log."}
        $status=[int]$report.getStatus().getCode()
        $manifest.all_status_codes+=,$status
        if($status -ne 0){throw ("Case {0}: native status {1}: {2}" -f $caseId,$status,$report.getMessage())}
        $text=$report.getTextReport();$traceHeaders=@($text.getHeaders());$traceRows=@($text.getRows())
        $columnIndex=@{};for($j=0;$j -lt $traceHeaders.Count;$j++){$columnIndex[[string]$traceHeaders[$j]]=$j}
        foreach($required in @('STAGE','STATE','PROBABILITY')){if(-not $columnIndex.ContainsKey($required)){throw "Missing native trace column $required"}}
        foreach($set in $sets){foreach($key in @(('TOTALATTRIBUTE'+$set),('STAGEATTRIBUTE'+$set))){if(-not $columnIndex.ContainsKey($key)){throw "Missing $key; enable calculateExtraPayoffs=true in the master model."}}}
        $endRows=@();$maxStage=-1;$stageGroups=@{}
        foreach($traceRow in $traceRows){
            $stage=Parse-Number $traceRow[$columnIndex['STAGE']]
            if($stage -gt $maxStage){$maxStage=$stage};if($stage -eq $nCycles){$endRows+=,$traceRow}
            $stageKey=[int]$stage
            if(-not $stageGroups.ContainsKey($stageKey)){$stageGroups[$stageKey]=[Collections.Generic.List[object]]::new()}
            $stageGroups[$stageKey].Add($traceRow)
        }
        if($maxStage -ne $nCycles -or $endRows.Count -eq 0){throw "Case ${caseId}: requested STAGE=$nCycles but max stage=$maxStage and final rows=$($endRows.Count)."}
        $compactRows=foreach($stageKey in @($stageGroups.Keys | Sort-Object)){
            $group=$stageGroups[$stageKey]
            $compact=[ordered]@{case_id=$caseId;stage=$stageKey;n_cycles=$nCycles}
            foreach($variable in $changedVariables){if($variable -ne 'n_cycles'){$compact['input_'+$variable]=[string]$case.$variable}}
            foreach($set in $sets){
                $total=Parse-Number $group[0][$columnIndex['TOTALATTRIBUTE'+$set]]
                $stageReward=Parse-Number $group[0][$columnIndex['STAGEATTRIBUTE'+$set]]
                $compact['payoff'+$set+'_at_entry']=$total-$stageReward
                $compact['payoff'+$set+'_through_cycle']=$total
            }
            $stageProbabilitySum=0.0
            foreach($groupRow in $group){
                $state=[string]$groupRow[$columnIndex['STATE']];$probability=Parse-Number $groupRow[$columnIndex['PROBABILITY']]
                if($compact.Contains('state_'+$state)){throw "Duplicate state $state at stage $stageKey"}
                $compact['state_'+$state]=$probability;$stageProbabilitySum+=$probability
            }
            if([math]::Abs($stageProbabilitySum-1) -gt 1e-8){throw "Case ${caseId}: state probability sum=$stageProbabilitySum at stage=$stageKey"}
            [pscustomobject]$compact
        }
        if($index -eq 1){$compactRows | Export-Csv -LiteralPath ($OutPrefix+'.compact.csv') -NoTypeInformation -Encoding UTF8}
        else{$compactRows | Export-Csv -LiteralPath ($OutPrefix+'.compact.csv') -NoTypeInformation -Encoding UTF8 -Append}
        $result=[ordered]@{case_id=$caseId;status_code=$status;n_cycles=$nCycles;final_stage=$maxStage;native_report_id=$reportId}
        foreach($variable in $changedVariables){if($variable -ne 'n_cycles'){$result['input_'+$variable]=[string]$case.$variable}}
        foreach($set in $sets){
            $totalColumn=$columnIndex['TOTALATTRIBUTE'+$set]
            $payoff=Parse-Number $endRows[0][$totalColumn]
            foreach($endRow in $endRows){$otherPayoff=Parse-Number $endRow[$totalColumn];if([math]::Abs($payoff-$otherPayoff) -gt 1e-10*[math]::Max(1,[math]::Abs($payoff))){throw "Case ${caseId}: payoff$set totals vary across final-state rows."}}
            $result['payoff'+$set]=$payoff
        }
        $probabilitySum=0.0
        foreach($endRow in $endRows){
            $state=[string]$endRow[$columnIndex['STATE']];$probability=Parse-Number $endRow[$columnIndex['PROBABILITY']]
            if($result.Contains('state_'+$state)){throw "Duplicate final state $state; this script expects one Markov chain without tunnels."}
            $result['state_'+$state]=$probability;$probabilitySum+=$probability
        }
        if([math]::Abs($probabilitySum-1) -gt 1e-8){throw "Case ${caseId}: final-state probability sum=$probabilitySum"}
        $result['state_probability_sum']=$probabilitySum
        $result['elapsed_seconds']=$caseTimer.Elapsed.TotalSeconds
        if($index -eq 1){[pscustomobject]$result | Export-Csv -LiteralPath ($OutPrefix+'.csv') -NoTypeInformation -Encoding UTF8}
        else{[pscustomobject]$result | Export-Csv -LiteralPath ($OutPrefix+'.csv') -NoTypeInformation -Encoding UTF8 -Append}
        $manifest.completed_cases=$index
        if($lastProgress.Elapsed.TotalSeconds -ge 5 -or $index -eq $cases.Count){Write-Output ("TreeAge cohort cases {0}/{1}; elapsed={2:N1}s" -f $index,$cases.Count,$clock.Elapsed.TotalSeconds);$lastProgress.Restart()}
    }
    if($SaveLastRptx){
        $save=New-Object -ComObject TreeAgeProOI.ParamsObj;$save.put('RPTX_FILENAME',$OutPrefix+'.last.rptx')
        $saveStatus=$report.saveAsRptx($save)
        if($saveStatus.getCode() -ne 0){throw 'Saving last native report failed.'}
        $manifest.last_rptx=$OutPrefix+'.last.rptx';$manifest.last_rptx_sha256=(Get-BatchSha256 ($OutPrefix+'.last.rptx'))
    }
    $manifest.output_sha256=Get-BatchSha256 ($OutPrefix+'.csv')
    $manifest.compact_sha256=Get-BatchSha256 ($OutPrefix+'.compact.csv')
    $manifest.case_root_readback_sha256=Get-BatchSha256 $manifest.case_root_readback_path
    $manifest.success=$true
} catch {$manifest.error=$_.Exception.Message;Write-Output ('BATCH ERROR: '+$_.Exception.Message)}
finally{
    if($null -ne $tree){
        foreach($variable in $changedVariables){try{$tree.defineRootVariable($variable,$defaults[$variable])}catch{}}
    }
    Complete-TreeAgeExecution $tree $manifest
    if((Get-BatchSha256 $verificationHelperPath) -ne $verificationHelperHash){$manifest.success=$false;$manifest.error='Verification helper changed during the run.'}
    if((Get-BatchSha256 $MasterModelPath) -ne $manifest.model_sha256){$manifest.success=$false;$manifest.error='Execution model changed during the run.'}
    $manifest.source_model_sha256_at_finish=Get-BatchSha256 $sourceModelPath
    $manifest.source_model_unchanged=($manifest.source_model_sha256_at_finish -eq $sourceModelHash)
    if(-not $manifest.source_model_unchanged){$manifest.success=$false;$manifest.error='Source model changed during the run.'}
    if($manifest.analysis_results_completed -and $manifest.cleanup_success -and -not $manifest.success){$manifest.completion_status='results_complete_integrity_failed'}
    $manifest.finished_at=[DateTimeOffset]::Now.ToString('o');$manifest.elapsed_seconds=$clock.Elapsed.TotalSeconds
    $manifest | ConvertTo-Json -Depth 9 | Set-Content -LiteralPath ($OutPrefix+'.manifest.json') -Encoding UTF8
}
if(-not $manifest.success){exit 1}
exit 0
