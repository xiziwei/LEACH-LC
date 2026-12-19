# Unified path and verification wrapper. Original scientific scripts are copied
# byte-for-byte from file_map.csv and run in separate R/PowerShell processes.
# No TreeAge call is made unless -Execute is supplied for a native stage.
[CmdletBinding()]
param(
    [ValidateRange(0,8)][int]$Step = 0,
    [switch]$Execute,
    [ValidatePattern('^[A-Za-z0-9][A-Za-z0-9_-]{0,23}$')][string]$RunId = 'r01',
    [string]$WorkRoot = ''
)
$ErrorActionPreference = 'Stop'
$bundle = [IO.Path]::GetFullPath($PSScriptRoot)
if ([string]::IsNullOrWhiteSpace($WorkRoot)) { $WorkRoot = Join-Path (Split-Path $bundle -Parent) 'LEACH_Markov_runs' }
$WorkRoot = [IO.Path]::GetFullPath($WorkRoot)
$run = Join-Path $WorkRoot $RunId
$projectRelative = 'evaluation/ce/leach_econ_stage_input_treeage_20261025'
$project = Join-Path $run $projectRelative
$ce = Join-Path $run 'evaluation/ce'
$mapFile = Join-Path $bundle '05_docs/file_map.csv'
$rExe = 'D:/ProgramFiles/R-4.5.1/bin/Rscript.exe'
$psExe = Join-Path $env:WINDIR 'System32/WindowsPowerShell/v1.0/powershell.exe'
$treeAgeExe = 'D:/Program Files/TreeAgePro/TreeAgePro.exe'
$settings = [ordered]@{
    administrative_cutoff='2024-12-31'; baseline_age_min=18; baseline_age_upper_exclusive=85
    baseline_eligibility_fixed=$true; screening_rounds=10; screening_last_planned_time=9
    economic_end_age=85; source_profiles=387931; strategies=140
    trials=10000; samples=0; seed=20253; threads=4; psa_on=0
    treeage_version='22.1.2.202203031149'; wtp=25482
    reference_strategy_ids=@('NoScreen','Guide_common10y_85','LEACH_T005000')
}
$stepNames = @(
    'Verify bundle hashes, paths, R dependencies, and installed TreeAge interface (no COM activation)',
    'Create a NEW work directory; copy mapped source files; prepare full-age inputs',
    'Build the 140-strategy catalog and exact baseline eligibility counts',
    'Derive the single-U occult exit parameters in native TreeAge',
    'Build both uncalibrated eight-state models and run static QA',
    'Run native calibration, refine numerical integration, and accept final CIF fits',
    'Optimize native models; run 13 cohort cases and THREE full-table/bank paired reference strategies',
    'Run all 140 strategies with 10000 first-order trials and independent native-output QA',
    'Summarize paired outcomes and draw the approved single general-style frontier'
)
$plannedScripts = @(
    'SHA256 verification + R package probe + COM registration lookup; no COM object',
    'prepare_fullage_inputs.R',
    'prepare_strategy_catalog.R',
    'derive_occult_exit_treeage.R (NO positional arguments; CE working directory)',
    'build_stage_model.R; audit_stage_model.R',
    'calibrate_stage_model.R <unique tag>; refine_integration_acceptance.R <project> --work=<run>/f',
    'make_age85_stop_model.R; make_profile_entry_model.R; verified cohort v2; verified trials v2; make_native_bank_model.R; audit_native_vectors.R; audit_native_stage_outputs.R',
    'treeage_stage_verified_simulation_batch_v2.ps1; audit_native_stage_outputs.R',
    'summarize_stage_results.R --runner-path <verified_v2>; plot_stage_frontier.R'
)
Write-Output ("Step {0}: {1}" -f $Step,$stepNames[$Step])
Write-Output ("Bundle: {0}`nWork run: {1}`nScripts: {2}" -f $bundle,$run,$plannedScripts[$Step])
if (-not $Execute -and $Step -ne 0) {
    Write-Output 'PLAN ONLY. No files copied, no R script run, and no TreeAge called.'
    Write-Output ("To execute: .\run_step.ps1 -Step {0} -RunId {1} -WorkRoot '{2}' -Execute" -f $Step,$RunId,$WorkRoot)
    Write-Output 'Run steps 1 through 8 in order. Step 0 is repeatable; a started/failed/completed numbered stage cannot be overwritten. Use a new RunId after failure.'
    return
}

function Assert-Condition([bool]$Condition,[string]$Message) { if (-not $Condition) { throw $Message } }
function Safe-Join([string]$Base,[string]$Relative) {
    Assert-Condition (-not [string]::IsNullOrWhiteSpace($Relative)) 'Empty relative path.'
    Assert-Condition (-not [IO.Path]::IsPathRooted($Relative)) ("Expected a relative path: {0}" -f $Relative)
    $baseFull = [IO.Path]::GetFullPath($Base).TrimEnd('\','/')
    $full = [IO.Path]::GetFullPath((Join-Path $baseFull $Relative))
    Assert-Condition ($full.StartsWith($baseFull+[IO.Path]::DirectorySeparatorChar,[StringComparison]::OrdinalIgnoreCase)) ("Path escapes its intended root: {0}" -f $Relative)
    return $full
}
function Hash-File([string]$Path) {
    Assert-Condition (Test-Path -LiteralPath $Path -PathType Leaf) ("Required file is missing: {0}" -f $Path)
    return (Get-FileHash -LiteralPath $Path -Algorithm SHA256).Hash.ToLowerInvariant()
}
function Read-Json([string]$Path) { return (Get-Content -LiteralPath $Path -Raw -Encoding UTF8 | ConvertFrom-Json) }
function Write-Json([string]$Path,$Value) {
    [void][IO.Directory]::CreateDirectory((Split-Path $Path -Parent))
    [IO.File]::WriteAllText($Path,($Value | ConvertTo-Json -Depth 32),[Text.UTF8Encoding]::new($false))
}
function Assert-New([string]$Path) {
    Assert-Condition (-not (Test-Path -LiteralPath $Path)) ("Output already exists: {0}. Use a new RunId; no overwrite or automatic resume is performed." -f $Path)
}
function Assert-FileHash([string]$Path,[string]$Expected) {
    Assert-Condition ((Hash-File $Path) -eq $Expected.ToLowerInvariant()) ("SHA256 mismatch: {0}" -f $Path)
}
function Record-Artifact([string]$Path) {
    $script:artifacts.Add([pscustomobject]@{path=[IO.Path]::GetFullPath($Path);sha256=(Hash-File $Path)})
}
function Check-Map {
    Assert-Condition (Test-Path -LiteralPath $mapFile -PathType Leaf) ("Missing file map: {0}" -f $mapFile)
    $rows = @(Import-Csv -LiteralPath $mapFile)
    Assert-Condition ($rows.Count -gt 0) 'The file map is empty.'
    foreach ($column in @('clean_path','runtime_path','sha256','role')) {
        Assert-Condition ($rows[0].PSObject.Properties.Name -contains $column) ("Missing file-map column: {0}" -f $column)
    }
    $seenSource = @{}; $seenRuntime = @{}
    foreach ($row in $rows) {
        $sourcePath = Safe-Join $bundle $row.clean_path
        Assert-Condition (-not $seenSource.ContainsKey($sourcePath)) ("Duplicate clean_path: {0}" -f $row.clean_path)
        $seenSource[$sourcePath]=$true
        Assert-Condition ($row.sha256 -match '^[0-9a-fA-F]{64}$') ("Invalid SHA256: {0}" -f $row.clean_path)
        Assert-FileHash $sourcePath $row.sha256
        if (-not [string]::IsNullOrWhiteSpace($row.runtime_path)) {
            $destination = Safe-Join $run $row.runtime_path
            Assert-Condition (-not [string]::IsNullOrWhiteSpace($row.role)) ("Runtime file has no role: {0}" -f $row.clean_path)
            Assert-Condition (-not $seenRuntime.ContainsKey($destination)) ("Duplicate runtime_path: {0}" -f $row.runtime_path)
            Assert-Condition ($destination.Length -lt 250) ("Runtime path is too long; use a shorter -WorkRoot: {0}" -f $destination)
            # Results and accepted model snapshots must never seed a fresh scientific run.
            Assert-Condition ($row.runtime_path -notmatch '(?i)(^|/)results/') ("Historical results must have empty runtime_path: {0}" -f $row.clean_path)
            Assert-Condition ($row.runtime_path -notmatch '(?i)leach_econ_stage_input_treeage_20261025/models/') ("Accepted/current model snapshots must have empty runtime_path: {0}" -f $row.clean_path)
            $seenRuntime[$destination]=$true
        }
    }
    $required = @(
        'evaluation/0924_risk_fusion_recal/0.125risk_fusion_recal.rds',
        'evaluation/main_analysis_R0p125/screening_R0p125_results.rds','data_preparation/filter.R',
        "$projectRelative/data/native_qa_cases.csv",
        'evaluation/ce/parameter_sources/external_stage_parameters/lung_stage_distribution.csv',
        'evaluation/ce/parameter_sources/external_stage_parameters/lung_postdiagnosis_5y_death_cif.csv',
        'evaluation/ce/leach_econ_birthcohort_treeage_20261023/R/build_treeage_model.R',
        'evaluation/ce/leach_econ_birthcohort_treeage_20261023/scripts/treeage_cohort_batch.ps1',
        'evaluation/ce/leach_econ_birthcohort_treeage_20261023/methods/zhang_base_parameters.csv',
        'evaluation/ce/leach_econ_birthcohort_treeage_20261023/models/LEACH_birthcohort_native_calibrated_display_v2.trex',
        'evaluation/ce/leach_econ_refined_20261020/treeage/leach_13state_verification_template.trex'
    )
    foreach ($name in @('prepare_fullage_inputs','prepare_strategy_catalog','derive_occult_exit_treeage','build_stage_model','audit_stage_model','calibrate_stage_model','refine_integration_acceptance','make_age85_stop_model','make_profile_entry_model','make_native_bank_model','audit_native_vectors','audit_native_stage_outputs','summarize_stage_results','plot_stage_frontier')) {
        $required += "$projectRelative/R/$name.R"
    }
    foreach ($name in @('treeage_stage_cohort_batch','treeage_stage_verified_cohort_batch_v2','treeage_stage_verified_simulation_batch_v2','treeage_verified_io')) {
        $required += "$projectRelative/scripts/$name.ps1"
    }
    $required += @('dependencies/StatsVisual-Skill/scripts/setup_r_library.R','dependencies/StatsVisual-Skill/scripts/export_publication_figures.R','dependencies/StatsVisual-Skill/assets/styles/theme_registry.R')
    foreach ($path in $required) {
        Assert-Condition ($seenRuntime.ContainsKey((Safe-Join $run $path))) ("Required runtime dependency is not mapped: {0}" -f $path)
    }
    $longProbe = Join-Path $run ('q/n.execution_models/'+('a'*64)+'.trex')
    Assert-Condition ($longProbe.Length -lt 250) 'Native execution-model path would be too long. Select a shorter -WorkRoot.'
    return ,$rows
}
function Check-Software {
    foreach ($path in @($rExe,$psExe,$treeAgeExe)) { Assert-Condition (Test-Path -LiteralPath $path -PathType Leaf) ("Software executable is missing: {0}" -f $path) }
    # GetTypeFromProgID reads COM registration; it does not instantiate or contact TreeAge.
    $registered = $null -ne [Type]::GetTypeFromProgID('TreeAgeProOI.ApplicationObj')
    $paramsRegistered = $null -ne [Type]::GetTypeFromProgID('TreeAgeProOI.ParamsObj')
    Assert-Condition ($registered -and $paramsRegistered) 'TreeAge Object Interface is not registered.'
    $packageProbe = "p <- c('data.table','jsonlite','digest','survival','splines','xml2','ggplot2','ggpubr','ggrepel','scales','ragg','svglite','magick'); m <- p[!vapply(p,requireNamespace,logical(1),quietly=TRUE)]; if(length(m))stop(paste('Missing R packages:',paste(m,collapse=', '))); stopifnot(getRversion()==package_version('4.5.1')); cat(R.version.string,'\nAll required R packages available.\n')"
    $savedPreference = $ErrorActionPreference
    try {
        $ErrorActionPreference='Continue'
        $probeOutput = @(& $rExe --vanilla -e $packageProbe 2>&1)
        $probeExit=$LASTEXITCODE
    } finally { $ErrorActionPreference=$savedPreference }
    Assert-Condition ($probeExit -eq 0) ("R preflight failed: {0}" -f ($probeOutput -join [Environment]::NewLine))
    $processes = @(Get-CimInstance Win32_Process -Filter "Name='TreeAgePro.exe'" -ErrorAction SilentlyContinue | Select-Object ProcessId,ExecutablePath,CommandLine)
    return [pscustomobject]@{
        rscript=$rExe; powershell=$psExe; treeage_executable=$treeAgeExe
        r_probe=($probeOutput -join [Environment]::NewLine); r_probe_exit=$probeExit
        com_registered=$registered; com_params_registered=$paramsRegistered
        treeage_processes=$processes; native_version_verified=$false
        scope='Registration and process-command checks only. No COM object, license check, native version call, or simulation.'
    }
}
function Invoke-Program([string]$Executable,[string[]]$Arguments,[string]$Label,[bool]$Native=$false) {
    $index = $script:commands.Count+1
    $logPath=Join-Path $run ('logs/s{0:D2}_{1:D2}_{2}.log' -f $Step,$index,$Label)
    [void][IO.Directory]::CreateDirectory((Split-Path $logPath -Parent))
    $item=[ordered]@{label=$Label;executable=$Executable;arguments=$Arguments;working_directory=$ce;log=$logPath;native_analysis_requested=$Native;started_at=[DateTimeOffset]::Now.ToString('o');exit_code=$null}
    $script:commands.Add($item)
    $script:stageRecord.commands=@($script:commands.ToArray())
    Write-Json $script:stageFile $script:stageRecord
    Write-Output ("Running: {0}. Log: {1}" -f $Label,$logPath)
    $oldPreference=$ErrorActionPreference
    Push-Location -LiteralPath $ce
    try {
        $ErrorActionPreference='Continue'
        & $Executable @Arguments 2>&1 | Tee-Object -FilePath $logPath
        $exitCode=$LASTEXITCODE
    } finally { $ErrorActionPreference=$oldPreference; Pop-Location }
    $item.exit_code=$exitCode; $item.completed_at=[DateTimeOffset]::Now.ToString('o')
    $script:stageRecord.commands=@($script:commands.ToArray())
    Write-Json $script:stageFile $script:stageRecord
    Assert-Condition ($exitCode -eq 0) ("{0} failed (exit {1}). Inspect {2}; start a NEW RunId after resolving it." -f $Label,$exitCode,$logPath)
}
function Invoke-R([string]$Name,[string[]]$Arguments=@(),[bool]$Native=$false) {
    Invoke-Program $rExe (@('--vanilla',(Join-Path $project "R/$Name.R"))+$Arguments) $Name $Native
}
function Invoke-NativeTrials([string]$Model,[string]$Catalog,[string]$Output,[string]$Label) {
    Assert-New $Output
    Invoke-Program $psExe @('-NoProfile','-STA','-ExecutionPolicy','Bypass','-File',(Join-Path $project 'scripts/treeage_stage_verified_simulation_batch_v2.ps1'),'-MasterModelPath',$Model,'-StrategiesCsv',$Catalog,'-OutputDirectory',$Output,'-Mode','trials','-Trials','10000','-Seed','20253','-Threads','4') $Label $true
}
function Check-NativeBatch([string]$Directory,[string[]]$Ids,[string]$Model) {
    $manifestPath=Join-Path $Directory 'batch.manifest.json'
    $m=Read-Json $manifestPath
    Assert-Condition ($m.success -eq $true -and $m.cleanup_success -eq $true) 'Native batch or execution-model cleanup is incomplete.'
    Assert-Condition ($m.mode -eq 'trials' -and $m.trials -eq 10000 -and $m.samples -eq 0 -and $m.seed -eq 20253 -and $m.threads -eq 4) 'Native batch differs from the fixed run settings.'
    Assert-Condition ($m.treeage_version -eq $settings.treeage_version) 'Native TreeAge version differs from the verified 2022 build.'
    Assert-Condition ($m.requested_strategies -eq $Ids.Count -and @($m.completed_strategy_ids).Count -eq $Ids.Count) 'Native strategy count is incomplete.'
    Assert-Condition (@(Compare-Object -ReferenceObject ($Ids | Sort-Object) -DifferenceObject (@($m.completed_strategy_ids) | Sort-Object)).Count -eq 0) 'Completed strategies do not match the requested set.'
    Assert-FileHash $Model $m.source_model_sha256
    Assert-FileHash $m.model_path $m.model_sha256
    Assert-FileHash $m.strategies_csv $m.strategies_sha256
    Assert-FileHash $m.verification_helper_path $m.verification_helper_sha256
    $v=$m.native_loaded_model_verification
    Assert-Condition ($v.success -eq $true) 'Native loaded-model verification is missing or failed.'
    Assert-FileHash $v.path $v.sha256
    Assert-FileHash $v.root_path $v.root_sha256
    foreach ($id in $Ids) {
        $one=Read-Json (Join-Path $Directory ($id+'.manifest.json'))
        Assert-Condition ($one.success -eq $true -and $one.trials -eq 10000 -and $one.seed -eq 20253 -and $one.threads -eq 4) ("Strategy incomplete or mismatched: {0}" -f $id)
        Assert-FileHash $one.all_data_path $one.all_data_sha256
    }
    Record-Artifact $manifestPath
}
function New-AuditRoot([string]$Name) {
    $audit=Join-Path $run $Name
    Assert-New $audit
    [void][IO.Directory]::CreateDirectory((Join-Path $audit 'data'))
    [void][IO.Directory]::CreateDirectory((Join-Path $audit 'results'))
    foreach ($name in @('individual_profiles.csv','strategy_catalog.csv')) {
        Copy-Item -LiteralPath (Join-Path $project "data/$name") -Destination (Join-Path $audit "data/$name")
    }
    return $audit
}
function Check-NativeAudit([string]$AuditRoot,[int]$ExpectedStrategies) {
    $path=Join-Path $AuditRoot 'results/native_output_audit.json'; $qa=Read-Json $path
    Assert-Condition ($qa.success -eq $true -and $qa.cohort_QA_complete -eq $true -and $qa.production10000_complete -eq $true) 'Independent native-output QA has not fully passed.'
    Assert-Condition (@($qa.checks | Where-Object {$_.passed -ne $true}).Count -eq 0) 'A native-output check failed.'
    $counts=@(Import-Csv -LiteralPath (Join-Path $AuditRoot 'results/native_output_audit_strategy_counts.csv'))
    Assert-Condition ($counts.Count -eq $ExpectedStrategies) 'Independent audit covers the wrong number of strategies.'
    Record-Artifact $path
}
function Check-Bank([string]$Bank) {
    $m=Read-Json ($Bank+'.manifest.json')
    Assert-FileHash $Bank $m.output_sha256
    $s=$m.permitted_run
    Assert-Condition ($s.mode -eq 'trials' -and $s.trials -eq 10000 -and $s.samples -eq 0 -and $s.seed -eq 20253 -and $s.threads -eq 4 -and $s.psa_on -eq 0 -and $s.treeage_version -eq $settings.treeage_version -and $s.profile_n -eq 387931 -and $s.unique_cached_u -eq 10000) 'Bank constraints do not match this fixed first-order analysis.'
    Assert-FileHash $m.source_model $m.source_sha256
    Assert-FileHash $m.source_profiles $m.source_profiles_sha256
    Assert-FileHash $m.reference_native_data $m.reference_data_sha256
}

$priorLib=$env:R_LIBS_USER; $priorGraphics=$env:R_MEDICAL_GRAPHICS_SKILL
$localLibrary=Join-Path $env:USERPROFILE '.codex/.r-medical-graphics-library'
if (Test-Path -LiteralPath $localLibrary -PathType Container) { $env:R_LIBS_USER=$localLibrary }
$lock=$null; $lockPath=Join-Path $WorkRoot '.pipeline.lock'; $stageStarted=$false
$script:commands=[Collections.Generic.List[object]]::new()
$script:artifacts=[Collections.Generic.List[object]]::new()
try {
    # Configuration is frozen by this wrapper; scientific parameter values stay
    # inside the hash-verified original scripts and mapped source tables.
    $settingsText=$settings | ConvertTo-Json -Depth 8 -Compress
    $map=Check-Map
    $mapSha=Hash-File $mapFile; $runnerSha=Hash-File $PSCommandPath
    $software=Check-Software
    if ($Step -eq 0) {
        $preflightFile=Join-Path $WorkRoot ('_preflight/{0}_{1}.json' -f $RunId,(Get-Date -Format 'yyyyMMdd_HHmmss_fff'))
        Write-Json $preflightFile ([ordered]@{success=$true;stage=0;files_checked=$map.Count;runtime_files=@($map | Where-Object {-not [string]::IsNullOrWhiteSpace($_.runtime_path)}).Count;file_map_sha256=$mapSha;runner_sha256=$runnerSha;settings=$settings;software=$software;native_execution=$false;checked_at=[DateTimeOffset]::Now.ToString('o')})
        Write-Output ("Preflight PASS. No TreeAge call. Report: {0}" -f $preflightFile)
        return
    }
    # One pipeline at a time. This does not inspect or interrupt any other app job.
    [void][IO.Directory]::CreateDirectory($WorkRoot)
    try { $lock=[IO.File]::Open($lockPath,[IO.FileMode]::CreateNew,[IO.FileAccess]::ReadWrite,[IO.FileShare]::None) }
    catch { throw ("Pipeline lock exists: {0}. Check whether another run is active; this wrapper will not remove an unknown lock." -f $lockPath) }
    $lockBytes=[Text.Encoding]::UTF8.GetBytes(("pid={0};run={1};step={2}" -f $PID,$run,$Step));$lock.Write($lockBytes,0,$lockBytes.Length);$lock.Flush()
    $contextPath=Join-Path $run 'run_context.json'
    if ($Step -eq 1) {
        Assert-New $run
        [void][IO.Directory]::CreateDirectory((Join-Path $run 'stages'))
        Write-Json $contextPath ([ordered]@{run=$run;bundle=$bundle;file_map_sha256=$mapSha;runner_sha256=$runnerSha;settings=$settings;settings_json=$settingsText;created_at=[DateTimeOffset]::Now.ToString('o')})
        Write-Json (Join-Path $run 'stages/step00_preflight.json') ([ordered]@{success=$true;stage=0;files_checked=$map.Count;file_map_sha256=$mapSha;software=$software;native_execution=$false})
    } else {
        Assert-Condition (Test-Path -LiteralPath $contextPath -PathType Leaf) 'This run has not been prepared. Execute Step 1 with a new RunId.'
        $context=Read-Json $contextPath
        Assert-Condition ($context.run -eq $run -and $context.bundle -eq $bundle -and $context.file_map_sha256 -eq $mapSha -and $context.runner_sha256 -eq $runnerSha -and $context.settings_json -ceq $settingsText) 'Run location, mapped source, wrapper, or settings changed. Use a new RunId.'
        for ($previous=1;$previous -lt $Step;$previous++) {
            $previousPath=Join-Path $run ('stages/step{0:D2}.json' -f $previous)
            Assert-Condition (Test-Path -LiteralPath $previousPath -PathType Leaf) ("Step {0} is missing." -f $previous)
            $p=Read-Json $previousPath
            Assert-Condition ($p.success -eq $true) ("Step {0} has not passed. Use a new RunId after a failed stage." -f $previous)
            foreach ($artifact in @($p.artifacts)) { Assert-FileHash $artifact.path $artifact.sha256 }
        }
        foreach ($row in $map) {
            if (-not [string]::IsNullOrWhiteSpace($row.runtime_path)) { Assert-FileHash (Safe-Join $run $row.runtime_path) $row.sha256 }
        }
    }
    $script:stageFile=Join-Path $run ('stages/step{0:D2}.json' -f $Step)
    Assert-New $script:stageFile
    $script:stageRecord=[ordered]@{success=$false;status='RUNNING';stage=$Step;name=$stepNames[$Step];run=$run;file_map_sha256=$mapSha;wrapper_sha256=$runnerSha;settings=$settings;started_at=[DateTimeOffset]::Now.ToString('o');commands=@();artifacts=@();error=$null}
    Write-Json $script:stageFile $script:stageRecord; $stageStarted=$true
    if ($Step -eq 1) {
        foreach ($row in $map) {
            if ([string]::IsNullOrWhiteSpace($row.runtime_path)) { continue }
            $destination=Safe-Join $run $row.runtime_path
            [void][IO.Directory]::CreateDirectory((Split-Path $destination -Parent))
            Assert-New $destination
            Copy-Item -LiteralPath (Safe-Join $bundle $row.clean_path) -Destination $destination
            Assert-FileHash $destination $row.sha256
        }
        [void][IO.Directory]::CreateDirectory((Join-Path $project 'results'))
        [void][IO.Directory]::CreateDirectory((Join-Path $project 'models'))
    }
    $env:R_MEDICAL_GRAPHICS_SKILL=Join-Path $run 'dependencies/StatsVisual-Skill'
    if ($Step -in @(3,5,6,7)) {
        Assert-Condition (@($software.treeage_processes).Count -gt 0) 'TreeAge is not running. Start the licensed application before a native stage.'
        Write-Output 'Native stage: use the TreeAge interface exclusively until this command finishes. The wrapper never restarts TreeAge.'
    }
    $catalog=Join-Path $project 'data/strategy_catalog.csv'
    $profileEntry=Join-Path $project 'models/LEACH_stage_input_calibrated_profile_entry_v1.trex'
    $bank=Join-Path $project 'models/LEACH_stage_input_native_bank10000_v1.trex'
    $qaPrefix=Join-Path $run 'q/n'
    $reference=Join-Path $run 'r'; $bankReference=Join-Path $run 'b'; $production=Join-Path $run 'n'
    switch ($Step) {
        1 {
            Invoke-R 'prepare_fullage_inputs'
            $path=Join-Path $project 'data/input_manifest.json';$m=Read-Json $path
            Assert-Condition ($m.status -eq 'PASS_fullage_profiles_and_statistical_inputs_only' -and $m.cohort.N -eq 387931 -and $m.config.administrative_cutoff -eq '2024-12-31' -and $m.config.baseline_age_min -eq 18 -and $m.config.baseline_age_upper_exclusive -eq 85 -and $m.config.risk_or_eligibility_updated_after_baseline -eq $false) 'Input manifest does not match the fixed source and study settings.'
            Assert-FileHash $m.source.path $m.source.sha256
            Assert-FileHash $m.locked_NNS.path $m.locked_NNS.sha256
            Record-Artifact $path
            foreach ($output in $m.output_files) { $f=Join-Path $project ('data/'+$output.file);Assert-FileHash $f $output.sha256;Record-Artifact $f }
        }
        2 {
            Invoke-R 'prepare_strategy_catalog'
            $path=Join-Path $project 'data/strategy_catalog_manifest.json';$m=Read-Json $path
            Assert-Condition ($m.status -eq 'PASS_strategy_catalog_and_observed_baseline_counts_only' -and $m.summary.strategies -eq 140 -and $m.summary.cohort_n -eq 387931) 'Strategy catalog manifest failed.'
            Assert-FileHash $catalog $m.outputs.strategy_catalog.sha256
            Assert-FileHash $m.outputs.eligibility_counts.path $m.outputs.eligibility_counts.sha256
            Record-Artifact $path;Record-Artifact $catalog;Record-Artifact $m.outputs.eligibility_counts.path
        }
        3 {
            Assert-New (Join-Path $project 'results/occult_exit_derivation')
            Invoke-R 'derive_occult_exit_treeage' @() $true
            $path=Join-Path $project 'results/occult_exit_derivation/derivation.json';$m=Read-Json $path
            Assert-Condition ($m.success -eq $true) 'Occult exit derivation failed.'
            $native=Read-Json (Join-Path $project 'results/occult_exit_derivation/native.manifest.json')
            Assert-Condition ($native.success -eq $true) 'S9 native cohort failed.'
            Record-Artifact $path;Record-Artifact (Join-Path $project 'data/occult_exit_parameters.csv')
        }
        4 {
            Invoke-R 'build_stage_model' @($project)
            Invoke-R 'audit_stage_model' @($project)
            $path=Join-Path $project 'results/model_static_audit.json';$m=Read-Json $path
            Assert-Condition ($m.success -eq $true) 'Static model QA failed.'
            Record-Artifact $path
            foreach ($name in @('LEACH_stage_input_uncalibrated_v1.trex','LEACH_stage_input_calibration_uncalibrated_v1.trex','stage_model_build_manifest.json')) { Record-Artifact (Join-Path $project "models/$name") }
        }
        5 {
            Assert-New (Join-Path $project 'results/calibration_manifest.json')
            $tag='run_'+$RunId+'_'+(Get-Date -Format 'yyyyMMddHHmmss')
            Invoke-R 'calibrate_stage_model' @($tag) $true
            $refinement=Join-Path $run 'f';Assert-New $refinement
            Invoke-R 'refine_integration_acceptance' @($project,('--work='+$refinement)) $true
            $path=Join-Path $project 'results/calibration_manifest.json';$m=Read-Json $path
            Assert-Condition ($m.success -eq $true -and $m.integration_refinement.success -eq $true -and $m.integration_refinement.postdiagnosis_refit -eq $true) 'Final calibration/refinement has not passed.'
            $five=@(Import-Csv -LiteralPath $m.integration_refinement.convergence_csv | Where-Object {[double]$_.time_years -eq 5})
            Assert-Condition ($five.Count -eq 11 -and @($five | Where-Object {$_.precision_pass -ne 'TRUE' -or $_.fit_pass -ne 'TRUE'}).Count -eq 0) 'Five-year integration precision or fit criteria failed.'
            for ($i=0;$i -lt @($m.integration_refinement.model_paths).Count;$i++) { Assert-FileHash $m.integration_refinement.model_paths[$i] $m.integration_refinement.model_sha256[$i] }
            Record-Artifact $path;Record-Artifact $m.integration_refinement.convergence_csv
            foreach ($name in @('calibration_age_CIF.csv','calibration_postdiagnosis_CIF.csv')) { Record-Artifact (Join-Path $project "results/$name") }
            foreach ($name in @('calibrated_age_scales.csv','calibrated_postdiagnosis_hazards.csv')) { Record-Artifact (Join-Path $project "data/$name") }
            foreach ($p in $m.integration_refinement.model_paths) { Record-Artifact $p }
        }
        6 {
            Invoke-R 'make_age85_stop_model' @("--project=$project")
            Invoke-R 'make_profile_entry_model' @("--project=$project")
            [xml]$model=Get-Content -LiteralPath $profileEntry -Raw
            Assert-Condition ([int]$model.SelectSingleNode('//*[local-name()="Preference"][@Name="generatorSeed"]').Value -eq 20253) 'Full source model seed preference must already equal 20253.'
            $model=$null
            Assert-New (Split-Path $qaPrefix -Parent)
            Invoke-Program $psExe @('-NoProfile','-STA','-ExecutionPolicy','Bypass','-File',(Join-Path $project 'scripts/treeage_stage_verified_cohort_batch_v2.ps1'),'-MasterModelPath',$profileEntry,'-CasesCsv',(Join-Path $project 'data/native_qa_cases.csv'),'-OutPrefix',$qaPrefix,'-PayoffSets','1,2,3,4,5,6,7,8,9','-AnalysisNodeId','StageModelRoot','-SaveLastRptx') 'native_cohort13' $true
            $qm=Read-Json ($qaPrefix+'.manifest.json')
            Assert-Condition ($qm.success -eq $true -and $qm.cleanup_success -eq $true -and $qm.completed_cases -eq 13 -and $qm.treeage_version -eq $settings.treeage_version) 'Native production-formula cohort QA is incomplete or version differs.'
            Record-Artifact ($qaPrefix+'.manifest.json')
            $rows=@(Import-Csv -LiteralPath $catalog);$selected=@()
            foreach ($id in $settings.reference_strategy_ids) {
                $one=@($rows | Where-Object {$_.strategy_id -eq $id});Assert-Condition ($one.Count -eq 1) ("Missing reference strategy: {0}" -f $id);$selected+=$one[0]
            }
            $referenceCsv=Join-Path $run 'ref.csv';Assert-New $referenceCsv
            $selected | Export-Csv -LiteralPath $referenceCsv -NoTypeInformation -Encoding UTF8
            Invoke-NativeTrials $profileEntry $referenceCsv $reference 'full_reference3'
            Check-NativeBatch $reference $settings.reference_strategy_ids $profileEntry
            Invoke-R 'make_native_bank_model' @("--project=$project","--source=$profileEntry","--reference=$reference","--output=$bank")
            Check-Bank $bank
            Invoke-NativeTrials $bank $referenceCsv $bankReference 'bank_reference3'
            Check-NativeBatch $bankReference $settings.reference_strategy_ids $bank
            $equivalence=Join-Path $run 'eq'
            Invoke-R 'audit_native_vectors' @("--left=$reference","--right=$bankReference","--output=$equivalence")
            $path=Join-Path $equivalence 'vector_comparison_manifest.json';$eq=Read-Json $path
            Assert-Condition ($eq.equivalence_pass -eq $true -and $eq.profiles_exact -eq $true -and $eq.all_vectors_exact -eq $true -and $eq.same_seed -eq $true -and $eq.same_threads -eq $true) 'Three-strategy native bank vectors are not exactly equal.'
            $audit=New-AuditRoot 'a6'
            Invoke-R 'audit_native_stage_outputs' @($audit,$qaPrefix,$bankReference)
            Check-NativeAudit $audit 3
            $script:stageRecord.validation_scope='13 native cohort scenarios plus exactly THREE native full-table/bank strategies, 10000 paired trials each. This is not the historical seven-strategy audit and not the complete 140-strategy analysis.'
            Record-Artifact $path;Record-Artifact $bank;Record-Artifact ($bank+'.manifest.json');Record-Artifact $referenceCsv;Record-Artifact $profileEntry
        }
        7 {
            Check-Bank $bank
            $ids=@((Import-Csv -LiteralPath $catalog).strategy_id)
            Assert-Condition ($ids.Count -eq 140 -and @($ids | Select-Object -Unique).Count -eq 140) 'Expected exactly 140 distinct strategies.'
            Invoke-NativeTrials $bank $catalog $production 'formal140'
            Check-NativeBatch $production $ids $bank
            $audit=New-AuditRoot 'a7'
            Invoke-R 'audit_native_stage_outputs' @($audit,$qaPrefix,$production)
            Check-NativeAudit $audit 140
            $script:stageRecord.validation_scope='All 140 catalog strategies, 10000 native first-order trials each, fixed seed/threads; paired source profiles and independent outcome checks passed.'
        }
        8 {
            $summary=Join-Path $run 'summary';Assert-New $summary
            Invoke-R 'summarize_stage_results' @('--input-dir',$production,'--output-dir',$summary,'--runner-path',(Join-Path $project 'scripts/treeage_stage_verified_simulation_batch_v2.ps1'),'--lambda','25482')
            $path=Join-Path $summary 'stage_summary_manifest.json';$m=Read-Json $path
            Assert-Condition ($m.formal_complete -eq $true) 'Summary is not formally complete.'
            Assert-New (Join-Path $project 'figures/stage_individual_efficiency_frontier_QA.json')
            Invoke-R 'plot_stage_frontier' @('--project',$project,'--summary-dir',$summary)
            $figureQa=Join-Path $project 'figures/stage_individual_efficiency_frontier_QA.json';$f=Read-Json $figureQa
            Assert-Condition ($f.status -in @('scripted_checks_passed_visual_review_pending','passed') -and $f.style -eq 'general') 'Frontier scripted figure QA did not pass.'
            foreach ($checkName in @('complete_native_summary','source_hashes_verified','single_panel','frontier_coordinates_verified','frontier_recomputed_for_displayed_set','no_NNS_or_stop75_in_svg','all_formats_nonempty','svg_editable_text','svg_without_embedded_bitmap','web_under1MB')) {
                Assert-Condition ($f.checks.$checkName -eq $true) ("Figure automated check failed: {0}" -f $checkName)
            }
            Assert-FileHash $path $f.source_summary_manifest.sha256
            foreach ($output in $f.outputs) { Assert-FileHash $output.path $output.sha256; Record-Artifact $output.path }
            $script:stageRecord.figure_automated_checks_complete=$true
            $script:stageRecord.figure_visual_review_completed=($f.checks.visual_review_completed -eq $true)
            if (-not $script:stageRecord.figure_visual_review_completed) {
                Write-Output ("Figure exports and automated checks passed. Inspect labels and margins in: {0}. Visual review remains pending." -f (Join-Path $project 'figures'))
            }
            Record-Artifact $path;Record-Artifact $figureQa
            foreach ($output in $m.outputs) { $p=Join-Path $summary $output.file;Assert-FileHash $p $output.sha256;Record-Artifact $p }
        }
    }
    $script:stageRecord.success=$true;$script:stageRecord.status='PASS'
    $script:stageRecord.completed_at=[DateTimeOffset]::Now.ToString('o')
    $script:stageRecord.artifacts=@($script:artifacts.ToArray())
    Write-Json $script:stageFile $script:stageRecord
    Write-Output ("Step {0} PASS. Evidence: {1}" -f $Step,$script:stageFile)
    if ($Step -lt 8) { Write-Output ("Next: .\run_step.ps1 -Step {0} -RunId {1} -WorkRoot '{2}' -Execute" -f ($Step+1),$RunId,$WorkRoot) }
} catch {
    if ($stageStarted) {
        $script:stageRecord.success=$false;$script:stageRecord.status='FAILED'
        $script:stageRecord.error=$_.Exception.Message;$script:stageRecord.completed_at=[DateTimeOffset]::Now.ToString('o')
        $script:stageRecord.artifacts=@($script:artifacts.ToArray())
        Write-Json $script:stageFile $script:stageRecord
    }
    throw
} finally {
    $env:R_LIBS_USER=$priorLib;$env:R_MEDICAL_GRAPHICS_SKILL=$priorGraphics
    if ($null -ne $lock) {
        $lock.Dispose()
        # Delete only the exact lock file created by this process; never a run.
        Remove-Item -LiteralPath $lockPath -Force
    }
}
