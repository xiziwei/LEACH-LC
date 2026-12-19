# Official-API input verification helpers. Dot-source only; this file never
# connects to COM or starts an analysis by itself.
function Get-TreeAgeInputSha256([string]$Path){
    $algorithm=[Security.Cryptography.SHA256]::Create();$stream=[IO.File]::OpenRead($Path)
    try{return ([BitConverter]::ToString($algorithm.ComputeHash($stream))).Replace('-','').ToLowerInvariant()}
    finally{$stream.Dispose();$algorithm.Dispose()}
}
function New-TreeAgeExecutionCopy([string]$InputPath,[string]$Directory){
    $InputPath=[IO.Path]::GetFullPath($InputPath);$Directory=[IO.Path]::GetFullPath($Directory)
    [void][IO.Directory]::CreateDirectory($Directory)
    $hash=Get-TreeAgeInputSha256 $InputPath
    $target=Join-Path $Directory ($hash+'.trex')
    if(Test-Path -LiteralPath $target){
        if((Get-TreeAgeInputSha256 $target) -ne $hash){throw 'Content-addressed execution copy has been modified.'}
    }else{[IO.File]::Copy($InputPath,$target,$false)}
    if((Get-TreeAgeInputSha256 $target) -ne $hash -or (Get-TreeAgeInputSha256 $InputPath) -ne $hash){throw 'Model changed during execution-copy preparation.'}
    return [pscustomobject]@{path=$target;sha256=$hash;input_path=$InputPath;input_sha256=$hash;
        rule='Native getTree uses a per-output-directory immutable filename derived from final model bytes, including seed.'}
}
function Test-TreeAgeExpressionEqual([string]$Expected,[string]$Observed){
    if($Expected -ceq $Observed){return $true}
    # Native display may normalize whitespace or numeric literal formatting.
    # Do not alter quoted literal content when comparing expressions.
    if($Expected -notmatch '["'']' -and $Observed -notmatch '["'']'){
        if(($Expected -replace '\s+','').ToLowerInvariant() -ceq ($Observed -replace '\s+','').ToLowerInvariant()){return $true}
    }
    $a=0.0;$b=0.0
    if([double]::TryParse($Expected,[Globalization.NumberStyles]::Float,[Globalization.CultureInfo]::InvariantCulture,[ref]$a) -and
       [double]::TryParse($Observed,[Globalization.NumberStyles]::Float,[Globalization.CultureInfo]::InvariantCulture,[ref]$b)){
        return ($a -eq $b -and -not [double]::IsNaN($a) -and -not [double]::IsInfinity($a))
    }
    return $false
}
function Assert-TreeAgeRootDefinitions($Tree,$ExpectedDefinitions,[string]$ExpectedRootId,[string]$AuditPath){
    $node=$Tree.getRoot();$actualRootId=[string]$node.getNameId()
    if($actualRootId -cne $ExpectedRootId){throw "Native root ID differs: expected $ExpectedRootId, observed $actualRootId"}
    $rows=[Collections.Generic.List[object]]::new();$mismatch=[Collections.Generic.List[string]]::new()
    foreach($name in $ExpectedDefinitions.Keys){
        $definition=$node.getVariableDefinition([string]$name)
        if($null -eq $definition){$observed=$null;$match=$false}else{
            $observed=[string]$definition.getValue();$match=Test-TreeAgeExpressionEqual ([string]$ExpectedDefinitions[$name]) $observed
        }
        $rows.Add([pscustomobject]@{variable=[string]$name;expected=[string]$ExpectedDefinitions[$name];observed=$observed;matched=$match})
        if(-not $match){$mismatch.Add([string]$name)}
    }
    $audit=[ordered]@{success=($mismatch.Count -eq 0);root_name_id=$actualRootId;definition_count=$rows.Count;
        mismatched_variables=$mismatch.ToArray();definitions=$rows.ToArray();verified_at=[DateTimeOffset]::Now.ToString('o');
        method='Native Node.getVariableDefinition(name).getValue() after getTree and, when requested, after overrides; not values inferred from disk SHA.'}
    if($AuditPath){$audit | ConvertTo-Json -Depth 8 | Set-Content -LiteralPath $AuditPath -Encoding UTF8}
    if($mismatch.Count){throw ('Loaded native root expressions differ from intended definitions: '+($mismatch -join ', '))}
    return [pscustomobject]$audit
}
function Assert-TreeAgeLoadedModel($Tree,[xml]$ModelXml,[string]$ExecutionPath,[string]$AuditPrefix){
    $expectedPath=[IO.Path]::GetFullPath($ExecutionPath)
    $nativePath=[IO.Path]::GetFullPath([string]$Tree.getFileName())
    if(-not [string]::Equals($expectedPath,$nativePath,[StringComparison]::OrdinalIgnoreCase)){throw "Native object filename differs from execution copy: $nativePath"}
    $treeXml=$ModelXml.SelectSingleNode('/*[local-name()="XMI"]/*[local-name()="Tree"]')
    $rootXml=$treeXml.SelectSingleNode('./*[local-name()="Node"][1]')
    $expected=[ordered]@{}
    foreach($d in $rootXml.SelectNodes('./*[local-name()="Definition"]')){$expected[[string]$d.Variable]=[string]$d.Value}
    $rootAuditPath=$AuditPrefix+'.root_definitions.json'
    $rootAudit=Assert-TreeAgeRootDefinitions $Tree $expected ([string]$rootXml.NameID) $rootAuditPath
    $nodeRows=[Collections.Generic.List[object]]::new()
    # Verify every named clinical node's identity, branch count and probability
    # expression using official getters. Markov rewards lack a direct getter
    # in the installed public Node API; do not claim native readback of them.
    $nodes=@($rootXml)+@($rootXml.SelectNodes('.//*[local-name()="Node"]'))
    foreach($x in $nodes){
        $id=[string]$x.NameID;$n=$Tree.getNodeById($id)
        if($null -eq $n -or -not $n.isValid() -or [string]$n.getNameId() -cne $id){throw "Native node missing or wrong: $id"}
        $expectedBranches=@($x.SelectNodes('./*[local-name()="Node"]')).Count;$observedBranches=[int]$n.getBranchesNumber()
        if($expectedBranches -ne $observedBranches){throw "Native branch count differs at $id"}
        $prob=$x.SelectSingleNode('./*[local-name()="Prob"]');$observedProbability=$null
        if($null -ne $prob){$observedProbability=[string]$n.getProbability();if(-not(Test-TreeAgeExpressionEqual ([string]$prob.Value) $observedProbability)){throw "Native probability expression differs at $id"}}
        $nodeRows.Add([pscustomobject]@{node_id=$id;branches=$observedBranches;probability=$observedProbability})
    }
    $tableRows=[Collections.Generic.List[object]]::new()
    foreach($x in $treeXml.SelectNodes('./*[local-name()="Table"]')){
        $name=[string]$x.NameID;$sourceRows=$x.SelectNodes('./*[local-name()="Row"]');$small=($sourceRows.Count -le 2000)
        $native=$Tree.getTable($name,$small)
        if($null -eq $native -or [string]$native.getName() -ine $name){throw "Native table missing: $name"}
        if([int]$native.getColumnsCount() -ne [int]$x.ColumnsCount){throw "Native table column count differs: $name"}
        $record=[ordered]@{table=$name;columns=[int]$native.getColumnsCount();source_rows=$sourceRows.Count;
            native_lookup_method=[int]$native.getLookupMethod();full_native_rows_verified=$false;maximum_absolute_value_difference=$null}
        if($small){
            $nativeRows=@($native.getRows());if($nativeRows.Count -ne $sourceRows.Count){throw "Native row count differs: $name"}
            $maxDifference=0.0
            for($r=0;$r -lt $sourceRows.Count;$r++){
                $expectedIndex=[double]::Parse([string]$sourceRows[$r].Index,[Globalization.CultureInfo]::InvariantCulture)
                if([double]$nativeRows[$r].getIndex() -ne $expectedIndex){throw "Native table index differs: $name row $r"}
                $values=@($nativeRows[$r].getValues());$wanted=([string]$sourceRows[$r].Values).Trim() -split '\s+'
                if($values.Count -ne $wanted.Count){throw "Native table value count differs: $name row $r"}
                for($c=0;$c -lt $values.Count;$c++){
                    $v=[double]::Parse($wanted[$c],[Globalization.CultureInfo]::InvariantCulture);$actual=[double]$values[$c]
                    if([double]::IsNaN($actual) -or [double]::IsInfinity($actual) -or [double]::IsNaN($v) -or [double]::IsInfinity($v)){throw "Native/source table has non-finite value: $name row $r column $c"}
                    $error=[math]::Abs($actual-$v);$maxDifference=[math]::Max($maxDifference,$error)
                    if($error -gt 1e-14*[math]::Max(1,[math]::Abs($v))){throw "Native table value differs: $name row $r column $c"}
                }
            }
            $record.full_native_rows_verified=$true;$record.maximum_absolute_value_difference=$maxDifference
        }else{$record.large_table_validation='Metadata here; actual sampled row IDs and attributes must independently match source individual_profiles.csv in the R result audit. No claim that all387931 rows were read back.'}
        $tableRows.Add([pscustomobject]$record)
    }
    $distributionRows=[Collections.Generic.List[object]]::new()
    $nativeDistributions=@($Tree.getDistributions());$expectedDistributions=@($treeXml.SelectNodes('./*[local-name()="Distribution"]'))
    if($nativeDistributions.Count -ne $expectedDistributions.Count){throw 'Native distribution count differs.'}
    foreach($x in $expectedDistributions){
        $name=[string]$x.NameID;$found=@($nativeDistributions | Where-Object {[string]$_.getName() -ieq $name})
        if($found.Count -ne 1){throw "Native distribution missing or duplicated: $name"}
        $d=$found[0];if([int]$d.getIndex() -ne [int]$x.Index -or [string]$d.getTypeLiteral() -ine [string]$x.Type){throw "Native distribution index/type differs: $name"}
        $parameterStatus='not_read';$parameterError=$null;$used=[ordered]@{}
        try{
            $map=$d.getParametersMap()
            foreach($p in $x.SelectNodes('./*[local-name()="Parameter"]')){$value=[string]$map.get([string]$p.Name);$used[[string]$p.Name]=$value;if(-not(Test-TreeAgeExpressionEqual ([string]$p.Value) $value)){throw "Parameter mismatch $($p.Name)"}}
            $parameterStatus='all_parameters_match'
        }catch{
            # Some COM builds do not marshal java.util.Map. Keep that explicit;
            # native raw distribution output remains required for PSA audit.
            if($_.Exception.Message -match 'Parameter mismatch'){throw "Native distribution $name $($_.Exception.Message)"}
            $parameterStatus='getter_not_available_via_this_COM_bridge';$parameterError=$_.Exception.Message
        }
        $distributionRows.Add([pscustomobject]@{distribution=$name;index=[int]$d.getIndex();type=[string]$d.getTypeLiteral();
            native_sampling_rate=[int]$d.getSamplingRate();source_sampling_rate=[string]$x.SamplingRate;
            parameter_readback_status=$parameterStatus;parameters=$used;parameter_readback_error=$parameterError})
    }
    $audit=[ordered]@{success=$true;execution_path=$expectedPath;execution_sha256=(Get-TreeAgeInputSha256 $expectedPath);
        native_filename=$nativePath;root_definitions_path=$rootAuditPath;root_definitions_sha256=(Get-TreeAgeInputSha256 $rootAuditPath);
        root_definition_count=$rootAudit.definition_count;nodes=$nodeRows.ToArray();tables=$tableRows.ToArray();distributions=$distributionRows.ToArray();
        native_reward_expression_readback=$false;native_large_profile_table_complete_readback=$false;
        evidence_scope='Content-addressed execution path plus native root definitions, node identities/branch counts/probabilities, table metadata and complete small tables, distribution identities/types and available parameter getters. Large person table additionally requires source-profile audit; clinical reward getters unavailable in public Node API.';
        verified_at=[DateTimeOffset]::Now.ToString('o')}
    $path=$AuditPrefix+'.loaded_model.json';$audit | ConvertTo-Json -Depth 12 | Set-Content -LiteralPath $path -Encoding UTF8
    return [pscustomobject]@{path=$path;sha256=(Get-TreeAgeInputSha256 $path);root_path=$rootAuditPath;root_sha256=(Get-TreeAgeInputSha256 $rootAuditPath);success=$true}
}
