function Run = IT2_TF_03_permutation_SLST_onset(inputFile,finalRoot)
% Permutación de sensibilidad con parámetros del test principal; necesita su fuente para trazabilidad.
% Study inputs and generated outputs are not distributed with this code.

if nargin < 2 || isempty(finalRoot)
    finalRoot = slst_path('final');
end
finalRoot = char(finalRoot);
assert(nargin >= 1 && ~isempty(inputFile), 'Pass the approved full-run file explicitly.');
inputFile = char(inputFile);
originalScript = fullfile(fileparts(fileparts(mfilename('fullpath'))),'emg', ...
    'PASO_EMG_TF_03_permutation_cluster_markerlocked_canonico.m');
assert(isfile(inputFile), 'Accepted FULL reconstruction not found: %s',inputFile);
assert(isfile(originalScript), 'Original test source not found: %s',originalScript);
assert(exist('bwconncomp','file') == 2, ...
    'Image Processing Toolbox bwconncomp is required, as in the original test.');

Parameters = struct();
Parameters.nPerm = 5000;
Parameters.tThreshold = 1.8;
Parameters.minClusterPixels = 5;
Parameters.alpha = 0.05;
Parameters.searchFrequency_Hz = [20 200];
Parameters.searchTime_s = [0 3];
Parameters.connectivity = 4;
Parameters.rngSeed = 20260830;
Parameters.rngAlgorithm = 'twister';
Parameters.contrast = 'B3-B2; between contrast = anesthesia minus placebo of participant changes';
Parameters.reference = 'individual-trial SLST_onset before participant-block averaging';
Parameters.baseline = 'unchanged -1.0 to -0.4 s relative to INSTRUCTION';
Parameters.primaryP = 'pBilateralFWER';
Parameters.diagnosticP = 'pHistoricalSignSpecific is stored for traceability ONLY, not primary inference';
Parameters.correction = 'maximum cluster mass over full search and BOTH signs within each test';
Parameters.acrossTestCorrection = 'none jointly across the six tests or analysis versions';
Parameters.tests = {'TA within anesthesia','TA within placebo','TA between anesthesia-placebo', ...
    'GM within anesthesia','GM within placebo','GM between anesthesia-placebo'};
Parameters.primaryContrast = 'TA between anesthesia-placebo B3-B2 change';
Parameters.originalSearch = '20-200 Hz, 0-4 s relative to instruction';
Parameters.changeFromOriginal = '0-3 s relative to each trial SLST_onset; B3-B2 computed directly without B1';
Parameters.status = 'post-hoc sensitivity; same participants, not independent confirmation';
Parameters.NoPlots = true;
localSelfTests();

fprintf('\n=== IT2: CLUSTER PERMUTATION, SLST_ONSET ===\n');
fprintf('Input: %s\n',inputFile);
fprintf('Search: 20-200 Hz, 0-3 s from SLST_onset.\n');
fprintf('Baseline: original pre-INSTRUCTION interval; NOT pre-onset.\n');
fprintf('5000 permutations | |t|>1.8 | min 5 pixels | connectivity 4.\n');
fprintf('PRIMARY inference: max mass over both signs (pBilateralFWER).\n');
fprintf('Six tests, participant-level observations, no joint six-test correction.\n');
fprintf('No plots, no original ROI reuse. Loading FULL reconstruction...\n');
Loaded = load(inputFile,'tf_emg_final','Metadata','QC');
assert(all(isfield(Loaded,{'tf_emg_final','Metadata','QC'})), ...
    'Input reconstruction is incomplete.');
tfData = Loaded.tf_emg_final;
InputMetadata = Loaded.Metadata;
InputQC = Loaded.QC;
clear Loaded;
localValidateInput(InputMetadata,InputQC);
subjects = slst_tf_participant_keys(tfData, {'B2','B3'});
assert(numel(subjects) == 27, 'FULL analysis requires exactly 27 subjects.');
muscles = {'TA','GM'};
Contrasts = struct();
qcRows = cell(0,10);

for im = 1:2
    muscle = muscles{im};
    frexReference = [];
    timesReference = [];
    dataSearch = [];
    groups = strings(numel(subjects),1);
    for isub = 1:numel(subjects)
        subject = subjects{isub};
        B2 = localValidatedMap(tfData,subject,'B2',muscle);
        B3 = localValidatedMap(tfData,subject,'B3',muscle);
        assert(isequal(B2.frex,B3.frex) && isequal(B2.times,B3.times), ...
            '%s-%s: B2/B3 grids differ.',subject,muscle);
        if isempty(frexReference)
            frexReference = double(B2.frex(:)');
            timesReference = double(B2.times(:)');
        else
            assert(isequal(frexReference,double(B2.frex(:)')) && ...
                isequal(timesReference,double(B2.times(:)')), ...
                '%s-%s: participant grids differ.',subject,muscle);
        end
        group = lower(string(B2.group));
        assert(group == lower(string(B3.group)) && ...
            any(group == ["anestesia","placebo"]), 'Group metadata mismatch.');
        groups(isub) = group;
        delta = double(B3.tf_dB)-double(B2.tf_dB);
        fmask = frexReference >= 20 & frexReference <= 200;
        tmask = timesReference >= 0 & timesReference <= 3;
        if isempty(dataSearch)
            dataSearch = zeros(sum(fmask),sum(tmask),numel(subjects),'double');
        end
        dataSearch(:,:,isub) = delta(fmask,tmask);
        qcRows(end+1,:) = {string(subject),group,string(muscle),sum(fmask),sum(tmask), ...
            B2.nTrials,B3.nTrials,B2.reference_max_error_dB,B3.reference_max_error_dB, ...
            string('baseline instruction; map time SLST_onset')}; %#ok<AGROW>
    end
    assert(sum(groups == "anestesia") == 12 && sum(groups == "placebo") == 15, ...
        'Group sizes differ from original 12/15.');
    assert(size(dataSearch,1) == 181 && size(dataSearch,2) == 3073, ...
        'Expected 181 x 3073 search pixels at original frequency/time spacing.');
    Contrasts.(muscle) = struct('data',dataSearch,'subjects',{subjects}, ...
        'groups',groups,'frex',frexReference(fmask),'times',timesReference(tmask));
end
clear tfData B2 B3 delta dataSearch;
ContrastQC = cell2table(qcRows,'VariableNames',{'Subject','Group','Muscle', ...
    'NFrequency','NTime','NTrialsB2','NTrialsB3','ReferenceErrorB2_dB', ...
    'ReferenceErrorB3_dB','TimeAndBaselineReferences'});
assert(height(ContrastQC) == 54, 'Expected 54 participant/muscle contrasts.');
assert(sum(ContrastQC.NTrialsB2(ContrastQC.Muscle == "TA")+ ...
    ContrastQC.NTrialsB3(ContrastQC.Muscle == "TA")) == 781, 'TA trial counts changed.');
assert(sum(ContrastQC.NTrialsB2(ContrastQC.Muscle == "GM")+ ...
    ContrastQC.NTrialsB3(ContrastQC.Muscle == "GM")) == 788, 'GM trial counts changed.');
assert(isequal(Contrasts.TA.groups,Contrasts.GM.groups), 'TA/GM group assignments differ.');

stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
outDir = fullfile(finalRoot,'Iteracion_2','02_resultados','TF_SLST_onset', ...
    'permutation_cluster',['t18_mc5_np5000_' stamp]);
assert(~isfolder(outDir), 'Refusing to overwrite a previous run.');
mkdir(outDir);
checkpointDir = fullfile(outDir,'tests_completados');
mkdir(checkpointDir);
Metadata = struct();
Metadata.Created = char(datetime('now'));
Metadata.Status = 'STARTED';
Metadata.InputFile = inputFile;
Metadata.InputSHA256 = localSHA256(inputFile);
Metadata.OriginalScript = originalScript;
Metadata.OriginalScriptSHA256 = localSHA256(originalScript);
Metadata.SourceScript = mfilename('fullpath');
Metadata.SourceScriptSHA256 = localSHA256([mfilename('fullpath') '.m']);
Metadata.InputMetadata = InputMetadata;
Metadata.NoPlots = true;
Metadata.B1Read = false;
writetable(ContrastQC,fullfile(outDir,'IT2_TF_SLST_contrast_QC.csv'));
save(fullfile(outDir,'IT2_TF_SLST_fixed_specification.mat'), ...
    'Parameters','Metadata','ContrastQC');

previousRNG = rng;
rngCleanup = onCleanup(@() rng(previousRNG)); %#ok<NASGU>
rng(Parameters.rngSeed,Parameters.rngAlgorithm);
results = struct();
summaryRows = cell(0,17);
testRows = cell(0,11);
nCompleted = 0;
try
    for im = 1:2
        muscle = muscles{im};
        D = Contrasts.(muscle);
        idxA = D.groups == "anestesia";
        idxP = D.groups == "placebo";
        groupsToTest = {'anestesia','placebo'};
        masks = {idxA,idxP};
        for ig = 1:2
            label = groupsToTest{ig};
            selected = masks{ig};
            fprintf('\n[%d/6] %s: within %s (n=%d)\n', ...
                nCompleted+1,muscle,label,sum(selected));
            Test = localRunTest(D.data(:,:,selected),[],Parameters);
            Test.testType = 'within';
            Test.group = label;
            Test.muscle = muscle;
            Test.subjects = D.subjects(selected);
            Test.nSubjects = sum(selected);
            Test.contrast = 'B3-B2';
            Test.frex = D.frex;
            Test.times = D.times;
            results.(muscle).(label).within = Test;
            [summaryRows,testRows] = localRecord(summaryRows,testRows,Test, ...
                muscle,'within',label,sum(selected),0,Parameters);
            nCompleted = nCompleted+1;
            save(fullfile(checkpointDir,sprintf('%02d_%s_within_%s.mat', ...
                nCompleted,muscle,label)),'Test','Parameters','-v7.3');
            localWriteTables(outDir,summaryRows,testRows);
            localPrintTest(Test,Parameters.alpha);
        end
        fprintf('\n[%d/6] %s: between anesthesia-placebo (n=12/15)\n', ...
            nCompleted+1,muscle);
        Test = localRunTest(D.data(:,:,idxA),D.data(:,:,idxP),Parameters);
        Test.testType = 'between';
        Test.direction = 'anestesia-placebo';
        Test.muscle = muscle;
        Test.subjectsAnesthesia = D.subjects(idxA);
        Test.subjectsPlacebo = D.subjects(idxP);
        Test.nSubjectsAnesthesia = sum(idxA);
        Test.nSubjectsPlacebo = sum(idxP);
        Test.contrast = '(B3-B2)_anesthesia - (B3-B2)_placebo';
        Test.frex = D.frex;
        Test.times = D.times;
        results.(muscle).between = Test;
        [summaryRows,testRows] = localRecord(summaryRows,testRows,Test, ...
            muscle,'between','anestesia-placebo',sum(idxA),sum(idxP),Parameters);
        nCompleted = nCompleted+1;
        save(fullfile(checkpointDir,sprintf('%02d_%s_between.mat',nCompleted,muscle)), ...
            'Test','Parameters','-v7.3');
        localWriteTables(outDir,summaryRows,testRows);
        localPrintTest(Test,Parameters.alpha);
    end
    assert(nCompleted == 6, 'Not all six tests completed.');
    [ClusterSummary,TestSummary] = localWriteTables(outDir,summaryRows,testRows);
    Metadata.Status = 'COMPLETED';
    Metadata.Completed = char(datetime('now'));
    Metadata.TestsCompleted = nCompleted;
    outMat = fullfile(outDir,'IT2_TF_cluster_permutation_SLST_t18_mc5_np5000.mat');
    save(outMat,'results','ClusterSummary','TestSummary','ContrastQC', ...
        'Parameters','Metadata','-v7.3');
    localWriteMetadata(outDir,Parameters,Metadata);
catch ME
    Metadata.Status = 'FAILED_PARTIAL_RESULTS_NOT_COMPLETE_INFERENCE';
    Metadata.TestsCompleted = nCompleted;
    Metadata.ErrorIdentifier = ME.identifier;
    Metadata.ErrorMessage = ME.message;
    save(fullfile(outDir,'IT2_TF_SLST_failed.mat'),'Metadata','Parameters');
    fprintf(2,'\nStopped after %d completed tests. Diagnostics: %s\n',nCompleted,outDir);
    rethrow(ME);
end
Run = struct('OutputDirectory',outDir,'ResultFile',outMat, ...
    'TestsCompleted',nCompleted,'PrimaryP','pBilateralFWER');
fprintf('\n=== IT2 PERMUTATION COMPLETED ===\n');
fprintf('Tests: 6 | contrast QC rows: 54 | cluster rows: %d\n',height(ClusterSummary));
disp(TestSummary);
fprintf('Use ONLY pBilateralFWER for reported inference.\n');
fprintf('No joint correction across six tests. No plots created.\n');
fprintf('Output: %s\n',outMat);
end

function localValidateInput(M,QC)
assert(strcmp(M.Mode,'full') && strcmp(M.RunStatus,'COMPLETED_QC_PASSED'), ...
    'Input must be a completed full-cohort reconstruction.');
assert(M.NMaps == 108 && M.NTrialsTA == 781 && M.NTrialsGM == 788, ...
    'Unexpected reconstruction counts.');
assert(~M.B1Used && ~M.NewExclusionsApplied && ~M.PermutationPerformed, ...
    'Input processing differs from the accepted sensitivity specification.');
assert(isequal(M.Parameters.BaselineInstruction_s,[-1.0 -0.4]) && ...
    isequal(M.Parameters.SavedOnset_s,[0 3]) && M.Parameters.Cycles == 6 && ...
    M.Parameters.SampleRate_Hz == 1024 && isequal(M.Parameters.Frequencies_Hz,20:200), ...
    'Input wavelet, baseline or time parameters differ.');
assert(height(QC) == 108 && all(QC.ReferencePassed) && ...
    all(QC.ReferenceMaxError_dB <= QC.ReferenceTolerance_dB), ...
    'Input numerical reproduction QC did not pass.');
end

function S = localValidatedMap(data,subject,block,muscle)
assert(isfield(data,subject) && isfield(data.(subject),block) && ...
    isfield(data.(subject).(block),muscle), 'Missing participant/block/muscle map.');
S = data.(subject).(block).(muscle);
assert(isequal(size(S.tf_dB),[181 3073]) && all(isfinite(S.tf_dB(:))), ...
    '%s-%s-%s: map is not finite 181 x 3073.',subject,block,muscle);
assert(isequal(double(S.frex(:)'),20:200) && ...
    max(abs(double(S.times(:)')-(0:3072)/1024)) < 1e-10, 'Map grid differs.');
assert(strcmp(S.baseline_reference,'INSTRUCTION; never pre-SLST_onset') && ...
    isequal(S.baseline,[-1.0 -0.4]) && isequal(S.saved_window,[0 3]), ...
    'Map baseline or saved-window reference differs.');
assert(strcmp(S.saved_window_reference,'SLST_onset') && S.srate == 1024 && S.nCycles == 6, ...
    'Map is not the accepted onset-aligned six-cycle reconstruction.');
assert(S.nTrials == numel(S.canonical_valid_trials) && ...
    numel(unique(S.canonical_valid_trials)) == S.nTrials, 'Trial identity inconsistent.');
assert(S.reference_max_error_dB <= 5e-4, 'Map failed archived reproduction.');
end

function Test = localRunTest(dataA,dataP,P)
isWithin = isempty(dataP);
Test = struct();
Test.RNGStateBefore = rng;
if isWithin
    tReal = localOneSampleT(dataA);
    effect = mean(dataA,3);
else
    tReal = localWelchT(dataA,dataP);
    effect = mean(dataA,3)-mean(dataP,3);
end
[clustersPos,massPos] = localClusters(tReal,P.tThreshold,P.minClusterPixels,P.connectivity);
[clustersNeg,massNeg] = localClusters(-tReal,P.tThreshold,P.minClusterPixels,P.connectivity);
nullPos = zeros(P.nPerm,1);
nullNeg = zeros(P.nPerm,1);
if ~isWithin, pooledData = cat(3,dataA,dataP); end
for ip = 1:P.nPerm
    if isWithin
        signs = 2*(rand(1,1,size(dataA,3)) >= 0.5)-1;
        tPerm = localOneSampleT(dataA .* signs);
    else
        permutation = randperm(size(pooledData,3));
        permA = pooledData(:,:,permutation(1:size(dataA,3)));
        permP = pooledData(:,:,permutation(size(dataA,3)+1:end));
        tPerm = localWelchT(permA,permP);
    end
    [~,permMassPos] = localClusters(tPerm,P.tThreshold,P.minClusterPixels,P.connectivity);
    [~,permMassNeg] = localClusters(-tPerm,P.tThreshold,P.minClusterPixels,P.connectivity);
    nullPos(ip) = max([permMassPos(:);0]);
    nullNeg(ip) = max([permMassNeg(:);0]);
    if mod(ip,500) == 0, fprintf('  Perm %d/%d\n',ip,P.nPerm); end
end
nullBilateral = max(nullPos,nullNeg);
Test.tReal = single(tReal);
Test.meanEffect_dB = single(effect);
Test.clustersPos = clustersPos;
Test.clustersNeg = clustersNeg;
Test.massPos = massPos;
Test.massNeg = massNeg;
Test.pPosHistoricalSign = localPermutationP(massPos,nullPos);
Test.pNegHistoricalSign = localPermutationP(massNeg,nullNeg);
Test.pPosBilateralFWER = localPermutationP(massPos,nullBilateral);
Test.pNegBilateralFWER = localPermutationP(massNeg,nullBilateral);
Test.nullPos = nullPos;
Test.nullNeg = nullNeg;
Test.nullBilateral = nullBilateral;
Test.RNGStateAfter = rng;
end

function tMap = localOneSampleT(data)
n = size(data,3);
tMap = mean(data,3) ./ (std(data,0,3)./sqrt(n) + eps);
end

function tMap = localWelchT(dataA, dataP)
nA = size(dataA,3);
nP = size(dataP,3);
meanA = mean(dataA,3);
meanP = mean(dataP,3);
varianceA = var(dataA,0,3);
varianceP = var(dataP,0,3);
tMap = (meanA-meanP) ./ sqrt(varianceA./nA + varianceP./nP + eps);
end

function [clusters, masses] = localClusters(tMap, threshold, minPixels, connectivity)
binaryMap = tMap > threshold;
if ~any(binaryMap(:))
    clusters = {};
    masses = [];
    return;
end
CC = bwconncomp(binaryMap, connectivity);
clusters = {};
masses = [];
for ic = 1:CC.NumObjects
    pixels = CC.PixelIdxList{ic};
    if numel(pixels) >= minPixels
        clusters{end+1} = pixels; %#ok<AGROW>
        masses(end+1) = sum(tMap(pixels)); %#ok<AGROW>
    end
end
end

function pValues = localPermutationP(observedMasses, nullDistribution)
pValues = zeros(size(observedMasses));
for ic = 1:numel(observedMasses)
    pValues(ic) = (1 + sum(nullDistribution >= observedMasses(ic))) / ...
        (numel(nullDistribution) + 1);
end
end

function [rows,tests] = localRecord(rows,tests,T,muscle,type,label,nA,nP,P)
rows = localAppend(rows,T.clustersPos,T.massPos,T.pPosHistoricalSign, ...
    T.pPosBilateralFWER,'positive',T,muscle,type,label,P.alpha);
rows = localAppend(rows,T.clustersNeg,T.massNeg,T.pNegHistoricalSign, ...
    T.pNegBilateralFWER,'negative',T,muscle,type,label,P.alpha);
p = [T.pPosBilateralFWER(:);T.pNegBilateralFWER(:)];
if isempty(p), minimum = NaN; else, minimum = min(p); end
tests(end+1,:) = {string(muscle),string(type),string(label),nA,nP, ...
    numel(T.massPos),numel(T.massNeg),sum(T.pPosBilateralFWER < P.alpha), ...
    sum(T.pNegBilateralFWER < P.alpha),minimum,P.nPerm};
end

function rows = localAppend(rows,clusters,masses,pSign,pBoth,signName,T,muscle,type,label,alpha)
for ic = 1:numel(clusters)
    pixels = clusters{ic};
    [fi,ti] = ind2sub(size(T.tReal),pixels);
    signedT = double(T.tReal(pixels));
    rows(end+1,:) = {string(muscle),string(type),string(label),string(signName), ...
        ic,numel(pixels),masses(ic),min(signedT),max(signedT), ...
        T.frex(min(fi)),T.frex(max(fi)),T.times(min(ti)),T.times(max(ti)), ...
        pSign(ic),pBoth(ic),pSign(ic) < alpha,pBoth(ic) < alpha}; %#ok<AGROW>
end
end

function [ClusterSummary,TestSummary] = localWriteTables(outDir,rows,tests)
ClusterSummary = cell2table(rows,'VariableNames',{'Muscle','TestType', ...
    'GroupOrDirection','ClusterSign','ClusterNumber','NPixels','ClusterMass', ...
    'MinimumT','MaximumT','MinimumFrequency_Hz','MaximumFrequency_Hz', ...
    'MinimumTimeFromSLST_s','MaximumTimeFromSLST_s', ...
    'pHistoricalSignSpecific','pBilateralFWER','SignificantHistoricalDiagnostic', ...
    'SignificantBilateralFWER'});
TestSummary = cell2table(tests,'VariableNames',{'Muscle','TestType','GroupOrDirection', ...
    'NGroup1','NGroup2','ObservedPositiveClusters','ObservedNegativeClusters', ...
    'SignificantPositiveFWER','SignificantNegativeFWER','MinimumPBilateralFWER','NPermutations'});
writetable(ClusterSummary,fullfile(outDir,'IT2_TF_SLST_cluster_summary.csv'));
writetable(TestSummary,fullfile(outDir,'IT2_TF_SLST_six_test_summary.csv'));
end

function localPrintTest(T,alpha)
fprintf('  Observed clusters: positive=%d, negative=%d\n',numel(T.massPos),numel(T.massNeg));
fprintf('  Significant bilateral FWER: positive=%d, negative=%d\n', ...
    sum(T.pPosBilateralFWER < alpha),sum(T.pNegBilateralFWER < alpha));
end

function localSelfTests()
d = reshape([1 2 3],1,1,3);
assert(abs(localOneSampleT(d)-2*sqrt(3)) < 1e-12, 'One-sample t self-test failed.');
a = reshape([3 5 7],1,1,3);
b = reshape([0 2 4],1,1,3);
expected = 3/sqrt(4/3+4/3+eps);
assert(abs(localWelchT(a,b)-expected) < 1e-12 && ...
    abs(localWelchT(b,a)+expected) < 1e-12, 'Welch/direction self-test failed.');
t = zeros(5);
t(1:2,1:2) = 2;
[c,m] = localClusters(t,1.8,5,4);
assert(isempty(c) && isempty(m), 'Minimum-size self-test failed.');
t(3,2) = 2;
[c,m] = localClusters(t,1.8,5,4);
assert(numel(c) == 1 && numel(c{1}) == 5 && m == 10, 'Cluster-mass self-test failed.');
t = zeros(3);
t(1,1) = 2; t(2,2) = 2;
[c,~] = localClusters(t,1.8,1,4);
assert(numel(c) == 2, 'Four-neighbor self-test failed.');
t = [1.8 1.8001];
[c,~] = localClusters(t,1.8,1,4);
assert(numel(c) == 1 && numel(c{1}) == 1, 'Strict-threshold self-test failed.');
p = localPermutationP([10 11],[0;10;2;9]);
assert(max(abs(p-[2/5 1/5])) < 1e-12, 'Plus-one/tie self-test failed.');
assert(isequal(max([2;8],[5;1]),[5;8]), 'Bilateral maximum self-test failed.');
end

function hash = localSHA256(path)
fid = fopen(path,'rb');
assert(fid ~= -1,'Cannot read input for checksum: %s',path);
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
md = java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes = fread(fid,8*1024*1024,'*uint8');
    if isempty(bytes), break; end
    md.update(typecast(bytes(:),'int8'));
end
digest = typecast(md.digest(),'uint8');
hash = lower(reshape(dec2hex(digest,2).',1,[]));
end

function localWriteMetadata(outDir,P,M)
fid = fopen(fullfile(outDir,'IT2_TF_SLST_permutation_metadata.txt'),'w');
assert(fid ~= -1,'Cannot write permutation metadata.');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'IT2 TF cluster sensitivity; status: %s\n',M.Status);
fprintf(fid,'Input: %s\nSHA256: %s\n',M.InputFile,M.InputSHA256);
fprintf(fid,'Search: 20-200 Hz, 0-3 s from individual-trial SLST_onset.\n');
fprintf(fid,'Baseline retained: -1.0 to -0.4 s before INSTRUCTION.\n');
fprintf(fid,'Contrast: B3-B2; between anesthesia minus placebo. B1 not read.\n');
fprintf(fid,'Subjects: anesthesia 12, placebo 15; six tests as original.\n');
fprintf(fid,'Permutations %d; seed %d, %s; strict |t|>%.1f.\n',P.nPerm,P.rngSeed,P.rngAlgorithm,P.tThreshold);
fprintf(fid,'Minimum %d pixels, connectivity %d, sum of signed-tail t magnitudes.\n',P.minClusterPixels,P.connectivity);
fprintf(fid,'PRIMARY: maximum across both signs, plus-one P, significance P<%.2f.\n',P.alpha);
fprintf(fid,'Sign-specific P is DIAGNOSTIC ONLY, retained for historical traceability.\n');
fprintf(fid,'FWER within each test; no joint correction across six tests or analysis versions.\n');
fprintf(fid,'Post-hoc sensitivity, not independent replication. No plots or prior ROI reuse.\n');
fprintf(fid,'Exact cluster boundaries are descriptive, not pointwise latency/frequency inference.\n');
end
