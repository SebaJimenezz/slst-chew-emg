% Test principal de 5.000 permutaciones y FWER bilateral; produce la máscara exacta.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

fprintf('\n=== PASO EMG TF 03: PERMUTATION CLUSTER CANONICO ===\n');

eegRoot = slst_path('eeg');
finalRoot = fullfile(eegRoot, 'final');

inputFile = fullfile(finalRoot, '03_resultados', 'semg', ...
    'tiempo_frecuencia', 'mapas_markerlocked_canonicos', ...
    'tf_emg_final_morlet_canonical_markerlocked.mat');

outDir = fullfile(finalRoot, '03_resultados', 'semg', ...
    'tiempo_frecuencia', 'permutation_cluster_markerlocked', ...
    'historico_t18_mc5_np5000');
if ~exist(outDir, 'dir'); mkdir(outDir); end

outMat = fullfile(outDir, ...
    'TF_cluster_permutation_canonical_t18_mc5_np5000.mat');
outCSV = fullfile(outDir, ...
    'TF_cluster_permutation_canonical_t18_mc5_np5000_summary.csv');
outQC = fullfile(outDir, ...
    'TF_cluster_permutation_canonical_contrast_QC.csv');
outMeta = fullfile(outDir, ...
    'TF_cluster_permutation_canonical_t18_mc5_np5000_metadata.txt');

assert(exist(inputFile, 'file') == 2, ...
    'No se encontro el archivo de mapas canonicos: %s', inputFile);
assert(exist('bwconncomp', 'file') == 2, ...
    ['Este paso requiere bwconncomp (Image Processing Toolbox), usado ' ...
     'tambien por el permutation test historico.']);

nPerm = 5000;
tThreshold = 1.8;
minClusterPixels = 5;
alpha = 0.05;
searchFrequency_Hz = [20 200];
searchTime_s = [0 4];
connectivity = 4;
rngSeed = 20260830;
rng(rngSeed, 'twister');

fprintf('Archivo: %s\n', inputFile);
fprintf('Contraste: B3-B2 = (B3-B1)-(B2-B1)\n');
fprintf('Busqueda: %d-%d Hz | %.1f-%.1f s\n', ...
    searchFrequency_Hz(1), searchFrequency_Hz(2), ...
    searchTime_s(1), searchTime_s(2));
fprintf('t=%.1f | min cluster=%d pixeles | nPerm=%d | conectividad=%d\n', ...
    tThreshold, minClusterPixels, nPerm, connectivity);
fprintf('Semilla RNG: %d\n', rngSeed);

S = load(inputFile, 'tf_emg_final', 'Metadata', 'QC');
assert(isfield(S, 'tf_emg_final'), 'El archivo no contiene tf_emg_final.');
tfData = S.tf_emg_final;

subjects = slst_tf_participant_keys(tfData, {'B1','B2','B3'});
assert(numel(subjects) == 27, ...
    'Se esperaban 27 sujetos, se encontraron %d.', numel(subjects));

muscles = {'TA','GM'};
results = struct();
summaryRows = {};
qcRows = {};

for im = 1:numel(muscles)
    muscle = muscles{im};
    fprintf('\n========================================\n');
    fprintf('Musculo: %s\n', muscle);
    fprintf('========================================\n');

    allContrasts = [];
    validSubjects = {};
    subjectGroups = strings(0,1);

    refFrex = [];
    refTimes = [];

    for isub = 1:numel(subjects)
        subject = subjects{isub};
        mapB1 = localGetMap(tfData, subject, 'B1', muscle);
        mapB2 = localGetMap(tfData, subject, 'B2', muscle);
        mapB3 = localGetMap(tfData, subject, 'B3', muscle);

        assert(~isempty(mapB1) && ~isempty(mapB2) && ~isempty(mapB3), ...
            '%s-%s: falta al menos uno de los bloques B1/B2/B3.', ...
            subject, muscle);
        assert(isequal(size(mapB1), size(mapB2), size(mapB3)), ...
            '%s-%s: dimensiones incompatibles entre bloques.', subject, muscle);

        thisFrex = double(tfData.(subject).B1.(muscle).frex(:)');
        thisTimes = double(tfData.(subject).B1.(muscle).times(:)');
        if isempty(refFrex)
            refFrex = thisFrex;
            refTimes = thisTimes;
        else
            assert(isequal(refFrex, thisFrex) && isequal(refTimes, thisTimes), ...
                '%s-%s: ejes TF distintos del mapa de referencia.', subject, muscle);
        end

        group = lower(string(tfData.(subject).B1.(muscle).group));
        assert(any(group == ["anestesia","placebo"]), ...
            '%s-%s: grupo invalido: %s.', subject, muscle, group);

        contrastExpanded = (mapB3-mapB1) - (mapB2-mapB1);
        contrastSimple = mapB3-mapB2;
        cancellationError = max(abs(contrastExpanded(:)-contrastSimple(:)));
        assert(cancellationError < 1e-10, ...
            '%s-%s: el contraste expandido no coincide con B3-B2.', ...
            subject, muscle);

        validSubjects{end+1,1} = subject; %#ok<SAGROW>
        subjectGroups(end+1,1) = group; %#ok<SAGROW>
        if isempty(allContrasts)
            allContrasts = zeros([size(contrastSimple), numel(subjects)], 'double');
        end
        allContrasts(:,:,numel(validSubjects)) = contrastSimple;

        qcRows(end+1,:) = {string(subject), group, string(muscle), ...
            size(mapB1,1), size(mapB1,2), cancellationError, ...
            tfData.(subject).B1.(muscle).nTrials, ...
            tfData.(subject).B2.(muscle).nTrials, ...
            tfData.(subject).B3.(muscle).nTrials}; %#ok<SAGROW>
    end
    allContrasts = allContrasts(:,:,1:numel(validSubjects));

    frequencyMask = refFrex >= searchFrequency_Hz(1) & ...
        refFrex <= searchFrequency_Hz(2);
    timeMask = refTimes >= searchTime_s(1) & refTimes <= searchTime_s(2);
    frexSearch = refFrex(frequencyMask);
    timesSearch = refTimes(timeMask);
    dataSearch = allContrasts(frequencyMask, timeMask, :);

    idxAnesthesia = subjectGroups == "anestesia";
    idxPlacebo = subjectGroups == "placebo";
    assert(sum(idxAnesthesia) == 12 && sum(idxPlacebo) == 15, ...
        '%s: se esperaban 12 anestesia y 15 placebo; se encontraron %d y %d.', ...
        muscle, sum(idxAnesthesia), sum(idxPlacebo));

    fprintf('Sujetos validos: anestesia=%d | placebo=%d\n', ...
        sum(idxAnesthesia), sum(idxPlacebo));
    fprintf('Mapa de busqueda: %d frecuencias x %d tiempos\n', ...
        numel(frexSearch), numel(timesSearch));

    groupNames = {'anestesia','placebo'};
    groupMasks = {idxAnesthesia, idxPlacebo};

    for ig = 1:2
        groupName = groupNames{ig};
        groupMask = groupMasks{ig};
        dataGroup = dataSearch(:,:,groupMask);
        groupSubjects = validSubjects(groupMask);
        nSubjects = size(dataGroup,3);

        fprintf('\n--- Within %s | %s | n=%d ---\n', ...
            muscle, groupName, nSubjects);

        tReal = localOneSampleT(dataGroup);
        [clustersPos, massPos] = localClusters( ...
            tReal, tThreshold, minClusterPixels, connectivity);
        [clustersNeg, massNeg] = localClusters( ...
            -tReal, tThreshold, minClusterPixels, connectivity);

        nullPos = zeros(nPerm,1);
        nullNeg = zeros(nPerm,1);
        for ip = 1:nPerm
            signs = 2*(rand(1,1,nSubjects) >= 0.5)-1;
            tPerm = localOneSampleT(dataGroup .* signs);
            [~, permMassPos] = localClusters( ...
                tPerm, tThreshold, minClusterPixels, connectivity);
            [~, permMassNeg] = localClusters( ...
                -tPerm, tThreshold, minClusterPixels, connectivity);
            nullPos(ip) = max([permMassPos(:); 0]);
            nullNeg(ip) = max([permMassNeg(:); 0]);
            if mod(ip,500) == 0
                fprintf('  Perm %d/%d\n', ip, nPerm);
            end
        end

        nullBilateral = max(nullPos, nullNeg);
        pPosHistorical = localPermutationP(massPos, nullPos);
        pNegHistorical = localPermutationP(massNeg, nullNeg);
        pPosBilateral = localPermutationP(massPos, nullBilateral);
        pNegBilateral = localPermutationP(massNeg, nullBilateral);

        testResult = struct();
        testResult.testType = 'within';
        testResult.group = groupName;
        testResult.muscle = muscle;
        testResult.subjects = groupSubjects;
        testResult.nSubjects = nSubjects;
        testResult.contrast = 'B3-B2 = (B3-B1)-(B2-B1)';
        testResult.tReal = single(tReal);
        testResult.frex = frexSearch;
        testResult.times = timesSearch;
        testResult.clustersPos = clustersPos;
        testResult.clustersNeg = clustersNeg;
        testResult.massPos = massPos;
        testResult.massNeg = massNeg;
        testResult.pPosHistoricalSign = pPosHistorical;
        testResult.pNegHistoricalSign = pNegHistorical;
        testResult.pPosBilateralFWER = pPosBilateral;
        testResult.pNegBilateralFWER = pNegBilateral;
        testResult.nullPos = nullPos;
        testResult.nullNeg = nullNeg;
        testResult.nullBilateral = nullBilateral;
        results.(muscle).(groupName).within = testResult;

        summaryRows = localAppendSummary(summaryRows, muscle, 'within', ...
            groupName, clustersPos, massPos, pPosHistorical, pPosBilateral, ...
            'positive', tReal, frexSearch, timesSearch, alpha);
        summaryRows = localAppendSummary(summaryRows, muscle, 'within', ...
            groupName, clustersNeg, massNeg, pNegHistorical, pNegBilateral, ...
            'negative', tReal, frexSearch, timesSearch, alpha);

        fprintf('Clusters reales: pos=%d | neg=%d\n', ...
            numel(massPos), numel(massNeg));
        fprintf('Significativos bilaterales FWER: pos=%d | neg=%d\n', ...
            sum(pPosBilateral < alpha), sum(pNegBilateral < alpha));
    end

    dataAnesthesia = dataSearch(:,:,idxAnesthesia);
    dataPlacebo = dataSearch(:,:,idxPlacebo);
    subjectsAnesthesia = validSubjects(idxAnesthesia);
    subjectsPlacebo = validSubjects(idxPlacebo);
    nA = size(dataAnesthesia,3);
    nP = size(dataPlacebo,3);

    fprintf('\n--- Between grupos | %s | nA=%d nP=%d ---\n', muscle, nA, nP);

    tReal = localWelchT(dataAnesthesia, dataPlacebo);
    [clustersPos, massPos] = localClusters( ...
        tReal, tThreshold, minClusterPixels, connectivity);
    [clustersNeg, massNeg] = localClusters( ...
        -tReal, tThreshold, minClusterPixels, connectivity);

    pooledData = cat(3, dataAnesthesia, dataPlacebo);
    nTotal = size(pooledData,3);
    nullPos = zeros(nPerm,1);
    nullNeg = zeros(nPerm,1);
    for ip = 1:nPerm
        permutation = randperm(nTotal);
        permA = pooledData(:,:,permutation(1:nA));
        permP = pooledData(:,:,permutation(nA+1:end));
        tPerm = localWelchT(permA, permP);
        [~, permMassPos] = localClusters( ...
            tPerm, tThreshold, minClusterPixels, connectivity);
        [~, permMassNeg] = localClusters( ...
            -tPerm, tThreshold, minClusterPixels, connectivity);
        nullPos(ip) = max([permMassPos(:); 0]);
        nullNeg(ip) = max([permMassNeg(:); 0]);
        if mod(ip,500) == 0
            fprintf('  Perm %d/%d\n', ip, nPerm);
        end
    end

    nullBilateral = max(nullPos, nullNeg);
    pPosHistorical = localPermutationP(massPos, nullPos);
    pNegHistorical = localPermutationP(massNeg, nullNeg);
    pPosBilateral = localPermutationP(massPos, nullBilateral);
    pNegBilateral = localPermutationP(massNeg, nullBilateral);

    betweenResult = struct();
    betweenResult.testType = 'between';
    betweenResult.direction = 'anestesia-placebo';
    betweenResult.muscle = muscle;
    betweenResult.subjectsAnesthesia = subjectsAnesthesia;
    betweenResult.subjectsPlacebo = subjectsPlacebo;
    betweenResult.nSubjectsAnesthesia = nA;
    betweenResult.nSubjectsPlacebo = nP;
    betweenResult.contrast = 'B3-B2 = (B3-B1)-(B2-B1)';
    betweenResult.tReal = single(tReal);
    betweenResult.frex = frexSearch;
    betweenResult.times = timesSearch;
    betweenResult.clustersPos = clustersPos;
    betweenResult.clustersNeg = clustersNeg;
    betweenResult.massPos = massPos;
    betweenResult.massNeg = massNeg;
    betweenResult.pPosHistoricalSign = pPosHistorical;
    betweenResult.pNegHistoricalSign = pNegHistorical;
    betweenResult.pPosBilateralFWER = pPosBilateral;
    betweenResult.pNegBilateralFWER = pNegBilateral;
    betweenResult.nullPos = nullPos;
    betweenResult.nullNeg = nullNeg;
    betweenResult.nullBilateral = nullBilateral;
    results.(muscle).between = betweenResult;

    summaryRows = localAppendSummary(summaryRows, muscle, 'between', ...
        'anestesia-placebo', clustersPos, massPos, pPosHistorical, ...
        pPosBilateral, 'positive', tReal, frexSearch, timesSearch, alpha);
    summaryRows = localAppendSummary(summaryRows, muscle, 'between', ...
        'anestesia-placebo', clustersNeg, massNeg, pNegHistorical, ...
        pNegBilateral, 'negative', tReal, frexSearch, timesSearch, alpha);

    fprintf('Clusters reales: pos=%d | neg=%d\n', ...
        numel(massPos), numel(massNeg));
    fprintf('Significativos bilaterales FWER: pos=%d | neg=%d\n', ...
        sum(pPosBilateral < alpha), sum(pNegBilateral < alpha));
end

summaryNames = {'Muscle','TestType','GroupOrDirection','ClusterSign', ...
    'ClusterNumber','NPixels','ClusterMass','MinimumT','MaximumT', ...
    'MinimumFrequency_Hz','MaximumFrequency_Hz','MinimumTime_s', ...
    'MaximumTime_s','pHistoricalSignSpecific','pBilateralFWER', ...
    'SignificantHistorical','SignificantBilateralFWER'};
if isempty(summaryRows)
    ClusterSummary = cell2table(cell(0,numel(summaryNames)), ...
        'VariableNames', summaryNames);
else
    ClusterSummary = cell2table(summaryRows, 'VariableNames', summaryNames);
    ClusterSummary.Muscle = string(ClusterSummary.Muscle);
    ClusterSummary.TestType = string(ClusterSummary.TestType);
    ClusterSummary.GroupOrDirection = string(ClusterSummary.GroupOrDirection);
    ClusterSummary.ClusterSign = string(ClusterSummary.ClusterSign);
end

ContrastQC = cell2table(qcRows, 'VariableNames', { ...
    'Subject','Group','Muscle','NFrequency','NTime', ...
    'MaximumB1CancellationError','NTrialsB1','NTrialsB2','NTrialsB3'});
ContrastQC.Subject = string(ContrastQC.Subject);
ContrastQC.Group = string(ContrastQC.Group);
ContrastQC.Muscle = string(ContrastQC.Muscle);
assert(height(ContrastQC) == 54, ...
    'Se esperaban 54 filas de QC (27 sujetos x 2 musculos).');

Parameters = struct();
Parameters.nPerm = nPerm;
Parameters.tThreshold = tThreshold;
Parameters.minClusterPixels = minClusterPixels;
Parameters.alpha = alpha;
Parameters.searchFrequency_Hz = searchFrequency_Hz;
Parameters.searchTime_s = searchTime_s;
Parameters.connectivity = connectivity;
Parameters.rngSeed = rngSeed;
Parameters.contrast = 'B3-B2 = (B3-B1)-(B2-B1)';
Parameters.tests = 'TA/GM x within anesthesia/placebo + between groups';
Parameters.historicalStatus = 'exploratory; parameters selected after prior inspection';
Parameters.recommendedP = 'pBilateralFWER';
Parameters.acrossTestCorrection = 'none across the six tests';

save(outMat, 'results', 'ClusterSummary', 'ContrastQC', 'Parameters', '-v7.3');
writetable(ClusterSummary, outCSV);
writetable(ContrastQC, outQC);

fid = fopen(outMeta, 'w');
assert(fid ~= -1, 'No se pudo crear el archivo de metadatos.');
fprintf(fid, 'PASO EMG TF 03 — PERMUTATION CLUSTER MARKER-LOCKED CANONICO\n');
fprintf(fid, 'Contraste: B3-B2 = (B3-B1)-(B2-B1)\n');
fprintf(fid, 'Tests: TA/GM; within anestesia/placebo; between grupos\n');
fprintf(fid, 'Busqueda: 20-200 Hz; 0-4 s\n');
fprintf(fid, 'Umbral inicial: t=1.8\n');
fprintf(fid, 'Cluster minimo: 5 pixeles; conectividad 4\n');
fprintf(fid, 'Permutaciones: 5000; semilla %d\n', rngSeed);
fprintf(fid, 'p historico: maximo separado por signo\n');
fprintf(fid, 'p recomendado: maximo bilateral conjunto de ambos signos\n');
fprintf(fid, 'Correccion conjunta entre los seis tests: NO\n');
fprintf(fid, 'Estatus: exploratorio; parametros escogidos tras inspeccion previa\n');
fclose(fid);

fprintf('\n=== CONTROL FINAL ===\n');
fprintf('Tests completados: 6 (esperado: 6)\n');
fprintf('Filas QC de contrastes: %d (esperado: 54)\n', height(ContrastQC));
fprintf('Clusters reales registrados: %d\n', height(ClusterSummary));
if ~isempty(ClusterSummary)
    fprintf('Clusters significativos historicos: %d\n', ...
        sum(ClusterSummary.SignificantHistorical));
    fprintf('Clusters significativos bilaterales FWER: %d\n', ...
        sum(ClusterSummary.SignificantBilateralFWER));
end

fprintf('\nPASO EMG TF 03 COMPLETADO.\n');
fprintf('Resultados MAT:\n  %s\n', outMat);
fprintf('Resumen CSV:\n  %s\n', outCSV);
fprintf('QC contraste:\n  %s\n', outQC);
fprintf('Metadatos:\n  %s\n', outMeta);

function map = localGetMap(tfData, subject, block, muscle)
map = [];
if ~isfield(tfData, subject); return; end
if ~isfield(tfData.(subject), block); return; end
if ~isfield(tfData.(subject).(block), muscle); return; end
if ~isfield(tfData.(subject).(block).(muscle), 'tf_dB'); return; end
map = double(tfData.(subject).(block).(muscle).tf_dB);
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

function rows = localAppendSummary(rows, muscle, testType, groupDirection, ...
    clusters, masses, pHistorical, pBilateral, signName, tMap, frex, times, alpha)
for ic = 1:numel(clusters)
    pixels = clusters{ic};
    [frequencyIndex, timeIndex] = ind2sub(size(tMap), pixels);
    signedT = tMap(pixels);
    rows(end+1,:) = {string(muscle), string(testType), ...
        string(groupDirection), string(signName), ic, numel(pixels), ...
        masses(ic), min(signedT), max(signedT), ...
        frex(min(frequencyIndex)), frex(max(frequencyIndex)), ...
        times(min(timeIndex)), times(max(timeIndex)), ...
        pHistorical(ic), pBilateral(ic), ...
        pHistorical(ic) < alpha, pBilateral(ic) < alpha}; %#ok<AGROW>
end
end
