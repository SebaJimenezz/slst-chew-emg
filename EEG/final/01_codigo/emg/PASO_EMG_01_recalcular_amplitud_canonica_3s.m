% RMS, pico y media de pico por ensayo; requiere también archivo histórico de contraste.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

scriptPath = mfilename('fullpath');
if isempty(scriptPath)
    error('Ejecute este archivo guardado directamente desde MATLAB.');
end

codeDir = fileparts(scriptPath);
projectDir = slst_path('final');
eegRoot = slst_path('eeg');

maskFile = fullfile(projectDir, '08_integracion', ...
    'analysis_trial_mask_3s.csv');
emgFile = fullfile(eegRoot, 'Files', 'EMG_bipolar', ...
    'emg_norm_SLST.mat');
originalFile = fullfile(eegRoot, 'Files', 'EMG_bipolar', ...
    'EMG Amplitud123', 'emg_amplitude_metrics_TA_GM_3s.mat');

outputDir = fullfile(projectDir, '03_resultados', 'semg', 'amplitud');
qualityDir = fullfile(projectDir, '06_control_calidad');

if ~isfolder(outputDir), mkdir(outputDir); end
if ~isfolder(qualityDir), mkdir(qualityDir); end

requiredFiles = {maskFile, emgFile, originalFile};
for k = 1:numel(requiredFiles)
    if ~isfile(requiredFiles{k})
        error('Falta un archivo requerido:\n%s', requiredFiles{k});
    end
end

fprintf('\n=== PASO EMG 01: AMPLITUD CANONICA TA/GM (3 s) ===\n');
fprintf('Mascara: %s\n', maskFile);
fprintf('Senal normalizada: %s\n', emgFile);

analysisWindow_s = 3;
expectedSamplingRate_Hz = 1024;
upperPercentile = 90;
reproductionTolerance = 1e-10;
failureTolerance = 1e-8;

TrialMask = readtable(maskFile, 'TextType', 'string');
TrialMask.Subject = string(TrialMask.Subject);
TrialMask.Group = string(TrialMask.Group);
TrialMask.Block = string(TrialMask.Block);
TrialMask.TrialKey = string(TrialMask.TrialKey);

requiredMaskVars = {'TrialKey','Subject','Group','Block', ...
    'ExperimentalTrial','EMGTrial','AnalysisWindow_s', ...
    'IncludeAmplitudeTA','IncludeAmplitudeGM'};
assert_variables(TrialMask, requiredMaskVars, 'mascara canonica');

keep = logical(TrialMask.IncludeAmplitudeTA) & ...
    logical(TrialMask.IncludeAmplitudeGM) & ...
    TrialMask.AnalysisWindow_s == analysisWindow_s;
TrialMask = TrialMask(keep, :);
TrialMask = sortrows(TrialMask, ...
    {'Subject','Block','ExperimentalTrial'});

if height(TrialMask) ~= 1209
    error('Se esperaban 1209 trials canonicos; se encontraron %d.', ...
        height(TrialMask));
end
if height(unique(TrialMask(:, ...
        {'Subject','Block','ExperimentalTrial'}), 'rows')) ~= 1209
    error('La mascara contiene llaves Subject-Block-Trial duplicadas.');
end
if any(TrialMask.ExperimentalTrial ~= TrialMask.EMGTrial)
    error('ExperimentalTrial y EMGTrial no coinciden exactamente.');
end

subjectBlocks = unique(TrialMask(:, {'Subject','Block'}), 'rows');
if numel(unique(TrialMask.Subject)) ~= 27 || height(subjectBlocks) ~= 81
    error('La mascara no conserva 27 sujetos y 81 sujeto x bloque.');
end

S = load(emgFile, 'emg_norm_SLST');
if ~isfield(S, 'emg_norm_SLST')
    error('%s no contiene emg_norm_SLST.', emgFile);
end
emg_norm_SLST = S.emg_norm_SLST;

nTrials = height(TrialMask);
nLong = 2 * nTrials;

trialKeyLong = strings(nLong,1);
subjectLong = strings(nLong,1);
groupLong = strings(nLong,1);
blockLong = strings(nLong,1);
experimentalTrialLong = zeros(nLong,1);
emgTrialLong = zeros(nLong,1);
muscleLong = strings(nLong,1);
analysisWindowLong = repmat(analysisWindow_s,nLong,1);
samplingRateLong = zeros(nLong,1);
rmsLong = nan(nLong,1);
peakLong = nan(nLong,1);
meanTop10Long = nan(nLong,1);
ttpLong = nan(nLong,1);
ttpPctForCheck = nan(nLong,1);

rmsTA = nan(nTrials,1); peakTA = nan(nTrials,1);
meanTop10TA = nan(nTrials,1); ttpTA = nan(nTrials,1);
rmsGM = nan(nTrials,1); peakGM = nan(nTrials,1);
meanTop10GM = nan(nTrials,1); ttpGM = nan(nTrials,1);

longRow = 0;
for i = 1:nTrials
    subject = char(TrialMask.Subject(i));
    block = char(TrialMask.Block(i));
    emgTrial = TrialMask.EMGTrial(i);

    if ~isfield(emg_norm_SLST, subject)
        error('No existe %s en emg_norm_SLST.', subject);
    end
    if ~isfield(emg_norm_SLST.(subject), block)
        error('No existe %s-%s en emg_norm_SLST.', subject, block);
    end

    blockData = emg_norm_SLST.(subject).(block);
    if ~isfield(blockData, 'srate') || ~isscalar(blockData.srate)
        error('%s-%s no contiene una frecuencia de muestreo valida.', ...
            subject, block);
    end
    samplingRate_Hz = double(blockData.srate);
    if abs(samplingRate_Hz - expectedSamplingRate_Hz) > 1e-9
        error(['Frecuencia inesperada en %s-%s: %.12g Hz. ' ...
            'El analisis original uso 1024 Hz.'], ...
            subject, block, samplingRate_Hz);
    end

    if ~isfield(blockData, 'chanlabels')
        error('%s-%s no contiene chanlabels.', subject, block);
    end
    labels = string(blockData.chanlabels);
    idxTA = find(strcmpi(labels, 'TA'));
    idxGM = find(strcmpi(labels, 'GM'));
    if numel(idxTA) ~= 1 || numel(idxGM) ~= 1
        error('%s-%s debe contener exactamente un canal TA y uno GM.', ...
            subject, block);
    end

    if ~isfield(blockData, 'trials') || ...
            emgTrial < 1 || emgTrial > numel(blockData.trials)
        error('Trial EMG %d inexistente en %s-%s.', ...
            emgTrial, subject, block);
    end
    sourceTrial = blockData.trials(emgTrial);
    if ~isfield(sourceTrial, 'data_norm') || isempty(sourceTrial.data_norm)
        error('data_norm vacio en %s-%s trial %d.', ...
            subject, block, emgTrial);
    end

    dataNorm = double(sourceTrial.data_norm);
    nSamples = round(analysisWindow_s * samplingRate_Hz);
    if size(dataNorm,2) < nSamples
        error(['%s-%s trial %d contiene %.6f s; se requieren ' ...
            '3 s completos.'], subject, block, emgTrial, ...
            size(dataNorm,2)/samplingRate_Hz);
    end
    dataRect = abs(dataNorm(:,1:nSamples));

    muscleNames = ["TA","GM"];
    muscleIndices = [idxTA,idxGM];
    for m = 1:2
        e = dataRect(muscleIndices(m),:);
        if isempty(e) || any(~isfinite(e)) || all(e == 0)
            error('Senal no valida en %s-%s trial %d, musculo %s.', ...
                subject, block, emgTrial, muscleNames(m));
        end

        rmsValue = sqrt(mean(e.^2));
        [peakValue, peakIndex] = max(e);
        thresholdP90 = prctile(e, upperPercentile);
        meanTop10Value = mean(e(e >= thresholdP90));
        ttpValue_s = (peakIndex - 1) / samplingRate_Hz;
        ttpValue_pct = (ttpValue_s / analysisWindow_s) * 100;

        longRow = longRow + 1;
        trialKeyLong(longRow) = TrialMask.TrialKey(i);
        subjectLong(longRow) = TrialMask.Subject(i);
        groupLong(longRow) = TrialMask.Group(i);
        blockLong(longRow) = TrialMask.Block(i);
        experimentalTrialLong(longRow) = ...
            TrialMask.ExperimentalTrial(i);
        emgTrialLong(longRow) = emgTrial;
        muscleLong(longRow) = muscleNames(m);
        samplingRateLong(longRow) = samplingRate_Hz;
        rmsLong(longRow) = rmsValue;
        peakLong(longRow) = peakValue;
        meanTop10Long(longRow) = meanTop10Value;
        ttpLong(longRow) = ttpValue_s;
        ttpPctForCheck(longRow) = ttpValue_pct;

        if muscleNames(m) == "TA"
            rmsTA(i) = rmsValue;
            peakTA(i) = peakValue;
            meanTop10TA(i) = meanTop10Value;
            ttpTA(i) = ttpValue_s;
        else
            rmsGM(i) = rmsValue;
            peakGM(i) = peakValue;
            meanTop10GM(i) = meanTop10Value;
            ttpGM(i) = ttpValue_s;
        end
    end
end

AmplitudeTrialsCanonicalLong = table( ...
    trialKeyLong, subjectLong, groupLong, blockLong, ...
    experimentalTrialLong, emgTrialLong, muscleLong, ...
    analysisWindowLong, samplingRateLong, rmsLong, peakLong, ...
    meanTop10Long, ttpLong, ...
    'VariableNames', {'TrialKey','Subject','Group','Block', ...
    'ExperimentalTrial','EMGTrial','Muscle','AnalysisWindow_s', ...
    'SamplingRate_Hz','RMS','Peak','MeanTop10Pct','TTP_s'});

AmplitudeTrialsCanonical = table( ...
    TrialMask.TrialKey, TrialMask.Subject, TrialMask.Group, ...
    TrialMask.Block, TrialMask.ExperimentalTrial, TrialMask.EMGTrial, ...
    repmat(analysisWindow_s,nTrials,1), ...
    rmsTA, peakTA, meanTop10TA, ttpTA, ...
    rmsGM, peakGM, meanTop10GM, ttpGM, ...
    'VariableNames', {'TrialKey','Subject','Group','Block', ...
    'ExperimentalTrial','EMGTrial','AnalysisWindow_s', ...
    'RMS_TA','Peak_TA','MeanTop10Pct_TA','TTP_s_TA', ...
    'RMS_GM','Peak_GM','MeanTop10Pct_GM','TTP_s_GM'});

O = load(originalFile, 'AmplitudeTrials');
if ~isfield(O, 'AmplitudeTrials')
    error('%s no contiene AmplitudeTrials.', originalFile);
end
Original = O.AmplitudeTrials;
assert_variables(Original, {'Subject','Block','Trial','Muscle', ...
    'AnalysisWin_sec','RMS','Peak','MeanPeak','TTP_s','TTP_pct'}, ...
    'tabla original de amplitud');

Original.Subject = string(Original.Subject);
Original.Block = string(Original.Block);
Original.Muscle = string(Original.Muscle);
Original.TrialKey = compose('%s_%s_T%02d', ...
    Original.Subject, Original.Block, Original.Trial);
Original = Original(Original.AnalysisWin_sec == analysisWindow_s & ...
    ismember(Original.TrialKey, TrialMask.TrialKey), :);

CalculatedCheck = AmplitudeTrialsCanonicalLong;
CalculatedCheck.TTP_pct = ttpPctForCheck;
CalculatedCheck = sortrows(CalculatedCheck, {'TrialKey','Muscle'});
Original = sortrows(Original, {'TrialKey','Muscle'});

if height(Original) ~= nLong
    error('La referencia original contiene %d filas canonicas; se esperaban %d.', ...
        height(Original), nLong);
end
if ~isequal(CalculatedCheck.TrialKey, Original.TrialKey) || ...
        ~isequal(CalculatedCheck.Muscle, Original.Muscle)
    error('Las llaves trial-musculo difieren de la referencia original.');
end

metricNames = ["RMS";"Peak";"MeanTop10Pct";"TTP_s";"TTP_pct"];
originalNames = ["RMS";"Peak";"MeanPeak";"TTP_s";"TTP_pct"];
calcValues = {CalculatedCheck.RMS, CalculatedCheck.Peak, ...
    CalculatedCheck.MeanTop10Pct, CalculatedCheck.TTP_s, ...
    CalculatedCheck.TTP_pct};
origValues = {Original.RMS, Original.Peak, Original.MeanPeak, ...
    Original.TTP_s, Original.TTP_pct};

maxAbsDifference = zeros(numel(metricNames),1);
meanAbsDifference = zeros(numel(metricNames),1);
nAboveTolerance = zeros(numel(metricNames),1);
for k = 1:numel(metricNames)
    difference = abs(calcValues{k} - origValues{k});
    maxAbsDifference(k) = max(difference);
    meanAbsDifference(k) = mean(difference);
    nAboveTolerance(k) = sum(difference > reproductionTolerance);
end

ReproductionCheck = table(metricNames, originalNames, ...
    maxAbsDifference, meanAbsDifference, nAboveTolerance, ...
    'VariableNames', {'CanonicalMetric','OriginalVariable', ...
    'MaximumAbsoluteDifference','MeanAbsoluteDifference', ...
    'NAboveTolerance_1e_10'});

if any(ReproductionCheck.MaximumAbsoluteDifference > failureTolerance)
    disp(ReproductionCheck);
    error(['El recalculo no reproduce la referencia original dentro de ' ...
        'la tolerancia de %.1e.'], failureTolerance);
end

summaryKeys = unique(AmplitudeTrialsCanonicalLong(:, ...
    {'Subject','Group','Block','Muscle'}), 'rows', 'stable');
nSummary = height(summaryKeys);
nIncludedTrials = zeros(nSummary,1);

metricVars = {'RMS','Peak','MeanTop10Pct','TTP_s'};
summaryValues = nan(nSummary, 3*numel(metricVars));

for i = 1:nSummary
    idx = AmplitudeTrialsCanonicalLong.Subject == summaryKeys.Subject(i) & ...
        AmplitudeTrialsCanonicalLong.Block == summaryKeys.Block(i) & ...
        AmplitudeTrialsCanonicalLong.Muscle == summaryKeys.Muscle(i);
    nIncludedTrials(i) = sum(idx);
    col = 0;
    for m = 1:numel(metricVars)
        values = AmplitudeTrialsCanonicalLong.(metricVars{m})(idx);
        col = col + 1; summaryValues(i,col) = mean(values);
        col = col + 1; summaryValues(i,col) = std(values);
        col = col + 1; summaryValues(i,col) = median(values);
    end
end

AmplitudeSubjectBlock = summaryKeys;
AmplitudeSubjectBlock.NIncludedTrials = nIncludedTrials;
summaryNames = strings(1,3*numel(metricVars));
col = 0;
for m = 1:numel(metricVars)
    col = col + 1; summaryNames(col) = metricVars{m} + "_mean";
    col = col + 1; summaryNames(col) = metricVars{m} + "_sd";
    col = col + 1; summaryNames(col) = metricVars{m} + "_median";
end
for k = 1:numel(summaryNames)
    AmplitudeSubjectBlock.(summaryNames(k)) = summaryValues(:,k);
end
AmplitudeSubjectBlock = sortrows(AmplitudeSubjectBlock, ...
    {'Subject','Block','Muscle'});

if height(AmplitudeSubjectBlock) ~= 162
    error('Se esperaban 162 filas sujeto-bloque-musculo; se obtuvieron %d.', ...
        height(AmplitudeSubjectBlock));
end

MetricDictionary = table( ...
    ["RMS";"Peak";"MeanTop10Pct";"TTP_s"], ...
    ["Principal";"Secundaria";"Secundaria";"Exploratoria"], ...
    ["Razon respecto del RMS basal del bloque"; ...
     "Razon respecto del RMS basal del bloque"; ...
     "Razon respecto del RMS basal del bloque"; ...
     "segundos"], ...
    ["Raiz cuadratica media durante 0-3 s desde SLST_onset"; ...
     "Maximo absoluto durante 0-3 s desde SLST_onset"; ...
     "Media de las muestras iguales o superiores al percentil 90"; ...
     "Tiempo desde SLST_onset hasta el maximo absoluto"], ...
    'VariableNames', {'Metric','AnalysisRole','Units','Definition'});

Metadata = struct();
Metadata.AnalysisWindow_s = analysisWindow_s;
Metadata.ExpectedSamplingRate_Hz = expectedSamplingRate_Hz;
Metadata.UpperPercentile = upperPercentile;
Metadata.NCanonicalTrials = nTrials;
Metadata.NSubjects = numel(unique(TrialMask.Subject));
Metadata.NSubjectBlocks = height(subjectBlocks);
Metadata.Key = 'Subject + Block + ExperimentalTrial';
Metadata.Normalization = [ ...
    'Se conserva data_norm: division por la mediana del RMS basal ' ...
    'calculada originalmente para cada musculo y bloque usando todos ' ...
    'los eventos condition disponibles. Los descartes canonicos se ' ...
    'aplican a las metricas y resumenes, no a la referencia basal.'];
Metadata.MeanTop10PctOriginalName = 'MeanPeak';
Metadata.TTPPctExcludedReason = [ ...
    'Duplicado deterministico de TTP_s en una ventana fija de 3 s.'];

wideCSV = fullfile(outputDir, ...
    'semg_amplitude_canonical_per_trial_3s.csv');
longCSV = fullfile(outputDir, ...
    'semg_amplitude_canonical_per_trial_long_3s.csv');
summaryCSV = fullfile(outputDir, ...
    'semg_amplitude_canonical_subject_block_3s.csv');
dictionaryCSV = fullfile(outputDir, ...
    'semg_amplitude_metric_dictionary_3s.csv');
outputMAT = fullfile(outputDir, ...
    'semg_amplitude_canonical_3s.mat');
reproductionCSV = fullfile(qualityDir, ...
    'semg_amplitude_reproduction_check_3s.csv');

writetable(AmplitudeTrialsCanonical, wideCSV);
writetable(AmplitudeTrialsCanonicalLong, longCSV);
writetable(AmplitudeSubjectBlock, summaryCSV);
writetable(MetricDictionary, dictionaryCSV);
writetable(ReproductionCheck, reproductionCSV);
save(outputMAT, 'AmplitudeTrialsCanonical', ...
    'AmplitudeTrialsCanonicalLong', 'AmplitudeSubjectBlock', ...
    'MetricDictionary', 'ReproductionCheck', 'Metadata');

fprintf('\n=== CONTROL PRINCIPAL ===\n');
fprintf('Trials canonicos: %d (esperado: 1209)\n', nTrials);
fprintf('Filas trial x musculo: %d (esperado: 2418)\n', ...
    height(AmplitudeTrialsCanonicalLong));
fprintf('Sujetos: %d (esperado: 27)\n', ...
    numel(unique(TrialMask.Subject)));
fprintf('Sujeto x bloque: %d (esperado: 81)\n', height(subjectBlocks));
fprintf('Sujeto x bloque x musculo: %d (esperado: 162)\n', ...
    height(AmplitudeSubjectBlock));

fprintf('\n=== REPRODUCCION DE VALORES ORIGINALES ===\n');
disp(ReproductionCheck);

fprintf('\nPASO EMG 01 COMPLETADO.\n');
fprintf('Tabla principal por trial:\n  %s\n', wideCSV);
fprintf('Resumen sujeto x bloque x musculo:\n  %s\n', summaryCSV);
fprintf('Control de reproduccion:\n  %s\n', reproductionCSV);

function assert_variables(T, required, tableLabel)
missing = setdiff(required, T.Properties.VariableNames);
if ~isempty(missing)
    error('%s no contiene las variables: %s', ...
        tableLabel, strjoin(missing, ', '));
end
end
