% Normalización de amplitud a Baseline.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

scriptPath = mfilename('fullpath');
if isempty(scriptPath)
    error('Ejecute este archivo guardado directamente desde MATLAB.');
end
codeDir = fileparts(scriptPath);
projectDir = slst_path('final');

inputFile = fullfile(projectDir, '03_resultados', 'semg', ...
    'amplitud', 'semg_amplitude_canonical_per_trial_long_3s.csv');
outputDir = fullfile(projectDir, '03_resultados', 'semg', ...
    'amplitud', 'normalizacion_B1');
qualityDir = fullfile(projectDir, '06_control_calidad');

if ~isfolder(outputDir), mkdir(outputDir); end
if ~isfolder(qualityDir), mkdir(qualityDir); end
if ~isfile(inputFile)
    error('Falta la tabla canonica de amplitud:\n%s', inputFile);
end

fprintf('\n=== PASO EMG 02C: NORMALIZACION B1 DE AMPLITUD CANONICA ===\n');
fprintf('Entrada: %s\n', inputFile);

T = readtable(inputFile, 'TextType','string');
required = {'TrialKey','Subject','Group','Block','ExperimentalTrial', ...
    'EMGTrial','Muscle','AnalysisWindow_s','RMS','Peak', ...
    'MeanTop10Pct','TTP_s'};
assert_variables(T, required, 'tabla canonica de amplitud');

T = T(T.AnalysisWindow_s == 3, :);
T.Subject = upper(string(T.Subject));
T.Group = lower(string(T.Group));
T.Block = upper(string(T.Block));
T.Muscle = upper(string(T.Muscle));
T.TrialKey = string(T.TrialKey);
T.MeanPeak = T.MeanTop10Pct;
T.TTP_pct = (T.TTP_s / 3) * 100;

if height(T) ~= 2418
    error('Se esperaban 2.418 filas trial x musculo; hay %d.', height(T));
end
if height(unique(T(:,{'TrialKey','Muscle'}),'rows')) ~= height(T)
    error('Existen llaves TrialKey-Muscle duplicadas.');
end
if numel(unique(T.Subject)) ~= 27
    error('Se esperaban 27 sujetos.');
end
if ~isequal(sort(unique(T.Block)), ["B1";"B2";"B3"])
    error('La tabla debe contener exactamente B1, B2 y B3.');
end
if any(~isfinite(T.RMS) | ~isfinite(T.Peak) | ...
        ~isfinite(T.MeanPeak) | ~isfinite(T.TTP_s))
    error('Las metricas canonicas contienen valores no finitos.');
end

baselineKeys = unique(T(T.Block == "B1", ...
    {'Subject','Group','Muscle'}), 'rows', 'stable');
nBaseline = height(baselineKeys);

if nBaseline ~= 54
    error(['Se esperaban 54 baselines (27 sujetos x 2 musculos); ' ...
        'se encontraron %d.'], nBaseline);
end

nB1 = zeros(nBaseline,1);
b1RMS = nan(nBaseline,1);
b1Peak = nan(nBaseline,1);
b1MeanPeak = nan(nBaseline,1);
b1TTP_s = nan(nBaseline,1);
b1TTP_pct = nan(nBaseline,1);

for i = 1:nBaseline
    idx = T.Subject == baselineKeys.Subject(i) & ...
        T.Muscle == baselineKeys.Muscle(i) & T.Block == "B1";
    nB1(i) = sum(idx);
    if nB1(i) < 1
        error('Baseline B1 vacio para %s-%s.', ...
            baselineKeys.Subject(i), baselineKeys.Muscle(i));
    end
    if numel(unique(T.Group(idx))) ~= 1 || ...
            unique(T.Group(idx)) ~= baselineKeys.Group(i)
        error('Group inconsistente en el baseline de %s.', ...
            baselineKeys.Subject(i));
    end
    b1RMS(i) = mean(T.RMS(idx));
    b1Peak(i) = mean(T.Peak(idx));
    b1MeanPeak(i) = mean(T.MeanPeak(idx));
    b1TTP_s(i) = mean(T.TTP_s(idx));
    b1TTP_pct(i) = mean(T.TTP_pct(idx));
end

AmplitudeB1Canonical = baselineKeys;
AmplitudeB1Canonical.N_B1_trials = nB1;
AmplitudeB1Canonical.B1_RMS = b1RMS;
AmplitudeB1Canonical.B1_Peak = b1Peak;
AmplitudeB1Canonical.B1_MeanPeak = b1MeanPeak;
AmplitudeB1Canonical.B1_TTP_s = b1TTP_s;
AmplitudeB1Canonical.B1_TTP_pct = b1TTP_pct;
AmplitudeB1Canonical = sortrows(AmplitudeB1Canonical, ...
    {'Subject','Muscle'});

if any(AmplitudeB1Canonical.B1_RMS <= 0 | ...
        AmplitudeB1Canonical.B1_Peak <= 0 | ...
        AmplitudeB1Canonical.B1_MeanPeak <= 0)
    error('RMS, Peak y MeanPeak basales deben ser estrictamente positivos.');
end

T.B1_NTrials = nan(height(T),1);
T.B1_RMS = nan(height(T),1);
T.B1_Peak = nan(height(T),1);
T.B1_MeanPeak = nan(height(T),1);
T.B1_TTP_s = nan(height(T),1);
T.B1_TTP_pct = nan(height(T),1);

for i = 1:height(AmplitudeB1Canonical)
    idx = T.Subject == AmplitudeB1Canonical.Subject(i) & ...
        T.Muscle == AmplitudeB1Canonical.Muscle(i);
    if any(T.Group(idx) ~= AmplitudeB1Canonical.Group(i))
        error('Group cambia entre bloques para %s.', ...
            AmplitudeB1Canonical.Subject(i));
    end
    T.B1_NTrials(idx) = AmplitudeB1Canonical.N_B1_trials(i);
    T.B1_RMS(idx) = AmplitudeB1Canonical.B1_RMS(i);
    T.B1_Peak(idx) = AmplitudeB1Canonical.B1_Peak(i);
    T.B1_MeanPeak(idx) = AmplitudeB1Canonical.B1_MeanPeak(i);
    T.B1_TTP_s(idx) = AmplitudeB1Canonical.B1_TTP_s(i);
    T.B1_TTP_pct(idx) = AmplitudeB1Canonical.B1_TTP_pct(i);
end

if any(ismissing(T.B1_RMS) | isnan(T.B1_RMS))
    error('Hay filas sin baseline B1 asociado.');
end

AmplitudeTrialsNormB1 = T(ismember(T.Block,["B2","B3"]), :);
epsilon = 1e-6;

AmplitudeTrialsNormB1.RMS_dlog = log( ...
    (AmplitudeTrialsNormB1.RMS + epsilon) ./ ...
    (AmplitudeTrialsNormB1.B1_RMS + epsilon));
AmplitudeTrialsNormB1.Peak_dlog = log( ...
    (AmplitudeTrialsNormB1.Peak + epsilon) ./ ...
    (AmplitudeTrialsNormB1.B1_Peak + epsilon));
AmplitudeTrialsNormB1.MeanPeak_dlog = log( ...
    (AmplitudeTrialsNormB1.MeanPeak + epsilon) ./ ...
    (AmplitudeTrialsNormB1.B1_MeanPeak + epsilon));

AmplitudeTrialsNormB1.RMS_dperc = 100 * ...
    (AmplitudeTrialsNormB1.RMS-AmplitudeTrialsNormB1.B1_RMS) ./ ...
    AmplitudeTrialsNormB1.B1_RMS;
AmplitudeTrialsNormB1.Peak_dperc = 100 * ...
    (AmplitudeTrialsNormB1.Peak-AmplitudeTrialsNormB1.B1_Peak) ./ ...
    AmplitudeTrialsNormB1.B1_Peak;
AmplitudeTrialsNormB1.MeanPeak_dperc = 100 * ...
    (AmplitudeTrialsNormB1.MeanPeak- ...
    AmplitudeTrialsNormB1.B1_MeanPeak) ./ ...
    AmplitudeTrialsNormB1.B1_MeanPeak;

AmplitudeTrialsNormB1.TTP_s_dB1 = ...
    AmplitudeTrialsNormB1.TTP_s-AmplitudeTrialsNormB1.B1_TTP_s;
AmplitudeTrialsNormB1.TTP_pct_dB1 = ...
    AmplitudeTrialsNormB1.TTP_pct-AmplitudeTrialsNormB1.B1_TTP_pct;

AmplitudeTrialsNormB1 = sortrows(AmplitudeTrialsNormB1, ...
    {'Subject','Block','ExperimentalTrial','Muscle'});

if height(AmplitudeTrialsNormB1) ~= 1614
    error(['Se esperaban 1.614 filas B2/B3 x musculo ' ...
        '(807 trials x 2); hay %d.'], height(AmplitudeTrialsNormB1));
end
if any(~isfinite(AmplitudeTrialsNormB1.RMS_dlog) | ...
        ~isfinite(AmplitudeTrialsNormB1.Peak_dlog) | ...
        ~isfinite(AmplitudeTrialsNormB1.MeanPeak_dlog))
    error('La normalizacion genero valores dlog no finitos.');
end

metric = ["RMS";"Peak";"MeanPeak"];
reconstructed = {
    exp(AmplitudeTrialsNormB1.RMS_dlog) .* ...
        (AmplitudeTrialsNormB1.B1_RMS+epsilon)-epsilon;
    exp(AmplitudeTrialsNormB1.Peak_dlog) .* ...
        (AmplitudeTrialsNormB1.B1_Peak+epsilon)-epsilon;
    exp(AmplitudeTrialsNormB1.MeanPeak_dlog) .* ...
        (AmplitudeTrialsNormB1.B1_MeanPeak+epsilon)-epsilon};
observed = {AmplitudeTrialsNormB1.RMS; ...
    AmplitudeTrialsNormB1.Peak; AmplitudeTrialsNormB1.MeanPeak};
maxAbsDifference = nan(3,1);
meanAbsDifference = nan(3,1);
for i = 1:3
    d = abs(reconstructed{i}-observed{i});
    maxAbsDifference(i) = max(d);
    meanAbsDifference(i) = mean(d);
end
NormalizationCheck = table(metric,maxAbsDifference,meanAbsDifference, ...
    'VariableNames', {'Metric','MaximumReconstructionDifference', ...
    'MeanReconstructionDifference'});
if any(maxAbsDifference > 1e-10)
    disp(NormalizationCheck);
    error('La reconstruccion desde dlog excede la tolerancia numerica.');
end

summaryKeys = unique(AmplitudeTrialsNormB1(:, ...
    {'Subject','Group','Block','Muscle'}),'rows','stable');
if height(summaryKeys) ~= 108
    error('Se esperaban 108 combinaciones sujeto-bloque-musculo B2/B3.');
end

summaryMetrics = {'RMS_dlog','Peak_dlog','MeanPeak_dlog', ...
    'RMS_dperc','Peak_dperc','MeanPeak_dperc','TTP_s_dB1'};
nSummary = height(summaryKeys);
nTrials = zeros(nSummary,1);
summaryValues = nan(nSummary,2*numel(summaryMetrics));
for i = 1:nSummary
    idx = AmplitudeTrialsNormB1.Subject == summaryKeys.Subject(i) & ...
        AmplitudeTrialsNormB1.Block == summaryKeys.Block(i) & ...
        AmplitudeTrialsNormB1.Muscle == summaryKeys.Muscle(i);
    nTrials(i) = sum(idx);
    c = 0;
    for m = 1:numel(summaryMetrics)
        values = AmplitudeTrialsNormB1.(summaryMetrics{m})(idx);
        c = c+1; summaryValues(i,c) = mean(values);
        c = c+1; summaryValues(i,c) = median(values);
    end
end

AmplitudeNormB1SubjectBlock = summaryKeys;
AmplitudeNormB1SubjectBlock.NIncludedTrials = nTrials;
c = 0;
for m = 1:numel(summaryMetrics)
    c = c+1;
    AmplitudeNormB1SubjectBlock.([summaryMetrics{m} '_mean']) = ...
        summaryValues(:,c);
    c = c+1;
    AmplitudeNormB1SubjectBlock.([summaryMetrics{m} '_median']) = ...
        summaryValues(:,c);
end
AmplitudeNormB1SubjectBlock = sortrows(AmplitudeNormB1SubjectBlock, ...
    {'Subject','Block','Muscle'});

perTrialCSV = fullfile(outputDir, ...
    'semg_amplitude_canonical_normB1_per_trial_3s.csv');
baselineCSV = fullfile(outputDir, ...
    'semg_amplitude_canonical_B1_reference_3s.csv');
summaryCSV = fullfile(outputDir, ...
    'semg_amplitude_canonical_normB1_subject_block_3s.csv');
outputMAT = fullfile(outputDir, ...
    'semg_amplitude_canonical_normB1_3s.mat');
qualityCSV = fullfile(qualityDir, ...
    'semg_amplitude_canonical_normB1_check_3s.csv');

Metadata = struct();
Metadata.AnalysisWindow_s = 3;
Metadata.Epsilon = epsilon;
Metadata.Baseline = 'Mean of canonical B1 trials by Subject x Muscle';
Metadata.InferenceMetrics = ...
    {'RMS_dlog','Peak_dlog','MeanPeak_dlog'};
Metadata.DisplayMetrics = ...
    {'RMS_dperc','Peak_dperc','MeanPeak_dperc'};
Metadata.ExploratoryTiming = {'TTP_s_dB1','TTP_pct_dB1'};
Metadata.BlocksInNormalizedTable = {'B2','B3'};

writetable(AmplitudeTrialsNormB1, perTrialCSV);
writetable(AmplitudeB1Canonical, baselineCSV);
writetable(AmplitudeNormB1SubjectBlock, summaryCSV);
writetable(NormalizationCheck, qualityCSV);
save(outputMAT, 'AmplitudeTrialsNormB1','AmplitudeB1Canonical', ...
    'AmplitudeNormB1SubjectBlock','NormalizationCheck','Metadata');

fprintf('\n=== CONTROL PRINCIPAL ===\n');
fprintf('Baselines sujeto x musculo: %d (esperado: 54)\n', ...
    height(AmplitudeB1Canonical));
fprintf('Trials canonicos B2/B3: %d (esperado: 807)\n', ...
    numel(unique(AmplitudeTrialsNormB1.TrialKey)));
fprintf('Filas trial x musculo B2/B3: %d (esperado: 1614)\n', ...
    height(AmplitudeTrialsNormB1));
fprintf('Sujetos: %d (esperado: 27)\n', ...
    numel(unique(AmplitudeTrialsNormB1.Subject)));
fprintf('Sujeto x bloque x musculo: %d (esperado: 108)\n', ...
    height(AmplitudeNormB1SubjectBlock));
fprintf('B1: promedio canonico por sujeto y musculo.\n');
fprintf('LMM: RMS/Peak/MeanPeak dlog. Figuras: cambio porcentual.\n');

fprintf('\n=== CONTROL DE TRANSFORMACION ===\n');
disp(NormalizationCheck);

fprintf('\nPASO EMG 02C COMPLETADO.\n');
fprintf('Tabla normalizada por trial:\n  %s\n', perTrialCSV);
fprintf('Referencia B1 canonica:\n  %s\n', baselineCSV);
fprintf('Resumen sujeto x bloque x musculo:\n  %s\n', summaryCSV);

function assert_variables(T, required, label)
missing = setdiff(required,T.Properties.VariableNames);
if ~isempty(missing)
    error('%s no contiene: %s',label,strjoin(missing,', '));
end
end
