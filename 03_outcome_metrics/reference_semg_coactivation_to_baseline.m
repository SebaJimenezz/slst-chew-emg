% Diferencias de coactivación respecto de Baseline.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

scriptPath = mfilename('fullpath');
if isempty(scriptPath)
    error('Ejecute este archivo guardado directamente desde MATLAB.');
end
codeDir = fileparts(scriptPath);
projectDir = slst_path('final');

inputFile = fullfile(projectDir,'03_resultados','semg', ...
    'coactivacion_rms_020_320', ...
    'semg_coactivation_RMS50_canonical_per_trial_020_320.csv');
outputDir = fullfile(projectDir,'03_resultados','semg', ...
    'coactivacion_rms_020_320','normalizacion_B1');
qualityDir = fullfile(projectDir,'06_control_calidad');

if ~isfolder(outputDir), mkdir(outputDir); end
if ~isfolder(qualityDir), mkdir(qualityDir); end
if ~isfile(inputFile), error('Falta la tabla:\n%s',inputFile); end

fprintf('\n=== PASO EMG 07: NORMALIZACION B1 DE COACTIVACION ===\n');
fprintf('Entrada: %s\n',inputFile);

T = readtable(inputFile,'TextType','string');
metrics = {'CCI_Rudolph_Mean','CCI_Rudolph_Peak', ...
    'CCI_Rudolph_TTP_s_from_onset','Overlap_pct', ...
    'CCI_FalconerWinter'};
metricRoles = {'Principal','Secundaria','Exploratoria','Secundaria', ...
    'Sensibilidad historica'};
deltaMetrics = strcat(metrics,'_dB1');

required = [{'TrialKey','Subject','Group','Block','ExperimentalTrial', ...
    'EMGTrial','RMSWindowRequested_ms','AnalysisStart_s', ...
    'AnalysisEnd_s'},metrics];
assert_variables(T,required,'tabla canonica de coactivacion');

T.Subject = upper(string(T.Subject));
T.Group = lower(string(T.Group));
T.Block = upper(string(T.Block));
T.TrialKey = string(T.TrialKey);

if height(T) ~= 1209 || numel(unique(T.TrialKey)) ~= 1209
    error('La tabla debe contener exactamente 1.209 TrialKey unicos.');
end
if numel(unique(T.Subject)) ~= 27 || ...
        height(unique(T(:,{'Subject','Block'}),'rows')) ~= 81
    error('La tabla no conserva 27 sujetos y 81 sujeto x bloque.');
end
if any(T.RMSWindowRequested_ms ~= 50) || ...
        any(abs(T.AnalysisStart_s-0.2)>1e-12) || ...
        any(abs(T.AnalysisEnd_s-3.2)>1e-12)
    error('La tabla no corresponde a RMS50 y ventana 0.2-3.2 s.');
end
for m = 1:numel(metrics)
    if any(~isfinite(T.(metrics{m})))
        error('%s contiene valores no finitos.',metrics{m});
    end
end

baselineKeys = unique(T(T.Block=="B1",{'Subject','Group'}), ...
    'rows','stable');
if height(baselineKeys) ~= 27
    error('Se esperaban 27 referencias B1; hay %d.',height(baselineKeys));
end

CoactivationB1Canonical = baselineKeys;
CoactivationB1Canonical.N_B1_trials = zeros(27,1);
for m = 1:numel(metrics)
    CoactivationB1Canonical.(['B1_' metrics{m}]) = nan(27,1);
end

for i = 1:height(CoactivationB1Canonical)
    idx = T.Subject==CoactivationB1Canonical.Subject(i) & T.Block=="B1";
    CoactivationB1Canonical.N_B1_trials(i) = sum(idx);
    if ~any(idx)
        error('No hay trials B1 para %s.',CoactivationB1Canonical.Subject(i));
    end
    if numel(unique(T.Group(idx)))~=1 || ...
            unique(T.Group(idx))~=CoactivationB1Canonical.Group(i)
        error('Group inconsistente en %s.',CoactivationB1Canonical.Subject(i));
    end
    for m = 1:numel(metrics)
        CoactivationB1Canonical.(['B1_' metrics{m}])(i) = ...
            mean(T.(metrics{m})(idx));
    end
end
CoactivationB1Canonical = sortrows(CoactivationB1Canonical,'Subject');

T.B1_NTrials = nan(height(T),1);
for m = 1:numel(metrics)
    T.(['B1_' metrics{m}]) = nan(height(T),1);
end

for i = 1:height(CoactivationB1Canonical)
    idx = T.Subject==CoactivationB1Canonical.Subject(i);
    if any(T.Group(idx)~=CoactivationB1Canonical.Group(i))
        error('Group cambia entre bloques para %s.', ...
            CoactivationB1Canonical.Subject(i));
    end
    T.B1_NTrials(idx) = CoactivationB1Canonical.N_B1_trials(i);
    for m = 1:numel(metrics)
        T.(['B1_' metrics{m}])(idx) = ...
            CoactivationB1Canonical.(['B1_' metrics{m}])(i);
    end
end

CoactivationTrialsNormB1 = T(ismember(T.Block,["B2","B3"]),:);
for m = 1:numel(metrics)
    CoactivationTrialsNormB1.(deltaMetrics{m}) = ...
        CoactivationTrialsNormB1.(metrics{m}) - ...
        CoactivationTrialsNormB1.(['B1_' metrics{m}]);
end
CoactivationTrialsNormB1 = sortrows(CoactivationTrialsNormB1, ...
    {'Subject','Block','ExperimentalTrial'});

if height(CoactivationTrialsNormB1) ~= 807 || ...
        numel(unique(CoactivationTrialsNormB1.TrialKey)) ~= 807
    error('Se esperaban 807 trials B2/B3 unicos.');
end
if height(unique(CoactivationTrialsNormB1(:, ...
        {'Subject','Block'}),'rows')) ~= 54
    error('Se esperaban 54 combinaciones sujeto x bloque B2/B3.');
end
for m = 1:numel(deltaMetrics)
    if any(~isfinite(CoactivationTrialsNormB1.(deltaMetrics{m})))
        error('%s contiene valores no finitos.',deltaMetrics{m});
    end
end

metric = string(metrics(:));
maxAbsDifference = nan(numel(metrics),1);
meanAbsDifference = nan(numel(metrics),1);
for m = 1:numel(metrics)
    reconstructed = CoactivationTrialsNormB1.(deltaMetrics{m}) + ...
        CoactivationTrialsNormB1.(['B1_' metrics{m}]);
    d = abs(reconstructed-CoactivationTrialsNormB1.(metrics{m}));
    maxAbsDifference(m) = max(d);
    meanAbsDifference(m) = mean(d);
end
NormalizationCheck = table(metric,maxAbsDifference,meanAbsDifference, ...
    'VariableNames',{'Metric','MaximumReconstructionDifference', ...
    'MeanReconstructionDifference'});
if any(maxAbsDifference>1e-10)
    disp(NormalizationCheck);
    error('La reconstruccion desde delta B1 excede la tolerancia.');
end

summaryKeys = unique(CoactivationTrialsNormB1(:, ...
    {'Subject','Group','Block'}),'rows','stable');
if height(summaryKeys) ~= 54
    error('Se esperaban 54 filas sujeto x bloque.');
end
nTrials = zeros(54,1);
summaryValues = nan(54,2*numel(deltaMetrics));
for i = 1:height(summaryKeys)
    idx = CoactivationTrialsNormB1.Subject==summaryKeys.Subject(i) & ...
        CoactivationTrialsNormB1.Block==summaryKeys.Block(i);
    nTrials(i) = sum(idx);
    c = 0;
    for m = 1:numel(deltaMetrics)
        v = CoactivationTrialsNormB1.(deltaMetrics{m})(idx);
        c=c+1; summaryValues(i,c)=mean(v);
        c=c+1; summaryValues(i,c)=median(v);
    end
end
CoactivationNormB1SubjectBlock = summaryKeys;
CoactivationNormB1SubjectBlock.NIncludedTrials = nTrials;
c = 0;
for m = 1:numel(deltaMetrics)
    c=c+1;
    CoactivationNormB1SubjectBlock.([deltaMetrics{m} '_mean']) = ...
        summaryValues(:,c);
    c=c+1;
    CoactivationNormB1SubjectBlock.([deltaMetrics{m} '_median']) = ...
        summaryValues(:,c);
end
CoactivationNormB1SubjectBlock = sortrows( ...
    CoactivationNormB1SubjectBlock,{'Subject','Block'});

MetricDictionaryNormB1 = table(string(deltaMetrics(:)), ...
    string(metricRoles(:)), ...
    ["amplitud normalizada, diferencia vs B1"; ...
     "amplitud normalizada, diferencia vs B1"; ...
     "segundos respecto de B1"; ...
     "puntos porcentuales respecto de B1"; ...
     "diferencia 0-1 respecto de B1"], ...
    'VariableNames',{'Metric','AnalysisRole','Units'});

Metadata = struct();
Metadata.ModelInput = 'B2 and B3 canonical trials only';
Metadata.Baseline = 'Mean of canonical B1 trials by Subject';
Metadata.Normalization = 'Absolute difference: trial value minus B1 mean';
Metadata.AnalysisWindow_s = [0.2 3.2];
Metadata.RMSWindow_ms = 50;
Metadata.NCanonicalTrialsAllBlocks = 1209;
Metadata.NNormalizedTrialsB2B3 = 807;
Metadata.KnownDuplicateDecision = 'Use the archived canonical inclusion mask for each subject baseline.';

perTrialCSV = fullfile(outputDir, ...
    'semg_coactivation_RMS50_canonical_normB1_per_trial_020_320.csv');
baselineCSV = fullfile(outputDir, ...
    'semg_coactivation_RMS50_canonical_B1_reference_020_320.csv');
summaryCSV = fullfile(outputDir, ...
    'semg_coactivation_RMS50_canonical_normB1_subject_block_020_320.csv');
dictionaryCSV = fullfile(outputDir, ...
    'semg_coactivation_RMS50_normB1_metric_dictionary_020_320.csv');
qualityCSV = fullfile(qualityDir, ...
    'semg_coactivation_RMS50_canonical_normB1_check_020_320.csv');
outputMAT = fullfile(outputDir, ...
    'semg_coactivation_RMS50_canonical_normB1_020_320.mat');

writetable(CoactivationTrialsNormB1,perTrialCSV);
writetable(CoactivationB1Canonical,baselineCSV);
writetable(CoactivationNormB1SubjectBlock,summaryCSV);
writetable(MetricDictionaryNormB1,dictionaryCSV);
writetable(NormalizationCheck,qualityCSV);
save(outputMAT,'CoactivationTrialsNormB1','CoactivationB1Canonical', ...
    'CoactivationNormB1SubjectBlock','MetricDictionaryNormB1', ...
    'NormalizationCheck','Metadata');

fprintf('\n=== CONTROL PRINCIPAL ===\n');
fprintf('Referencias B1 por sujeto: %d (esperado: 27)\n', ...
    height(CoactivationB1Canonical));
fprintf('Trials B2/B3 normalizados: %d (esperado: 807)\n', ...
    height(CoactivationTrialsNormB1));
fprintf('Sujetos: %d (esperado: 27)\n', ...
    numel(unique(CoactivationTrialsNormB1.Subject)));
fprintf('Sujeto x bloque B2/B3: %d (esperado: 54)\n', ...
    height(CoactivationNormB1SubjectBlock));

fprintf('\n=== CONTROL DE TRANSFORMACION ===\n');
disp(NormalizationCheck);

fprintf('\nPASO EMG 07 COMPLETADO.\n');
fprintf('Tabla normalizada por trial:\n  %s\n',perTrialCSV);
fprintf('Referencia B1:\n  %s\n',baselineCSV);
fprintf('Resumen sujeto x bloque:\n  %s\n',summaryCSV);

function assert_variables(T,required,label)
missing = setdiff(required,T.Properties.VariableNames);
if ~isempty(missing)
    error('%s no contiene: %s',label,strjoin(missing,', '));
end
end
