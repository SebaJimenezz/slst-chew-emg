% CCI/coactivación en 0.2–3.2 s; requiere comparación histórica.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

scriptPath = mfilename('fullpath');
if isempty(scriptPath)
    error('Ejecute este archivo guardado directamente desde MATLAB.');
end

codeDir = fileparts(scriptPath);
projectDir = slst_path('final');
eegRoot = slst_path('eeg');

maskFile = fullfile(projectDir,'08_integracion', ...
    'analysis_trial_mask_3s.csv');
emgFile = fullfile(eegRoot,'Files','EMG_bipolar','emg_norm_SLST.mat');
historicCanonicalFile = fullfile(projectDir,'03_resultados','semg', ...
    'coactivacion','semg_coactivation_canonical_per_trial_3s.csv');

outputDir = fullfile(projectDir,'03_resultados','semg', ...
    'coactivacion_rms_020_320');
qualityDir = fullfile(projectDir,'06_control_calidad');
if ~isfolder(outputDir), mkdir(outputDir); end
if ~isfolder(qualityDir), mkdir(qualityDir); end

requiredFiles = {maskFile,emgFile,historicCanonicalFile};
for iFile = 1:numel(requiredFiles)
    if ~isfile(requiredFiles{iFile})
        error('Falta el archivo:\n%s',requiredFiles{iFile});
    end
end

fprintf('\n=== PASO EMG 04: COACTIVACION CANONICA TA-GM (0.2-3.2 s) ===\n');
fprintf('Fuente unica: emg_norm_SLST.mat\n');

analysisStart_s = 0.200;
analysisDuration_s = 3.000;
analysisEnd_s = analysisStart_s+analysisDuration_s;
technicalExtractionEnd_s = 4.000;

rmsWindowsRequested_ms = [25 50 100];
primaryRMSWindow_ms = 50;
overlapFractionOfTrialMaximum = 0.20;

expectedSamplingRate_Hz = 1024;
expectedTrials = 1209;
expectedSubjects = 27;
expectedSubjectBlocks = 81;
historicTolerance = 1e-10;
epsDenominator = 1e-12;

Mask = readtable(maskFile,'TextType','string');
requiredMask = {'TrialKey','Subject','Group','Block','ExperimentalTrial', ...
    'EMGTrial','AnalysisWindow_s','IncludeCoactivation'};
assert_variables(Mask,requiredMask,'mascara canonica');

Mask.Subject = string(Mask.Subject);
Mask.Group = string(Mask.Group);
Mask.Block = string(Mask.Block);
Mask.TrialKey = string(Mask.TrialKey);

keep = logical(Mask.IncludeCoactivation) & Mask.AnalysisWindow_s == 3;
Mask = sortrows(Mask(keep,:),{'Subject','Block','ExperimentalTrial'});

if height(Mask) ~= expectedTrials
    error('Se esperaban %d trials canonicos y se encontraron %d.', ...
        expectedTrials,height(Mask));
end
if any(Mask.ExperimentalTrial ~= Mask.EMGTrial)
    error('ExperimentalTrial y EMGTrial no coinciden en toda la mascara.');
end
if height(unique(Mask(:,{'Subject','Block','ExperimentalTrial'}),'rows')) ...
        ~= expectedTrials
    error('La mascara contiene llaves duplicadas.');
end

subjectBlocks = unique(Mask(:,{'Subject','Group','Block'}),'rows');
if numel(unique(Mask.Subject)) ~= expectedSubjects || ...
        height(subjectBlocks) ~= expectedSubjectBlocks
    error('La mascara no conserva 27 sujetos y 81 sujeto x bloque.');
end

S = load(emgFile,'emg_norm_SLST');
if ~isfield(S,'emg_norm_SLST')
    error('%s no contiene emg_norm_SLST.',emgFile);
end
emg_norm_SLST = S.emg_norm_SLST;

n = height(Mask);
nW = numel(rmsWindowsRequested_ms);
nLong = n*nW;

longTrialKey = strings(nLong,1);
longSubject = strings(nLong,1);
longGroup = strings(nLong,1);
longBlock = strings(nLong,1);
longExperimentalTrial = nan(nLong,1);
longEMGTrial = nan(nLong,1);
longRequested_ms = nan(nLong,1);
longActual_ms = nan(nLong,1);
longBaselineMedianTA = nan(nLong,1);
longBaselineMedianGM = nan(nLong,1);
longThresholdTA = nan(nLong,1);
longThresholdGM = nan(nLong,1);
longRudolphMean = nan(nLong,1);
longRudolphPeak = nan(nLong,1);
longTTPOnset = nan(nLong,1);
longTTPWindow = nan(nLong,1);
longOverlap_s = nan(nLong,1);
longOverlap_pct = nan(nLong,1);
longFW = nan(nLong,1);
longFW_pct = nan(nLong,1);

primarySamples = round(analysisDuration_s*expectedSamplingRate_Hz);
PrimaryRudolphCurves = nan(n,primarySamples,'single');
PrimaryTime_s = single((round(analysisStart_s*expectedSamplingRate_Hz)+ ...
    (0:primarySamples-1))/expectedSamplingRate_Hz);

historicFW = nan(n,1);
historicOverlap_pct = nan(n,1);

longRow = 0;
for i = 1:n
    subject = char(Mask.Subject(i));
    block = char(Mask.Block(i));
    trial = Mask.EMGTrial(i);

    if ~isfield(emg_norm_SLST,subject) || ...
            ~isfield(emg_norm_SLST.(subject),block)
        error('No existe %s-%s en emg_norm_SLST.',subject,block);
    end
    B = emg_norm_SLST.(subject).(block);
    fs = double(B.srate);
    if ~isfinite(fs) || abs(fs-expectedSamplingRate_Hz) > 1e-9
        error('Frecuencia inesperada en %s-%s: %.12g Hz.', ...
            subject,block,fs);
    end

    labels = string(B.chanlabels);
    idxTA = find(strcmpi(labels,'TA'));
    idxGM = find(strcmpi(labels,'GM'));
    if numel(idxTA) ~= 1 || numel(idxGM) ~= 1
        error('%s-%s no contiene exactamente un canal TA y un GM.', ...
            subject,block);
    end
    if trial < 1 || trial > numel(B.trials)
        error('Trial %d inexistente en %s-%s.',trial,subject,block);
    end
    if ~isfield(B,'baseline_median') || ...
            numel(B.baseline_median) < max(idxTA,idxGM)
        error('%s-%s no conserva baseline_median completo.',subject,block);
    end
    baselineMedianTA = double(B.baseline_median(idxTA));
    baselineMedianGM = double(B.baseline_median(idxGM));
    if ~isfinite(baselineMedianTA) || ~isfinite(baselineMedianGM) || ...
            baselineMedianTA <= 0 || baselineMedianGM <= 0
        error('baseline_median invalido en %s-%s.',subject,block);
    end

    X = double(B.trials(trial).data_norm);
    nTechnical = round(technicalExtractionEnd_s*fs);
    if size(X,2) < nTechnical
        error('%s-%s trial %d no contiene 0-4 s completos.', ...
            subject,block,trial);
    end

    xTA = abs(X(idxTA,1:nTechnical));
    xGM = abs(X(idxGM,1:nTechnical));
    if any(~isfinite(xTA)) || any(~isfinite(xGM))
        error('Senal no finita en %s-%s trial %d.',subject,block,trial);
    end

    nHistoric = round(3*fs);
    oldTA = xTA(1:nHistoric);
    oldGM = xGM(1:nHistoric);
    oldDenominator = sum(oldTA)+sum(oldGM);
    if oldDenominator > epsDenominator
        historicFW(i) = 2*sum(min(oldTA,oldGM))/oldDenominator;
    end
    oldThresholdTA = overlapFractionOfTrialMaximum*max(oldTA);
    oldThresholdGM = overlapFractionOfTrialMaximum*max(oldGM);
    historicOverlap_pct(i) = 100*mean( ...
        oldTA >= oldThresholdTA & oldGM >= oldThresholdGM);

    analysisStartSample = round(analysisStart_s*fs)+1;
    nAnalysisSamples = round(analysisDuration_s*fs);
    analysisEndSample = analysisStartSample+nAnalysisSamples-1;

    for iW = 1:nW
        requested_ms = rmsWindowsRequested_ms(iW);
        windowSamples = odd_window_samples(requested_ms/1000,fs);
        actual_ms = 1000*windowSamples/fs;

        envTAFull = centered_rms(xTA,windowSamples);
        envGMFull = centered_rms(xGM,windowSamples);
        envTA = envTAFull(analysisStartSample:analysisEndSample);
        envGM = envGMFull(analysisStartSample:analysisEndSample);

        lowEnvelope = min(envTA,envGM);
        highEnvelope = max(envTA,envGM);
        CCI_Rudolph_t = zeros(size(highEnvelope));
        validHigh = highEnvelope > epsDenominator;
        CCI_Rudolph_t(validHigh) = ...
            (lowEnvelope(validHigh)./highEnvelope(validHigh)).* ...
            (envTA(validHigh)+envGM(validHigh));

        rudolphMean = mean(CCI_Rudolph_t);
        [rudolphPeak,peakIndex] = max(CCI_Rudolph_t);
        ttpFromOnset = (analysisStartSample+peakIndex-2)/fs;
        ttpFromWindow = (peakIndex-1)/fs;

        thresholdTA = overlapFractionOfTrialMaximum*max(envTA);
        thresholdGM = overlapFractionOfTrialMaximum*max(envGM);
        overlap = envTA >= thresholdTA & envGM >= thresholdGM;
        overlap_s = sum(overlap)/fs;
        overlap_pct = 100*mean(overlap);

        fwDenominator = sum(envTA)+sum(envGM);
        fw = NaN;
        if fwDenominator > epsDenominator
            fw = 2*sum(min(envTA,envGM))/fwDenominator;
        end

        longRow = longRow+1;
        longTrialKey(longRow) = Mask.TrialKey(i);
        longSubject(longRow) = Mask.Subject(i);
        longGroup(longRow) = Mask.Group(i);
        longBlock(longRow) = Mask.Block(i);
        longExperimentalTrial(longRow) = Mask.ExperimentalTrial(i);
        longEMGTrial(longRow) = trial;
        longRequested_ms(longRow) = requested_ms;
        longActual_ms(longRow) = actual_ms;
        longBaselineMedianTA(longRow) = baselineMedianTA;
        longBaselineMedianGM(longRow) = baselineMedianGM;
        longThresholdTA(longRow) = thresholdTA;
        longThresholdGM(longRow) = thresholdGM;
        longRudolphMean(longRow) = rudolphMean;
        longRudolphPeak(longRow) = rudolphPeak;
        longTTPOnset(longRow) = ttpFromOnset;
        longTTPWindow(longRow) = ttpFromWindow;
        longOverlap_s(longRow) = overlap_s;
        longOverlap_pct(longRow) = overlap_pct;
        longFW(longRow) = fw;
        longFW_pct(longRow) = 100*fw;

        if requested_ms == primaryRMSWindow_ms
            PrimaryRudolphCurves(i,:) = single(CCI_Rudolph_t);
        end
    end
end

CoactivationSensitivity = table(longTrialKey,longSubject,longGroup, ...
    longBlock,longExperimentalTrial,longEMGTrial,longRequested_ms, ...
    longActual_ms,longBaselineMedianTA,longBaselineMedianGM, ...
    longThresholdTA,longThresholdGM,longRudolphMean,longRudolphPeak, ...
    longTTPOnset,longTTPWindow,longOverlap_s,longOverlap_pct,longFW, ...
    longFW_pct,'VariableNames', ...
    {'TrialKey','Subject','Group','Block','ExperimentalTrial','EMGTrial', ...
     'RMSWindowRequested_ms','RMSWindowActual_ms','BaselineMedianTA_raw', ...
     'BaselineMedianGM_raw','OverlapThresholdTA','OverlapThresholdGM', ...
     'CCI_Rudolph_Mean','CCI_Rudolph_Peak', ...
     'CCI_Rudolph_TTP_s_from_onset','CCI_Rudolph_TTP_s_from_window', ...
     'Overlap_s','Overlap_pct','CCI_FalconerWinter', ...
     'CCI_FalconerWinter_pct'});

primaryRows = CoactivationSensitivity.RMSWindowRequested_ms == ...
    primaryRMSWindow_ms;
CoactivationTrialsCanonical = CoactivationSensitivity(primaryRows,:);
CoactivationTrialsCanonical.AnalysisStart_s = ...
    repmat(analysisStart_s,height(CoactivationTrialsCanonical),1);
CoactivationTrialsCanonical.AnalysisEnd_s = ...
    repmat(analysisEnd_s,height(CoactivationTrialsCanonical),1);
CoactivationTrialsCanonical.AnalysisDuration_s = ...
    repmat(analysisDuration_s,height(CoactivationTrialsCanonical),1);
CoactivationTrialsCanonical.OverlapFractionOfTrialMaximum = ...
    repmat(overlapFractionOfTrialMaximum, ...
    height(CoactivationTrialsCanonical),1);
CoactivationTrialsCanonical = movevars(CoactivationTrialsCanonical, ...
    {'AnalysisStart_s','AnalysisEnd_s','AnalysisDuration_s', ...
     'OverlapFractionOfTrialMaximum'},'After','RMSWindowActual_ms');

if height(CoactivationTrialsCanonical) ~= expectedTrials || ...
        height(CoactivationSensitivity) ~= expectedTrials*nW
    error('Numero inesperado de filas en las tablas de salida.');
end
if any(~isfinite(CoactivationTrialsCanonical.CCI_Rudolph_Mean)) || ...
        any(~isfinite(CoactivationTrialsCanonical.CCI_Rudolph_Peak)) || ...
        any(~isfinite(CoactivationTrialsCanonical.CCI_FalconerWinter))
    error('Existen metricas principales no finitas.');
end
if any(CoactivationTrialsCanonical.CCI_Rudolph_Mean < 0) || ...
        any(CoactivationTrialsCanonical.CCI_Rudolph_Peak < 0)
    error('Rudolph contiene valores negativos.');
end
if any(CoactivationTrialsCanonical.CCI_FalconerWinter < 0 | ...
        CoactivationTrialsCanonical.CCI_FalconerWinter > 1+1e-12)
    error('Falconer-Winter quedo fuera del rango 0-1.');
end
if any(CoactivationTrialsCanonical.Overlap_pct < 0 | ...
        CoactivationTrialsCanonical.Overlap_pct > 100+1e-12)
    error('Overlap_pct quedo fuera del rango 0-100.');
end
if any(CoactivationTrialsCanonical.CCI_Rudolph_TTP_s_from_onset < ...
        double(PrimaryTime_s(1))-1e-9 | ...
        CoactivationTrialsCanonical.CCI_Rudolph_TTP_s_from_onset > ...
        double(PrimaryTime_s(end))+1e-9)
    error('TTP quedo fuera de la ventana analizada.');
end
if any(~isfinite(PrimaryRudolphCurves),'all')
    error('Las curvas principales de Rudolph contienen valores no finitos.');
end

HistoricReference = readtable(historicCanonicalFile,'TextType','string');
assert_variables(HistoricReference, ...
    {'TrialKey','CI_amp','CI_time_perc'},'referencia historica canonica');
HistoricReference.TrialKey = string(HistoricReference.TrialKey);
HistoricReference = sortrows(HistoricReference,'TrialKey');

HistoricalReproductionPerTrial = table(Mask.TrialKey,historicFW, ...
    historicOverlap_pct,'VariableNames', ...
    {'TrialKey','Recomputed_FalconerWinter_rawrect_0_3', ...
     'Recomputed_Overlap20Max_pct_0_3'});
HistoricalReproductionPerTrial = sortrows(HistoricalReproductionPerTrial, ...
    'TrialKey');
if height(HistoricReference) ~= expectedTrials || ...
        ~isequal(HistoricReference.TrialKey, ...
                 HistoricalReproductionPerTrial.TrialKey)
    error('Las llaves historicas no coinciden con las 1.209 canonicas.');
end

HistoricalReproductionPerTrial.Reference_CI_amp = ...
    HistoricReference.CI_amp;
HistoricalReproductionPerTrial.Reference_CI_time_perc = ...
    HistoricReference.CI_time_perc;
HistoricalReproductionPerTrial.AbsDifference_FalconerWinter = abs( ...
    HistoricalReproductionPerTrial.Recomputed_FalconerWinter_rawrect_0_3- ...
    HistoricReference.CI_amp);
HistoricalReproductionPerTrial.AbsDifference_Overlap = abs( ...
    HistoricalReproductionPerTrial.Recomputed_Overlap20Max_pct_0_3- ...
    HistoricReference.CI_time_perc);

HistoricalReproductionSummary = table( ...
    ["FalconerWinter_rawrect_0_3";"Overlap20Max_pct_0_3"], ...
    [max(HistoricalReproductionPerTrial.AbsDifference_FalconerWinter); ...
     max(HistoricalReproductionPerTrial.AbsDifference_Overlap)], ...
    [mean(HistoricalReproductionPerTrial.AbsDifference_FalconerWinter); ...
     mean(HistoricalReproductionPerTrial.AbsDifference_Overlap)], ...
    [sum(HistoricalReproductionPerTrial.AbsDifference_FalconerWinter > ...
         historicTolerance); ...
     sum(HistoricalReproductionPerTrial.AbsDifference_Overlap > ...
         historicTolerance)], ...
    'VariableNames',{'Metric','MaximumAbsoluteDifference', ...
    'MeanAbsoluteDifference','NAboveTolerance_1e_10'});

if any(HistoricalReproductionSummary.MaximumAbsoluteDifference > 1e-8)
    disp(HistoricalReproductionSummary);
    error('No se reprodujo exactamente el calculo historico de control.');
end

summaryKeys = unique(CoactivationTrialsCanonical(:, ...
    {'Subject','Group','Block'}),'rows','stable');
summaryMetrics = {'CCI_Rudolph_Mean','CCI_Rudolph_Peak', ...
    'CCI_Rudolph_TTP_s_from_onset','Overlap_pct','CCI_FalconerWinter'};
nSummary = height(summaryKeys);
nIncludedTrials = zeros(nSummary,1);
summaryValues = nan(nSummary,3*numel(summaryMetrics));

for i = 1:nSummary
    idx = CoactivationTrialsCanonical.Subject == summaryKeys.Subject(i) & ...
        CoactivationTrialsCanonical.Block == summaryKeys.Block(i);
    nIncludedTrials(i) = sum(idx);
    column = 0;
    for iMetric = 1:numel(summaryMetrics)
        values = CoactivationTrialsCanonical.(summaryMetrics{iMetric})(idx);
        column=column+1; summaryValues(i,column)=mean(values,'omitnan');
        column=column+1; summaryValues(i,column)=std(values,'omitnan');
        column=column+1; summaryValues(i,column)=median(values,'omitnan');
    end
end

CoactivationSubjectBlock = summaryKeys;
CoactivationSubjectBlock.NIncludedTrials = nIncludedTrials;
for iMetric = 1:numel(summaryMetrics)
    base = 3*(iMetric-1);
    name = summaryMetrics{iMetric};
    CoactivationSubjectBlock.([name '_mean']) = summaryValues(:,base+1);
    CoactivationSubjectBlock.([name '_sd']) = summaryValues(:,base+2);
    CoactivationSubjectBlock.([name '_median']) = summaryValues(:,base+3);
end
CoactivationSubjectBlock = sortrows(CoactivationSubjectBlock, ...
    {'Subject','Block'});
if height(CoactivationSubjectBlock) ~= expectedSubjectBlocks
    error('Se esperaban 81 filas sujeto x bloque; se obtuvieron %d.', ...
        height(CoactivationSubjectBlock));
end

MetricDictionary = table( ...
    ["CCI_Rudolph_Mean";"CCI_Rudolph_Peak"; ...
     "CCI_Rudolph_TTP_s_from_onset";"Overlap_pct"; ...
     "CCI_FalconerWinter"], ...
    ["Principal";"Secundaria";"Exploratoria";"Secundaria"; ...
     "Sensibilidad historica"], ...
    ["amplitud normalizada";"amplitud normalizada";"s";"%";"0-1"], ...
    ["Promedio temporal del CCI de Rudolph"; ...
     "Maximo del CCI de Rudolph"; ...
     "Tiempo del maximo, medido desde SLST_onset"; ...
     "Porcentaje con TA y GM sobre 20% de sus maximos de trial"; ...
     "Dos veces el area de la envolvente menor sobre el area total"], ...
    'VariableNames',{'Metric','AnalysisRole','Units','Definition'});

Metadata = struct();
Metadata.Version = 'coactivation_rms_020_320_mat_only_v2';
Metadata.NCanonicalTrials = expectedTrials;
Metadata.NSubjects = expectedSubjects;
Metadata.NSubjectBlocks = expectedSubjectBlocks;
Metadata.SourceFile = emgFile;
Metadata.UsesSETFiles = false;
Metadata.AnalysisStart_s = analysisStart_s;
Metadata.AnalysisEnd_s = analysisEnd_s;
Metadata.AnalysisDuration_s = analysisDuration_s;
Metadata.TechnicalExtractionWindow_s = [0 technicalExtractionEnd_s];
Metadata.PrimaryRMSWindowRequested_ms = primaryRMSWindow_ms;
Metadata.RMSWindowsSensitivityRequested_ms = rmsWindowsRequested_ms;
Metadata.OverlapDefinition = [ ...
    'TA y GM >=20% del maximo de su propia envolvente RMS dentro de ' ...
    '0.2-3.2 s; calculo muestra a muestra, sin duracion minima adicional'];
Metadata.SignalFiltering = [ ...
    'No se refiltra: emg_norm_SLST procede de sEMG preprocesada ' ...
    '20-450 Hz con filtfilt.'];
Metadata.SignalNormalization = [ ...
    'Se conserva data_norm: normalizacion historica por baseline_median ' ...
    'de cada sujeto-bloque-canal.'];
Metadata.TimeReference = 'Todos los tiempos se expresan desde SLST_onset.';
Metadata.RudolphFormula = ...
    '(low/high)*(TA+GM), muestra a muestra sobre envolventes RMS';
Metadata.FalconerWinterFormula = ...
    '2*sum(min(TA,GM))/sum(TA+GM), sobre envolventes RMS';

trialCSV = fullfile(outputDir, ...
    'semg_coactivation_RMS50_canonical_per_trial_020_320.csv');
summaryCSV = fullfile(outputDir, ...
    'semg_coactivation_RMS50_canonical_subject_block_020_320.csv');
sensitivityCSV = fullfile(outputDir, ...
    'semg_coactivation_RMS25_50_100_sensitivity_per_trial_020_320.csv');
dictionaryCSV = fullfile(outputDir, ...
    'semg_coactivation_metric_dictionary_020_320.csv');
metricsMAT = fullfile(outputDir, ...
    'semg_coactivation_canonical_metrics_020_320.mat');
curvesMAT = fullfile(outputDir, ...
    'semg_CCI_Rudolph_RMS50_curves_canonical_020_320.mat');
historicTrialCSV = fullfile(qualityDir, ...
    'semg_coactivation_historical_reproduction_per_trial.csv');
historicSummaryCSV = fullfile(qualityDir, ...
    'semg_coactivation_historical_reproduction_summary.csv');

writetable(CoactivationTrialsCanonical,trialCSV);
writetable(CoactivationSubjectBlock,summaryCSV);
writetable(CoactivationSensitivity,sensitivityCSV);
writetable(MetricDictionary,dictionaryCSV);
writetable(HistoricalReproductionPerTrial,historicTrialCSV);
writetable(HistoricalReproductionSummary,historicSummaryCSV);

save(metricsMAT,'CoactivationTrialsCanonical','CoactivationSubjectBlock', ...
    'CoactivationSensitivity','MetricDictionary', ...
    'HistoricalReproductionSummary','Metadata','-v7.3');
save(curvesMAT,'PrimaryRudolphCurves','PrimaryTime_s','Mask','Metadata', ...
    '-v7.3');

fprintf('\n=== CONTROL PRINCIPAL ===\n');
fprintf('Fuente: emg_norm_SLST.mat (sin archivos .set)\n');
fprintf('Trials canonicos: %d (esperado: 1209)\n', ...
    height(CoactivationTrialsCanonical));
fprintf('Sujetos: %d (esperado: 27)\n', ...
    numel(unique(CoactivationTrialsCanonical.Subject)));
fprintf('Sujeto x bloque: %d (esperado: 81)\n', ...
    height(CoactivationSubjectBlock));
fprintf('Ventana analizada: %.1f-%.1f s desde SLST_onset (%.1f s)\n', ...
    analysisStart_s,analysisEnd_s,analysisDuration_s);
fprintf('RMS principal solicitado: %g ms\n',primaryRMSWindow_ms);
fprintf('Overlap: ambos musculos >= %.0f%% de su maximo de trial\n', ...
    100*overlapFractionOfTrialMaximum);
fprintf('Filas de sensibilidad: %d (1209 x 3)\n', ...
    height(CoactivationSensitivity));
fprintf('Curvas Rudolph guardadas: %d x %d\n', ...
    size(PrimaryRudolphCurves,1),size(PrimaryRudolphCurves,2));

fprintf('\n=== REPRODUCCION DEL METODO HISTORICO (CONTROL) ===\n');
disp(HistoricalReproductionSummary);

fprintf('\n=== RANGO DE LAS METRICAS PRINCIPALES ===\n');
for iMetric = 1:numel(summaryMetrics)
    values = CoactivationTrialsCanonical.(summaryMetrics{iMetric});
    fprintf('%-35s min=%g | mediana=%g | max=%g\n', ...
        summaryMetrics{iMetric},min(values),median(values),max(values));
end

fprintf('\nPASO EMG 04 COMPLETADO.\n');
fprintf('Tabla principal por trial:\n  %s\n',trialCSV);
fprintf('Resumen sujeto x bloque:\n  %s\n',summaryCSV);
fprintf('Analisis de sensibilidad:\n  %s\n',sensitivityCSV);
fprintf('Curvas Rudolph para figuras/SPM1D:\n  %s\n',curvesMAT);

function assert_variables(T,required,label)
    missing = setdiff(required,T.Properties.VariableNames);
    if ~isempty(missing)
        error('%s no contiene: %s',label,strjoin(missing,', '));
    end
end

function n = odd_window_samples(window_s,fs)
    n = max(3,round(window_s*fs));
    if mod(n,2) == 0
        n = n+1;
    end
end

function envelope = centered_rms(signal,windowSamples)
    envelope = sqrt(movmean(double(signal).^2,windowSamples,2, ...
        'Endpoints','shrink'));
end
