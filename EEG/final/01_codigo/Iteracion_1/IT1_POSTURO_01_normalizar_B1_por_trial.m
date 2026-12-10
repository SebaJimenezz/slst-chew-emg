% Referencia Baseline y log-ratios No-chew/Chew.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

scriptPath = mfilename('fullpath');
assert(~isempty(scriptPath), ...
    'Ejecute este archivo .m guardado desde MATLAB.');
scriptDir = fileparts(scriptPath);
codeRoot = fileparts(scriptDir);
finalRoot = slst_path('final');

inputFile = fullfile(finalRoot,'05_metricas_posturo','canonicas', ...
    'posturography_metrics_canonical_per_trial_complete.csv');
outputDir = fullfile(finalRoot,'Iteracion_1','02_resultados', ...
    'posturografia_B1');
assert(isfile(inputFile),'No se encuentra la tabla canonica: %s',inputFile);

metricNames = { ...
    'area95_exc_cm2', ...
    'Dmaj_exc_cm','Dmin_exc_cm', ...
    'RMS_ML_COPx_cm','RMS_AP_COPy_cm', ...
    'range_ML_COPx_cm','range_AP_COPy_cm', ...
    'pathLength_cm','meanVelocity_cm_s', ...
    'netDisplacement_cm','meanRadius_cm','maxRadius_cm'};
metricUnits = [ ...
    "cm2";"cm";"cm";"cm";"cm";"cm";"cm"; ...
    "cm";"cm/s";"cm";"cm";"cm"];

T = readtable(inputFile,'TextType','string');
required = [{'Subject','Group','Block','ExperimentalTrial', ...
    'AnalysisTrial','CoPStoredIndex','WindowSeconds'},metricNames];
assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Faltan columnas requeridas en la tabla canonica.');

T.Subject = upper(strtrim(string(T.Subject)));
T.Group = lower(strtrim(string(T.Group)));
T.Block = upper(strtrim(string(T.Block)));
T.TrialKey = compose('%s_%s_T%02d',T.Subject,T.Block, ...
    double(T.ExperimentalTrial));

assert(height(T)==1209,'Se esperaban 1209 trials; hay %d.',height(T));
assert(numel(unique(T.TrialKey))==1209,'Hay TrialKey duplicados.');
assert(numel(unique(T.Subject))==27,'Se esperaban 27 participantes.');
assert(all(ismember(T.Block,["B1","B2","B3"])), ...
    'Se encontro un bloque distinto de B1, B2 o B3.');
assert(all(ismember(T.Group,["placebo","anestesia"])), ...
    'Se encontro un grupo distinto de placebo o anestesia.');
assert(all(isfinite(T.WindowSeconds) & abs(T.WindowSeconds-3)<1e-6), ...
    'No todas las metricas proceden de ventanas de 3 s.');
assert(sum(T.Block=="B1")==402 && ...
       sum(T.Block=="B2")==403 && ...
       sum(T.Block=="B3")==404, ...
    'Los recuentos B1/B2/B3 no corresponden a 402/403/404.');

for m = 1:numel(metricNames)
    metric = metricNames{m};
    values = double(T.(metric));
    assert(all(isfinite(values) & values>0), ...
        ['La metrica %s contiene valores no positivos o no finitos. ' ...
         'No se calculara un log ratio con esos datos.'],metric);
end

subjects = unique(T.Subject,'stable');
nSubjects = numel(subjects);
B1Reference = table(subjects,'VariableNames',{'Subject'});
B1Reference.Group = strings(nSubjects,1);
B1Reference.N_B1_trials = zeros(nSubjects,1);

for m = 1:numel(metricNames)
    B1Reference.(['B1_' metricNames{m}]) = nan(nSubjects,1);
end

for s = 1:nSubjects
    subject = subjects(s);
    subjectRows = T.Subject==subject;
    groups = unique(T.Group(subjectRows));
    assert(numel(groups)==1,'El grupo cambia en %s.',subject);
    B1Reference.Group(s) = groups(1);

    baselineRows = subjectRows & T.Block=="B1";
    assert(any(baselineRows),'No hay trials B1 para %s.',subject);
    B1Reference.N_B1_trials(s) = sum(baselineRows);

    for m = 1:numel(metricNames)
        metric = metricNames{m};
        subjectValues = double(T.(metric));
        referenceName = ['B1_' metric];
        referenceValues = B1Reference.(referenceName);
        referenceValues(s) = mean(subjectValues(baselineRows));
        B1Reference.(referenceName) = referenceValues;
    end
end

assert(sum(B1Reference.Group=="placebo")==15 && ...
       sum(B1Reference.Group=="anestesia")==12, ...
    'Los tamanos de grupo no corresponden a 15 placebo y 12 anestesia.');
assert(sum(B1Reference.N_B1_trials)==402, ...
    'La tabla de referencia B1 no conserva sus 402 trials.');

idColumns = {'TrialKey','Subject','Group','Block', ...
    'ExperimentalTrial','AnalysisTrial','CoPStoredIndex','WindowSeconds'};
D = T(ismember(T.Block,["B2","B3"]),[idColumns,metricNames]);
D = sortrows(D,{'Subject','Block','ExperimentalTrial'});
assert(height(D)==807 && numel(unique(D.TrialKey))==807, ...
    'Se esperaban 807 trials B2/B3 unicos.');

[found,refIndex] = ismember(D.Subject,B1Reference.Subject);
assert(all(found),'Hay trials B2/B3 sin referencia B1.');
assert(all(D.Group==B1Reference.Group(refIndex)), ...
    'El grupo no coincide con la referencia B1.');
D.N_B1_trials = B1Reference.N_B1_trials(refIndex);

maxReconstructionError = zeros(numel(metricNames),1);
minRaw = zeros(numel(metricNames),1);
minB1 = zeros(numel(metricNames),1);
for m = 1:numel(metricNames)
    metric = metricNames{m};
    raw = double(D.(metric));
    baseline = double(B1Reference.(['B1_' metric])(refIndex));
    assert(all(isfinite(baseline) & baseline>0), ...
        'La referencia B1 de %s es invalida.',metric);

    logRatio = log(raw./baseline);
    percentChange = 100*(exp(logRatio)-1);
    assert(all(isfinite(logRatio) & isfinite(percentChange)), ...
        'La normalizacion de %s produjo valores no finitos.',metric);

    D.(['B1_' metric]) = baseline;
    D.([metric '_dlogB1']) = logRatio;
    D.([metric '_changeB1_pct']) = percentChange;

    maxReconstructionError(m) = max(abs(baseline.*exp(logRatio)-raw));
    minRaw(m) = min(raw);
    minB1(m) = min(baseline);
    assert(maxReconstructionError(m) <= ...
        1e-10*max(1,max(abs(raw))), ...
        'La reconstruccion del valor original fallo para %s.',metric);
end

D.netDisplacement_deltaB1_mm = 10*( ...
    D.netDisplacement_cm-D.B1_netDisplacement_cm);
assert(all(isfinite(D.netDisplacement_deltaB1_mm)), ...
    'El cambio absoluto de desplazamiento neto contiene valores invalidos.');

SB = unique(D(:,{'Subject','Group','Block'}),'rows','stable');
SB = sortrows(SB,{'Subject','Block'});
SB.NTrials = zeros(height(SB),1);
SB.N_B1_trials = zeros(height(SB),1);
for m = 1:numel(metricNames)
    metric = metricNames{m};
    SB.(['MeanLogRatio_' metric]) = nan(height(SB),1);
    SB.(['PctFromMeanLogRatio_' metric]) = nan(height(SB),1);
end
SB.MeanNetDisplacement_deltaB1_mm = nan(height(SB),1);

for k = 1:height(SB)
    idx = D.Subject==SB.Subject(k) & D.Block==SB.Block(k);
    assert(any(idx),'Faltan trials para %s %s.', ...
        SB.Subject(k),SB.Block(k));
    SB.NTrials(k) = sum(idx);
    firstIndex = find(idx,1);
    SB.N_B1_trials(k) = D.N_B1_trials(firstIndex);
    for m = 1:numel(metricNames)
        metric = metricNames{m};
        trialLogRatios = D.([metric '_dlogB1']);
        meanLog = mean(trialLogRatios(idx));
        meanLogName = ['MeanLogRatio_' metric];
        meanLogValues = SB.(meanLogName);
        meanLogValues(k) = meanLog;
        SB.(meanLogName) = meanLogValues;
        meanPctName = ['PctFromMeanLogRatio_' metric];
        meanPctValues = SB.(meanPctName);
        meanPctValues(k) = 100*(exp(meanLog)-1);
        SB.(meanPctName) = meanPctValues;
    end
    SB.MeanNetDisplacement_deltaB1_mm(k) = ...
        mean(D.netDisplacement_deltaB1_mm(idx));
end

assert(height(SB)==54 && sum(SB.NTrials)==807, ...
    'El resumen sujeto x bloque no conserva los 807 trials.');

MetricDictionary = table(string(metricNames(:)),metricUnits, ...
    repmat("Media aritmetica de los trials B1 del sujeto", ...
           numel(metricNames),1), ...
    repmat("log(trial/B1_mean)",numel(metricNames),1), ...
    repmat("100*(exp(dlogB1)-1)",numel(metricNames),1), ...
    'VariableNames',{'RawMetric','RawUnit','B1Reference', ...
                     'LogRatioFormula','PercentFormula'});

QC = table(string(metricNames(:)),metricUnits,minRaw,minB1, ...
    maxReconstructionError, ...
    'VariableNames',{'Metric','Unit','MinimumTrialValue', ...
                     'MinimumB1Reference','MaximumReconstructionError'});

if ~isfolder(outputDir); mkdir(outputDir); end
perTrialFile = fullfile(outputDir, ...
    'IT1_posturo_normB1_per_trial_B2B3.csv');
b1File = fullfile(outputDir,'IT1_posturo_B1_reference.csv');
subjectBlockFile = fullfile(outputDir, ...
    'IT1_posturo_normB1_subject_block_B2B3.csv');
dictionaryFile = fullfile(outputDir,'IT1_posturo_metric_dictionary.csv');
qcFile = fullfile(outputDir,'IT1_posturo_normB1_QC.csv');
matFile = fullfile(outputDir,'IT1_posturo_normB1_tables.mat');

writetable(D,perTrialFile);
writetable(B1Reference,b1File);
writetable(SB,subjectBlockFile);
writetable(MetricDictionary,dictionaryFile);
writetable(QC,qcFile);
save(matFile,'D','B1Reference','SB','MetricDictionary','QC','-v7.3');

fprintf('\n=== ITERACION 1: NORMALIZACION POSTUROGRAFICA B1 ===\n');
fprintf('Fuente: %s\n',inputFile);
fprintf('Trials B1 para referencias: %d\n',sum(B1Reference.N_B1_trials));
fprintf('Trials normalizados B2/B3: %d\n',height(D));
fprintf('Participantes: %d | sujeto x bloque: %d\n', ...
    height(B1Reference),height(SB));
fprintf('Tabla principal por trial: %s\n',perTrialFile);
fprintf('Referencias B1: %s\n',b1File);
fprintf('Resumen descriptivo: %s\n',subjectBlockFile);
fprintf('Control: %s\n',qcFile);
fprintf('No se ajustaron modelos ni se calcularon valores P.\n');
