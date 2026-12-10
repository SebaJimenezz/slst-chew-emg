% Asociación TF–sway por ensayo, ROI completa.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;
fprintf('\n=== IT1: ASOCIACION ROI TF-POSTUROGRAFIA NORMALIZADA B1, B2/B3 ===\n');

scriptPath = mfilename('fullpath');
assert(~isempty(scriptPath),'Ejecute el archivo .m guardado desde MATLAB.');
finalRoot = slst_path('final');
posturoFile = fullfile(finalRoot,'Iteracion_1','02_resultados', ...
    'posturografia_B1','IT1_posturo_normB1_per_trial_B2B3.csv');
tfFile = fullfile(finalRoot,'03_resultados','semg','tiempo_frecuencia', ...
    'metricas_ROI_permutation_trial', ...
    'TF_TA_permutation_ROI_canonical_per_trial.csv');
outputDir = fullfile(finalRoot,'Iteracion_1','02_resultados', ...
    'asociacion_sway_TF_B2B3','ROI_global');
assert(isfile(posturoFile),'Falta la tabla posturografica: %s',posturoFile);
assert(isfile(tfFile),'Falta la tabla TF: %s',tfFile);

P = readtable(posturoFile,'TextType','string');
T = readtable(tfFile,'TextType','string');
P = localNormalizeKeys(P);
T = localNormalizeKeys(T);
requiredP = {'TrialKey','Subject','Group','Block','N_B1_trials'};
requiredT = {'TrialKey','Subject','Group','Block','TFValid','ROI_Mean_dB'};
assert(all(ismember(requiredP,P.Properties.VariableNames)), ...
    'Faltan llaves o referencias B1 en la tabla posturografica.');
assert(all(ismember(requiredT,T.Properties.VariableNames)), ...
    'Faltan llaves o ROI_Mean_dB en la tabla TF.');
assert(height(P)==807 && height(T)==1209, ...
    'Recuentos inesperados: posturografia=%d, TF=%d.',height(P),height(T));
assert(all(ismember(P.Block,["B2","B3"])), ...
    'La tabla posturografica contiene bloques distintos de B2/B3.');
assert(numel(unique(P.TrialKey))==height(P) && ...
    numel(unique(T.TrialKey))==height(T),'Hay TrialKey duplicados.');
assert(numel(unique(P.Subject))==27 && all(P.N_B1_trials>0), ...
    'Participantes o referencias B1 inesperados.');

T = T(ismember(T.Block,["B2","B3"]),:);
P = sortrows(P,'TrialKey');
T = sortrows(T,'TrialKey');
assert(height(T)==807 && isequal(P.TrialKey,T.TrialKey), ...
    'Las llaves B2/B3 posturografia-TF no coinciden exactamente.');
for field = ["Subject","Group","Block"]
    name = char(field);
    assert(isequal(P.(name),T.(name)), ...
        'Discordancia de %s en las llaves emparejadas.',name);
end

metrics = ["area95_exc_cm2";"Dmaj_exc_cm";"Dmin_exc_cm"; ...
    "RMS_ML_COPx_cm";"RMS_AP_COPy_cm"; ...
    "range_ML_COPx_cm";"range_AP_COPy_cm"; ...
    "pathLength_cm";"netDisplacement_cm"; ...
    "meanRadius_cm";"maxRadius_cm"];
units = ["cm2";repmat("cm",10,1)];
maxTransformError = zeros(numel(metrics),1);
for j = 1:numel(metrics)
    metric = char(metrics(j));
    baseName = ['B1_' metric];
    logName = [metric '_dlogB1'];
    assert(all(ismember({metric,baseName,logName}, ...
        P.Properties.VariableNames)), ...
        'Faltan valores originales, B1 o log ratio de %s.',metric);
    raw = double(P.(metric));
    base = double(P.(baseName));
    y = double(P.(logName));
    assert(all(isfinite(raw) & raw>0 & isfinite(base) & base>0 ...
        & isfinite(y)),'Valores invalidos en %s.',metric);
    maxTransformError(j) = max(abs(y-log(raw./base)));
end
assert(all(maxTransformError<1e-8), ...
    'Alguna metrica no reproduce log(trial/media B1).');

validTF = logical(T.TFValid) & isfinite(double(T.ROI_Mean_dB));
assert(sum(validTF)==781, ...
    'Se esperaban 781 trials B2/B3 con TF valido; hay %d.',sum(validTF));
P = P(validTF,:);
T = T(validTF,:);
assert(numel(unique(P.Subject))==27 && ...
    height(unique(P(:,{'Subject','Block'}),'rows'))==54, ...
    'No estan representados todos los participantes y bloques.');

xRaw = double(T.ROI_Mean_dB);
[g,~,~] = findgroups(P.Subject,P.Block);
xMean = splitapply(@mean,xRaw,g);
xWithin = xRaw-xMean(g);
withinSD = std(xWithin,0);
maxCenterError = max(abs(splitapply(@mean,xWithin,g)));
assert(isfinite(withinSD) && withinSD>0 && maxCenterError<1e-10, ...
    'No se pudo centrar o estandarizar la potencia TF.');
xz = xWithin/withinSD;

Matched = P(:,{'TrialKey','Subject','Group','Block','N_B1_trials'});
Matched.ROI_Mean_dB = xRaw;
Matched.ROI_within_subject_block_z = xz;
for j = 1:numel(metrics)
    name = char(metrics(j)+"_dlogB1");
    Matched.(name) = double(P.(name));
end

Results = table();
Diagnostics = table();
Models = struct();
for j = 1:numel(metrics)
    metric = char(metrics(j));
    y = double(P.([metric '_dlogB1']));
    D = table(y,xz,categorical(P.Subject), ...
        categorical(P.Group,{'placebo','anestesia'}), ...
        categorical(P.Block,{'B2','B3'}), ...
        'VariableNames',{'Y','Xz','Subject','Group','Block'});
    formula = 'Y ~ Xz + Group*Block + (1|Subject)';
    model = fitlme(D,formula,'FitMethod','REML', ...
        'DummyVarCoding','effects');
    Models.(metric) = model;
    [~,~,coef] = fixedEffects(model,'DFMethod','satterthwaite');
    if isa(coef,'dataset'); coef = dataset2table(coef); end
    slopeIdx = find(string(coef.Name)=="Xz");
    assert(isscalar(slopeIdx),'No se encontro el coeficiente Xz de %s.',metric);
    beta = double(coef.Estimate(slopeIdx));
    lo = double(coef.Lower(slopeIdx));
    hi = double(coef.Upper(slopeIdx));
    p = double(coef.pValue(slopeIdx));
    role = "Secondary";
    if j==1; role = "Primary"; end
    row = table(metrics(j),role,units(j),height(D), ...
        numel(unique(P.Subject)),withinSD,beta,lo,hi, ...
        100*expm1(beta),100*expm1(lo),100*expm1(hi), ...
        double(coef.DF(slopeIdx)),p, ...
        'VariableNames',{'SwayMetric','AnalysisRole','RawUnit', ...
        'NTrials','NSubjects','WithinSubjectBlockSD_dB', ...
        'BetaLogRatio_per1SDTF','CI95LowerLogRatio','CI95UpperLogRatio', ...
        'PercentMetricRatio_per1SDTF','CI95LowerPercent', ...
        'CI95UpperPercent','DF_Satterthwaite','pValue'});
    Results = [Results;row]; %#ok<AGROW>
    pearson = residuals(model,'ResidualType','Pearson');
    rawResidual = residuals(model,'ResidualType','Raw');
    fitValues = fitted(model);
    diagRow = table(metrics(j),height(D), ...
        skewness(pearson),kurtosis(pearson), ...
        min(pearson),max(pearson), ...
        corr(fitValues,rawResidual,'Rows','complete'), ...
        'VariableNames',{'SwayMetric','NTrials', ...
        'SkewnessPearsonResidual','KurtosisPearsonResidual', ...
        'MinPearsonResidual','MaxPearsonResidual', ...
        'CorrelationFittedRawResidual'});
    Diagnostics = [Diagnostics;diagRow]; %#ok<AGROW>
    fprintf('[%02d/%02d] %s: beta=%.4f, P=%.4g\n', ...
        j,numel(metrics),metric,beta,p);
end
Results.qValueSecondaryFDR10 = NaN(height(Results),1);
Results.qValueSecondaryFDR10(2:end) = localBH(Results.pValue(2:end));
Results.SignificantPrimaryRaw = Results.AnalysisRole=="Primary" ...
    & Results.pValue<0.05;
Results.SignificantSecondaryFDR = Results.AnalysisRole=="Secondary" ...
    & Results.qValueSecondaryFDR10<0.05;

[gc,groupLevels,blockLevels] = findgroups(P.Group,P.Block);
nTrials = splitapply(@numel,P.TrialKey,gc);
nSubjects = splitapply(@(s)numel(unique(s)),P.Subject,gc);
Coverage = table(groupLevels,blockLevels,nTrials,nSubjects, ...
    'VariableNames',{'Group','Block','NTrials','NSubjects'});
SourceQC = table(height(Matched),numel(unique(P.Subject)), ...
    height(unique(P(:,{'Subject','Block'}),'rows')), ...
    sum(~validTF),withinSD,maxCenterError,max(maxTransformError), ...
    'VariableNames',{'MatchedValidTrials','NSubjects', ...
    'NSubjectBlocks','NExcludedInvalidTF','WithinSubjectBlockSD_dB', ...
    'MaximumTF_CenteringError','MaximumB1LogRatioError'});
if ~isfolder(outputDir); mkdir(outputDir); end
writetable(Matched,fullfile(outputDir,'IT1_ASOC_TF_01_matched_trials.csv'));
writetable(Results,fullfile(outputDir,'IT1_ASOC_TF_01_ROI_associations.csv'));
writetable(Diagnostics,fullfile(outputDir, ...
    'IT1_ASOC_TF_01_residual_diagnostics.csv'));
writetable(Coverage,fullfile(outputDir,'IT1_ASOC_TF_01_coverage.csv'));
writetable(SourceQC,fullfile(outputDir,'IT1_ASOC_TF_01_source_QC.csv'));
save(fullfile(outputDir,'IT1_ASOC_TF_01_models.mat'), ...
    'Models','Results','Diagnostics','Coverage','SourceQC','-v7.3');
fprintf('\n=== AREA 95%%: PRUEBA PRIMARIA ===\n');
disp(Results(1,:));
fprintf('\n=== METRICAS SECUNDARIAS (BH-FDR EN 10 PRUEBAS) ===\n');
disp(Results(2:end,{'SwayMetric','PercentMetricRatio_per1SDTF', ...
    'pValue','qValueSecondaryFDR10','SignificantSecondaryFDR'}));
fprintf('Resultados: %s\n',outputDir);
fprintf('No se analizaron bandas ni cambios de pendiente B3-B2.\n');

function T = localNormalizeKeys(T)
    names = T.Properties.VariableNames;
    assert(all(ismember({'TrialKey','Subject','Group','Block'},names)), ...
        'Faltan llaves en una tabla de entrada.');
    T.TrialKey = strtrim(string(T.TrialKey));
    T.Subject = upper(strtrim(string(T.Subject)));
    T.Group = lower(strtrim(string(T.Group)));
    T.Block = upper(strtrim(string(T.Block)));
    assert(all(strlength(T.TrialKey)>0 & strlength(T.Subject)>0), ...
        'Hay TrialKey o Subject vacios.');
end

function q = localBH(p)
    p = double(p(:));
    assert(all(isfinite(p) & p>=0 & p<=1), ...
        'Valores P invalidos para BH-FDR.');
    m = numel(p);
    [sorted,order] = sort(p);
    qSorted = sorted.*m./(1:m)';
    for k = m-1:-1:1
        qSorted(k) = min(qSorted(k),qSorted(k+1));
    end
    q = zeros(m,1);
    q(order) = min(qSorted,1);
end
