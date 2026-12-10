% Asociaciones por ensayo por banda; genera también la tabla emparejada para modelos por participante.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;
fprintf('\n=== IT1: ASOCIACION TF POR BANDAS Y POSTUROGRAFIA B1, B2/B3 ===\n');

scriptPath = mfilename('fullpath');
assert(~isempty(scriptPath),'Ejecute este archivo .m guardado desde MATLAB.');
finalRoot = slst_path('final');
posturoFile = fullfile(finalRoot,'Iteracion_1','02_resultados', ...
    'posturografia_B1','IT1_posturo_normB1_per_trial_B2B3.csv');
bandFile = fullfile(finalRoot,'03_resultados','semg','tiempo_frecuencia', ...
    'metricas_ROI_permutation_trial', ...
    'TF_TA_permutation_ROI_canonical_per_trial_band_long.csv');
outputDir = fullfile(finalRoot,'Iteracion_1','02_resultados', ...
    'asociacion_sway_TF_B2B3','bandas');
assert(isfile(posturoFile),'Falta la tabla posturografica: %s',posturoFile);
assert(isfile(bandFile),'Falta la tabla TF por bandas: %s',bandFile);

P = readtable(posturoFile,'TextType','string');
B = readtable(bandFile,'TextType','string');
P = localNormalizeKeys(P);
B = localNormalizeKeys(B);
requiredP = {'TrialKey','Subject','Group','Block','N_B1_trials'};
requiredB = {'TrialKey','Subject','Group','Block','TFValid','Band', ...
    'MinimumFrequency_Hz','MaximumFrequency_Hz', ...
    'ROI_BandMean_dB','PercentOfExactROI'};
assert(all(ismember(requiredP,P.Properties.VariableNames)), ...
    'Faltan llaves o referencias B1 en posturografia.');
assert(all(ismember(requiredB,B.Properties.VariableNames)), ...
    'Faltan llaves o potencia de banda en TF.');
assert(height(P)==807 && height(B)==4836, ...
    'Recuentos inesperados: posturografia=%d, TF-band=%d.', ...
    height(P),height(B));
assert(all(ismember(P.Block,["B2","B3"])) && ...
    numel(unique(P.TrialKey))==height(P), ...
    'Posturografia no contiene 807 llaves B2/B3 unicas.');
assert(numel(unique(P.Subject))==27 && all(P.N_B1_trials>0), ...
    'Participantes o numero de trials B1 inesperados.');

metrics = ["area95_exc_cm2";"RMS_ML_COPx_cm";"range_ML_COPx_cm"];
units = ["cm2";"cm";"cm"];
maxTransformError = zeros(numel(metrics),1);
for im = 1:numel(metrics)
    metric = char(metrics(im));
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
    maxTransformError(im) = max(abs(y-log(raw./base)));
end
assert(all(maxTransformError<1e-8), ...
    'Algun outcome no reproduce log(trial/media B1).');

P = sortrows(P,'TrialKey');
B = B(ismember(B.Block,["B2","B3"]),:);
assert(height(B)==4*height(P), ...
    'El subconjunto TF no tiene cuatro bandas por cada trial B2/B3.');
bandLo = [20 40 80 120];
bandHi = [40 80 120 200];
nBands = numel(bandLo);
bandPower = NaN(height(P),nBands);
tfValid = false(height(P),nBands);
roiShare = NaN(height(P),nBands);
for ib = 1:nBands
    idx = double(B.MinimumFrequency_Hz)==bandLo(ib) & ...
        double(B.MaximumFrequency_Hz)==bandHi(ib);
    Bj = sortrows(B(idx,:),'TrialKey');
    assert(height(Bj)==height(P) && ...
        isequal(Bj.TrialKey,P.TrialKey), ...
        'Llaves TF-posturografia no coinciden en %d-%d Hz.', ...
        bandLo(ib),bandHi(ib));
    for field = ["Subject","Group","Block"]
        name = char(field);
        assert(isequal(P.(name),Bj.(name)), ...
            'Discordancia de %s en %d-%d Hz.', ...
            name,bandLo(ib),bandHi(ib));
    end
    assert(numel(unique(Bj.TrialKey))==height(Bj), ...
        'Hay llaves trial-banda duplicadas en %d-%d Hz.', ...
        bandLo(ib),bandHi(ib));
    bandPower(:,ib) = double(Bj.ROI_BandMean_dB);
    tfValid(:,ib) = logical(Bj.TFValid) & isfinite(bandPower(:,ib));
    roiShare(:,ib) = double(Bj.PercentOfExactROI);
    assert(all(isfinite(roiShare(:,ib)) & roiShare(:,ib)>0), ...
        'Una banda no tiene muestras dentro de la mascara TF.');
end
assert(all(all(tfValid==tfValid(:,1))), ...
    'Las bandas no comparten el mismo conjunto de trials TF validos.');
valid = tfValid(:,1);
assert(sum(valid)==781, ...
    'Se esperaban 781 trials B2/B3 con TF valido; hay %d.',sum(valid));
nExcludedInvalidTF = sum(~valid);
P = P(valid,:);
bandPower = bandPower(valid,:);
roiShare = roiShare(valid,:);
assert(numel(unique(P.Subject))==27 && ...
    height(unique(P(:,{'Subject','Block'}),'rows'))==54, ...
    'No estan representados todos los participantes y bloques.');

[g,~,~] = findgroups(P.Subject,P.Block);
powerZ = NaN(size(bandPower));
withinSD = NaN(nBands,1);
maxCenterError = NaN(nBands,1);
for ib = 1:nBands
    x = bandPower(:,ib);
    xMean = splitapply(@mean,x,g);
    xWithin = x-xMean(g);
    withinSD(ib) = std(xWithin,0);
    maxCenterError(ib) = max(abs(splitapply(@mean,xWithin,g)));
    assert(isfinite(withinSD(ib)) && withinSD(ib)>0 && ...
        maxCenterError(ib)<1e-10, ...
        'Centrado/estandarizacion invalida en %d-%d Hz.', ...
        bandLo(ib),bandHi(ib));
    powerZ(:,ib) = xWithin/withinSD(ib);
end

Matched = P(:,{'TrialKey','Subject','Group','Block','N_B1_trials'});
for im = 1:numel(metrics)
    logName = char(metrics(im)+"_dlogB1");
    Matched.(logName) = double(P.(logName));
end
for ib = 1:nBands
    name = sprintf('TFMean_%d_%d_dB',bandLo(ib),bandHi(ib));
    zName = sprintf('TFWithinZ_%d_%d',bandLo(ib),bandHi(ib));
    Matched.(name) = bandPower(:,ib);
    Matched.(zName) = powerZ(:,ib);
end

Results = table();
Diagnostics = table();
Models = struct();
formula = 'Y ~ Xz + Group*Block + (1|Subject)';
for im = 1:numel(metrics)
    metric = char(metrics(im));
    y = double(P.([metric '_dlogB1']));
    role = "Secondary";
    if im==1; role = "Primary"; end
    for ib = 1:nBands
        bandName = string(sprintf('%d-%d Hz',bandLo(ib),bandHi(ib)));
        xz = powerZ(:,ib);
        D = table(y,xz,categorical(P.Subject), ...
            categorical(P.Group,{'placebo','anestesia'}), ...
            categorical(P.Block,{'B2','B3'}), ...
            'VariableNames',{'Y','Xz','Subject','Group','Block'});
        model = fitlme(D,formula,'FitMethod','REML', ...
            'DummyVarCoding','effects');
        modelField = sprintf('Hz%d_%d',bandLo(ib),bandHi(ib));
        Models.(metric).(modelField) = model;
        [~,~,coef] = fixedEffects(model,'DFMethod','satterthwaite');
        if isa(coef,'dataset'); coef = dataset2table(coef); end
        slopeIdx = find(string(coef.Name)=="Xz");
        assert(isscalar(slopeIdx), ...
            'No se encontro la pendiente TF de %s, %s.',metric,bandName);
        beta = double(coef.Estimate(slopeIdx));
        lo = double(coef.Lower(slopeIdx));
        hi = double(coef.Upper(slopeIdx));
        p = double(coef.pValue(slopeIdx));
        row = table(metrics(im),role,bandName,bandLo(ib),bandHi(ib), ...
            units(im),height(D),numel(unique(P.Subject)), ...
            withinSD(ib),beta,lo,hi, ...
            100*expm1(beta),100*expm1(lo),100*expm1(hi), ...
            double(coef.DF(slopeIdx)),p,string(formula), ...
            'VariableNames',{'SwayMetric','AnalysisRole','Band', ...
            'MinimumFrequency_Hz','MaximumFrequency_Hz','RawUnit', ...
            'NTrials','NSubjects','WithinSubjectBlockSD_dB', ...
            'BetaLogRatio_per1SDTF','CI95LowerLogRatio', ...
            'CI95UpperLogRatio','PercentMetricRatio_per1SDTF', ...
            'CI95LowerPercent','CI95UpperPercent', ...
            'DF_Satterthwaite','pValue','Formula'});
        Results = [Results;row]; %#ok<AGROW>

        pearson = residuals(model,'ResidualType','Pearson');
        rawResidual = residuals(model,'ResidualType','Raw');
        fitValues = fitted(model);
        diagRow = table(metrics(im),bandName,height(D), ...
            skewness(pearson),kurtosis(pearson), ...
            min(pearson),max(pearson),sum(abs(pearson)>3), ...
            corr(fitValues,rawResidual,'Rows','complete'), ...
            'VariableNames',{'SwayMetric','Band','NTrials', ...
            'SkewnessPearsonResidual','KurtosisPearsonResidual', ...
            'MinPearsonResidual','MaxPearsonResidual', ...
            'NPearsonResidualBeyond3', ...
            'CorrelationFittedRawResidual'});
        Diagnostics = [Diagnostics;diagRow]; %#ok<AGROW>
        fprintf('[%02d/12] %s, %s: beta=%.4f, P=%.4g\n', ...
            (im-1)*nBands+ib,metric,bandName,beta,p);
    end
end

assert(height(Results)==12,'Se esperaban 12 asociaciones.');
Results.qValueWithinFamily = NaN(height(Results),1);
Results.qValueWithinFamily(1:4) = localBH(Results.pValue(1:4));
Results.qValueWithinFamily(5:12) = localBH(Results.pValue(5:12));
Results.FDRFamily = [repmat("Area95_4bands",4,1); ...
    repmat("ML_RMS_and_range_8tests",8,1)];
Results.SignificantFDR = Results.qValueWithinFamily<0.05;

[gc,groupLevels,blockLevels] = findgroups(P.Group,P.Block);
nTrials = splitapply(@numel,P.TrialKey,gc);
nSubjects = splitapply(@(s)numel(unique(s)),P.Subject,gc);
Coverage = table(groupLevels,blockLevels,nTrials,nSubjects, ...
    'VariableNames',{'Group','Block','NTrials','NSubjects'});
SourceQC = table(807,height(P),numel(unique(P.Subject)), ...
    height(unique(P(:,{'Subject','Block'}),'rows')), ...
    nExcludedInvalidTF,max(maxTransformError), ...
    max(maxCenterError), ...
    'VariableNames',{'PosturoB2B3Trials','MatchedValidTrials', ...
    'NSubjects','NSubjectBlocks','NExcludedInvalidTF', ...
    'MaximumB1LogRatioError','MaximumTF_CenteringError'});
if ~isfolder(outputDir); mkdir(outputDir); end
writetable(Matched,fullfile(outputDir,'IT1_ASOC_TF_02_matched_trials.csv'));
writetable(Results,fullfile(outputDir,'IT1_ASOC_TF_02_band_associations.csv'));
writetable(Diagnostics,fullfile(outputDir, ...
    'IT1_ASOC_TF_02_residual_diagnostics.csv'));
writetable(Coverage,fullfile(outputDir,'IT1_ASOC_TF_02_coverage.csv'));
writetable(SourceQC,fullfile(outputDir,'IT1_ASOC_TF_02_source_QC.csv'));
save(fullfile(outputDir,'IT1_ASOC_TF_02_models.mat'), ...
    'Models','Results','Diagnostics','Coverage','SourceQC','-v7.3');

fprintf('\n=== AREA 95%%: CUATRO BANDAS, BH-FDR EN 4 PRUEBAS ===\n');
disp(Results(1:4,{'Band','PercentMetricRatio_per1SDTF', ...
    'CI95LowerPercent','CI95UpperPercent','pValue', ...
    'qValueWithinFamily','SignificantFDR'}));
fprintf('\n=== RMS ML + RANGO ML: BH-FDR EN 8 PRUEBAS ===\n');
disp(Results(5:12,{'SwayMetric','Band','PercentMetricRatio_per1SDTF', ...
    'CI95LowerPercent','CI95UpperPercent','pValue', ...
    'qValueWithinFamily','SignificantFDR'}));
fprintf('Resultados: %s\n',outputDir);
fprintf('No se compararon pendientes B3-B2 ni se analizaron cambios por sujeto.\n');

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
