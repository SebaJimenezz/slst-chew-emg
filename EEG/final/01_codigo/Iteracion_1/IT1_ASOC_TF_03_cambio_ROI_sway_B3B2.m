% Productor de tabla emparejada y referencia solicitadas por el script log v2; no elegir sus modelos en cm² como versión publicada.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;
fprintf('\n=== IT1: ASOCIACION CAMBIO B3-B2 ROI TF Y SWAY ===\n');

scriptPath = mfilename('fullpath');
assert(~isempty(scriptPath),'Ejecute el archivo .m guardado desde MATLAB.');
finalRoot = slst_path('final');
posturoFile = fullfile(finalRoot,'05_metricas_posturo','canonicas', ...
    'posturography_metrics_canonical_per_trial_complete.csv');
tfFile = fullfile(finalRoot,'03_resultados','semg','tiempo_frecuencia', ...
    'metricas_ROI_permutation_trial', ...
    'TF_TA_permutation_ROI_canonical_per_trial.csv');
outputDir = fullfile(finalRoot,'Iteracion_1','02_resultados', ...
    'asociacion_sway_TF_B2B3','ROI_cambio_por_sujeto');
assert(isfile(posturoFile),'Falta la posturografia canonica: %s',posturoFile);
assert(isfile(tfFile),'Falta la tabla TF del ROI: %s',tfFile);

P = readtable(posturoFile,'TextType','string');
T = readtable(tfFile,'TextType','string');
requiredP = {'Subject','Group','Block','ExperimentalTrial', ...
    'area95_exc_cm2','WindowSeconds'};
requiredT = {'TrialKey','Subject','Group','Block','TFValid','ROI_Mean_dB'};
assert(all(ismember(requiredP,P.Properties.VariableNames)), ...
    'Faltan columnas requeridas en posturografia.');
assert(all(ismember(requiredT,T.Properties.VariableNames)), ...
    'Faltan columnas requeridas en TF.');

P.Subject = upper(strtrim(string(P.Subject)));
P.Group = lower(strtrim(string(P.Group)));
P.Block = upper(strtrim(string(P.Block)));
T.Subject = upper(strtrim(string(T.Subject)));
T.Group = lower(strtrim(string(T.Group)));
T.Block = upper(strtrim(string(T.Block)));
T.TrialKey = strtrim(string(T.TrialKey));
P.TrialKey = compose('%s_%s_T%02d',P.Subject,P.Block, ...
    double(P.ExperimentalTrial));

assert(height(P)==1209 && height(T)==1209, ...
    'Se esperaban 1209 trials por fuente.');
assert(numel(unique(P.TrialKey))==height(P) && ...
    numel(unique(T.TrialKey))==height(T),'Hay TrialKey duplicados.');
assert(all(ismember(P.Group,["placebo","anestesia"])) && ...
    all(ismember(P.Block,["B1","B2","B3"])), ...
    'Grupo o bloque no reconocido.');
assert(all(isfinite(P.WindowSeconds) & abs(P.WindowSeconds-3)<1e-6), ...
    'Las ventanas posturograficas no son todas de 3 segundos.');

P = P(ismember(P.Block,["B2","B3"]),:);
T = T(ismember(T.Block,["B2","B3"]),:);
P = sortrows(P,'TrialKey');
T = sortrows(T,'TrialKey');
assert(height(P)==807 && height(T)==807 && ...
    isequal(P.TrialKey,T.TrialKey), ...
    'Los 807 trials B2/B3 no coinciden exactamente por TrialKey.');
for field = ["Subject","Group","Block"]
    name = char(field);
    assert(isequal(P.(name),T.(name)), ...
        'Discordancia de %s entre posturografia y TF.',name);
end

areaAll = double(P.area95_exc_cm2);
powerAll = double(T.ROI_Mean_dB);
assert(all(isfinite(areaAll) & areaAll>0), ...
    'El area posturografica contiene valores invalidos.');
validTF = logical(T.TFValid) & isfinite(powerAll);
assert(sum(validTF)==781, ...
    'Se esperaban 781 trials B2/B3 con TF valido; hay %d.',sum(validTF));
assert(all(~logical(T.TFValid) | isfinite(powerAll)), ...
    'Hay potencia ROI no finita marcada como TF valida.');

Matched = table(P.TrialKey(validTF),P.Subject(validTF), ...
    P.Group(validTF),P.Block(validTF), ...
    double(P.ExperimentalTrial(validTF)),areaAll(validTF), ...
    powerAll(validTF), ...
    'VariableNames',{'TrialKey','Subject','Group','Block', ...
    'ExperimentalTrial','Area95_cm2','ROI_Mean_dB'});
Matched.LogArea95 = log(Matched.Area95_cm2);
assert(numel(unique(Matched.TrialKey))==height(Matched) && ...
    numel(unique(Matched.Subject))==27, ...
    'Las observaciones emparejadas no conservan los 27 sujetos.');

subjects = unique(Matched.Subject,'sorted');
nSubjects = numel(subjects);
subjectCol = strings(2*nSubjects,1);
groupCol = strings(2*nSubjects,1);
blockCol = strings(2*nSubjects,1);
nTrials = zeros(2*nSubjects,1);
meanArea = nan(2*nSubjects,1);
meanLogArea = nan(2*nSubjects,1);
meanTF = nan(2*nSubjects,1);

for i = 1:nSubjects
    subjectRows = Matched.Subject==subjects(i);
    groups = unique(Matched.Group(subjectRows));
    assert(numel(groups)==1,'El grupo cambia en %s.',subjects(i));
    for ib = 1:2
        block = ["B2","B3"];
        idx = subjectRows & Matched.Block==block(ib);
        row = 2*(i-1)+ib;
        assert(sum(idx)>=2, ...
            'Menos de dos trials validos para %s %s.',subjects(i),block(ib));
        subjectCol(row) = subjects(i);
        groupCol(row) = groups;
        blockCol(row) = block(ib);
        nTrials(row) = sum(idx);
        meanArea(row) = mean(Matched.Area95_cm2(idx));
        meanLogArea(row) = mean(Matched.LogArea95(idx));
        meanTF(row) = mean(Matched.ROI_Mean_dB(idx));
    end
end

SubjectBlock = table(subjectCol,groupCol,blockCol,nTrials, ...
    meanArea,meanLogArea,meanTF, ...
    'VariableNames',{'Subject','Group','Block','NMatchedTrials', ...
    'MeanArea95_cm2','MeanLogArea95','MeanROI_dB'});
assert(height(SubjectBlock)==54 && sum(SubjectBlock.NMatchedTrials)==781, ...
    'El resumen sujeto-bloque no conserva los 781 trials.');

idx2 = 1:2:2*nSubjects;
idx3 = 2:2:2*nSubjects;
Changes = table(subjects,SubjectBlock.Group(idx2), ...
    SubjectBlock.NMatchedTrials(idx2),SubjectBlock.NMatchedTrials(idx3), ...
    SubjectBlock.MeanArea95_cm2(idx2),SubjectBlock.MeanArea95_cm2(idx3), ...
    SubjectBlock.MeanROI_dB(idx2),SubjectBlock.MeanROI_dB(idx3), ...
    'VariableNames',{'Subject','Group','N_B2','N_B3', ...
    'MeanArea_B2_cm2','MeanArea_B3_cm2','MeanTF_B2_dB','MeanTF_B3_dB'});
Changes.DeltaArea_cm2 = Changes.MeanArea_B3_cm2-Changes.MeanArea_B2_cm2;
Changes.DeltaTF_dB = Changes.MeanTF_B3_dB-Changes.MeanTF_B2_dB;
Changes.DeltaLogArea = SubjectBlock.MeanLogArea95(idx3)- ...
    SubjectBlock.MeanLogArea95(idx2);
Changes.AreaChangeGeometricPercent = 100*expm1(Changes.DeltaLogArea);

assert(all(SubjectBlock.Subject(idx2)==subjects & ...
    SubjectBlock.Subject(idx3)==subjects & ...
    SubjectBlock.Block(idx2)=="B2" & SubjectBlock.Block(idx3)=="B3"), ...
    'B2 y B3 no quedaron alineados por participante.');
assert(sum(Changes.Group=="placebo")==15 && ...
    sum(Changes.Group=="anestesia")==12, ...
    'Se esperaban 15 placebo y 12 anestesia.');
assert(all(isfinite(Changes.DeltaArea_cm2) & ...
    isfinite(Changes.DeltaTF_dB) & isfinite(Changes.DeltaLogArea)), ...
    'Hay cambios por participante no finitos.');
assert(std(Changes.DeltaTF_dB,0)>0, ...
    'No hay variabilidad en el cambio TF.');

ModelData = Changes(:,{'DeltaArea_cm2','DeltaLogArea','DeltaTF_dB'});
ModelData.Group = categorical(Changes.Group,{'placebo','anestesia'});
formulaPrimary = 'DeltaArea_cm2 ~ DeltaTF_dB + Group';
formulaLog = 'DeltaLogArea ~ DeltaTF_dB + Group';
PrimaryModel = fitlm(ModelData,formulaPrimary);
LogModel = fitlm(ModelData,formulaLog);
RobustPrimaryModel = fitlm(ModelData,formulaPrimary,'RobustOpts','on');
RobustLogModel = fitlm(ModelData,formulaLog,'RobustOpts','on');

sdDeltaTF = std(Changes.DeltaTF_dB,0);
PrimaryResult = localModelResult(PrimaryModel,"Primary_absolute_cm2", ...
    "cm2_per_dB",sdDeltaTF);
LogResult = localModelResult(LogModel,"Sensitivity_log_area", ...
    "log_ratio_per_dB",sdDeltaTF);
Results = [PrimaryResult;LogResult];
Results.PercentGeometricArea_per1SD = [NaN; ...
    100*expm1(LogResult.Beta_per1SD_TF)];
Results.CI95LowerPercentGeometric = [NaN; ...
    100*expm1(LogResult.CI95Lower_per1SD_TF)];
Results.CI95UpperPercentGeometric = [NaN; ...
    100*expm1(LogResult.CI95Upper_per1SD_TF)];

DiagnosticModels = {PrimaryModel,LogModel};
RobustModels = {RobustPrimaryModel,RobustLogModel};
Diagnostics = table();
for k = 1:2
    model = DiagnosticModels{k};
    robustModel = RobustModels{k};
    residualsRaw = double(model.Residuals.Raw);
    cooks = double(model.Diagnostics.CooksDistance);
    leverage = double(model.Diagnostics.Leverage);
    robustSlope = localSlope(robustModel);
    row = table(Results.Analysis(k),height(ModelData), ...
        skewness(residualsRaw),kurtosis(residualsRaw), ...
        max(abs(residualsRaw)),max(cooks),max(leverage), ...
        sum(cooks>4/height(ModelData)),robustSlope.Estimate, ...
        robustSlope.PValue, ...
        'VariableNames',{'Analysis','NSubjects','ResidualSkewness', ...
        'ResidualKurtosis','MaxAbsRawResidual','MaxCooksDistance', ...
        'MaxLeverage','N_CooksAbove4overN','RobustBeta_per1dB', ...
        'RobustP_approximate'});
    Diagnostics = [Diagnostics;row]; %#ok<AGROW>
end

Influence = table(Changes.Subject,Changes.Group, ...
    double(PrimaryModel.Diagnostics.CooksDistance), ...
    double(PrimaryModel.Diagnostics.Leverage), ...
    double(PrimaryModel.Residuals.Raw), ...
    'VariableNames',{'Subject','Group','CooksDistance', ...
    'Leverage','RawResidual_cm2'});
Influence.FlagCooksAbove4overN = Influence.CooksDistance>4/nSubjects;

LOO = table();
for i = 1:nSubjects
    keep = (1:nSubjects)'~=i;
    lm = fitlm(ModelData(keep,:),formulaPrimary);
    slope = localSlope(lm);
    LOO = [LOO;table(Changes.Subject(i),Changes.Group(i), ...
        slope.Estimate,slope.PValue, ...
        'VariableNames',{'ExcludedSubject','Group', ...
        'Beta_cm2_per1dB','PValue'})]; %#ok<AGROW>
end

nPermutations = 10000;
seed = 20260924;
rng(seed,'twister');
group = Changes.Group;
indexPlacebo = find(group=="placebo");
indexAnesthesia = find(group=="anestesia");
x = Changes.DeltaTF_dB;
xCentered = localWithinGroupCenter(x,group);
assert(max(abs(xCentered))>0,'No hay variacion TF dentro de grupo.');
outcomes = [Changes.DeltaArea_cm2,Changes.DeltaLogArea];
observedT = nan(2,1);
exceedances = zeros(2,1);
for k = 1:2
    observedT(k) = localAdjustedSlopeT(xCentered, ...
        localWithinGroupCenter(outcomes(:,k),group));
    assert(abs(observedT(k)-Results.TStatistic(k))<1e-7, ...
        'La prueba por permutacion no reproduce el t del modelo %d.',k);
end
for iperm = 1:nPermutations
    xPerm = x;
    xPerm(indexPlacebo) = x(indexPlacebo(randperm(numel(indexPlacebo))));
    xPerm(indexAnesthesia) = ...
        x(indexAnesthesia(randperm(numel(indexAnesthesia))));
    xPermCentered = localWithinGroupCenter(xPerm,group);
    for k = 1:2
        yCentered = localWithinGroupCenter(outcomes(:,k),group);
        tPerm = localAdjustedSlopeT(xPermCentered,yCentered);
        exceedances(k) = exceedances(k)+ ...
            (abs(tPerm)>=abs(observedT(k))-1e-12);
    end
end
Results.PPermutationWithinGroup = (exceedances+1)/(nPermutations+1);
Results.PermutationExceedances = exceedances;

GroupSummary = table();
for groupName = ["placebo","anestesia"]
    idx = Changes.Group==groupName;
    row = table(groupName,sum(idx),sum(Changes.N_B2(idx)), ...
        sum(Changes.N_B3(idx)),mean(Changes.DeltaArea_cm2(idx)), ...
        std(Changes.DeltaArea_cm2(idx),0), ...
        mean(Changes.DeltaTF_dB(idx)), ...
        std(Changes.DeltaTF_dB(idx),0), ...
        'VariableNames',{'Group','NSubjects','NMatchedTrials_B2', ...
        'NMatchedTrials_B3','MeanDeltaArea_cm2','SDDeltaArea_cm2', ...
        'MeanDeltaTF_dB','SDDeltaTF_dB'});
    GroupSummary = [GroupSummary;row]; %#ok<AGROW>
end

if ~isfolder(outputDir); mkdir(outputDir); end
writetable(Matched,fullfile(outputDir,'IT1_ASOC_TF_03_matched_trials.csv'));
writetable(SubjectBlock,fullfile(outputDir, ...
    'IT1_ASOC_TF_03_subject_block_means.csv'));
writetable(Changes,fullfile(outputDir, ...
    'IT1_ASOC_TF_03_participant_changes.csv'));
writetable(GroupSummary,fullfile(outputDir, ...
    'IT1_ASOC_TF_03_group_descriptives.csv'));
writetable(Results,fullfile(outputDir, ...
    'IT1_ASOC_TF_03_associations.csv'));
writetable(Diagnostics,fullfile(outputDir, ...
    'IT1_ASOC_TF_03_diagnostics.csv'));
writetable(Influence,fullfile(outputDir, ...
    'IT1_ASOC_TF_03_influence.csv'));
writetable(LOO,fullfile(outputDir, ...
    'IT1_ASOC_TF_03_leave_one_out.csv'));
save(fullfile(outputDir,'IT1_ASOC_TF_03_models.mat'), ...
    'PrimaryModel','LogModel','RobustPrimaryModel','RobustLogModel', ...
    'Matched','SubjectBlock','Changes','Results','Diagnostics', ...
    'Influence','LOO','GroupSummary');

metadataFile = fullfile(outputDir,'IT1_ASOC_TF_03_method.txt');
fid = fopen(metadataFile,'w');
assert(fid>0,'No se pudo abrir el archivo de metadatos.');
fprintf(fid,'ITERACION 1: CAMBIO B3-B2 ROI TF Y AREA DE SWAY\n');
fprintf(fid,'Posturografia: %s\n',posturoFile);
fprintf(fid,'Potencia TF: %s\n',tfFile);
fprintf(fid,'Mascara: cluster TA exacto seleccionado por contraste entre grupos B3-B2.\n');
fprintf(fid,'Trials emparejados TF-validos B2/B3: %d. Participantes: %d.\n', ...
    height(Matched),nSubjects);
fprintf(fid,'Media por sujeto-bloque de los mismos trials validos para ambas variables.\n');
fprintf(fid,'DeltaArea_cm2 = media area B3 - media area B2; sin restar B1.\n');
fprintf(fid,'DeltaTF_dB = media ROI dB B3 - media ROI dB B2.\n');
fprintf(fid,'Primario OLS: %s\n',formulaPrimary);
fprintf(fid,'Sensibilidad proporcional: %s\n',formulaLog);
fprintf(fid,['DeltaLogArea usa la media del log area en cada bloque; ' ...
    'no el log de la media aritmetica.\n']);
fprintf(fid,'Permutaciones dentro de grupo: %d; seed=%d; P de dos colas con correccion +1.\n', ...
    nPermutations,seed);
fprintf(fid,['El area es el unico outcome primario. El ajuste robusto, ' ...
    'las permutaciones y leave-one-out son comprobaciones de sensibilidad.\n']);
fprintf(fid,['El ROI fue seleccionado usando estos mismos participantes; ' ...
    'la asociacion es exploratoria y no prueba causalidad.\n']);
fclose(fid);

fprintf('Trials emparejados: %d | participantes: %d\n', ...
    height(Matched),nSubjects);
fprintf('Placebo: 15 | anestesia: 12\n');
fprintf('\n=== RESULTADOS: CAMBIO TF Y CAMBIO SWAY ===\n');
disp(Results(:,{'Analysis','NSubjects','SD_DeltaTF_dB', ...
    'Beta_per1dB','CI95Lower_per1dB','CI95Upper_per1dB', ...
    'Beta_per1SD_TF','PValue','PPermutationWithinGroup', ...
    'AdjustedR2'}));
fprintf('\n=== DIAGNOSTICOS ===\n');
disp(Diagnostics);
fprintf(['Leave-one-out: beta principal %.4f a %.4f cm2/dB; ' ...
    'P %.4g a %.4g.\n'],min(LOO.Beta_cm2_per1dB), ...
    max(LOO.Beta_cm2_per1dB),min(LOO.PValue),max(LOO.PValue));
fprintf('Resultados: %s\n',outputDir);

function row = localModelResult(model,analysis,unit,sdTF)
    slope = localSlope(model);
    ci = coefCI(model);
    ciSlope = ci(slope.Index,:);
    row = table(analysis,unit,double(model.NumObservations),sdTF, ...
        slope.Estimate,ciSlope(1),ciSlope(2), ...
        slope.Estimate*sdTF,ciSlope(1)*sdTF,ciSlope(2)*sdTF, ...
        slope.TStatistic,slope.PValue,model.Rsquared.Adjusted, ...
        'VariableNames',{'Analysis','OutcomeUnit','NSubjects', ...
        'SD_DeltaTF_dB','Beta_per1dB','CI95Lower_per1dB', ...
        'CI95Upper_per1dB','Beta_per1SD_TF', ...
        'CI95Lower_per1SD_TF','CI95Upper_per1SD_TF', ...
        'TStatistic','PValue','AdjustedR2'});
end

function slope = localSlope(model)
    names = string(model.CoefficientNames);
    idx = find(names=="DeltaTF_dB");
    assert(isscalar(idx),'No se encontro el coeficiente DeltaTF_dB.');
    coefficients = model.Coefficients;
    if isa(coefficients,'dataset'); coefficients=dataset2table(coefficients); end
    slope = struct('Index',idx,'Estimate',double(coefficients.Estimate(idx)), ...
        'TStatistic',double(coefficients.tStat(idx)), ...
        'PValue',double(coefficients.pValue(idx)));
end

function centered = localWithinGroupCenter(values,group)
    centered = values;
    for name = ["placebo","anestesia"]
        idx = group==name;
        centered(idx) = values(idx)-mean(values(idx));
    end
end

function tValue = localAdjustedSlopeT(xCentered,yCentered)
    n = numel(xCentered);
    ssx = sum(xCentered.^2);
    assert(ssx>0 && n>3,'No es estimable la pendiente ajustada por grupo.');
    beta = sum(xCentered.*yCentered)/ssx;
    residual = yCentered-beta*xCentered;
    variance = sum(residual.^2)/(n-3);
    assert(variance>0,'Varianza residual invalida en la permutacion.');
    tValue = beta/sqrt(variance/ssx);
end
