% Omnibus, contrastes, estimaciones y diagnósticos del análisis posturográfico.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

scriptPath = mfilename('fullpath');
assert(~isempty(scriptPath),'Ejecute este archivo .m guardado desde MATLAB.');
scriptDir = fileparts(scriptPath);
finalRoot = slst_path('final');
resultRoot = fullfile(finalRoot,'Iteracion_1','02_resultados', ...
    'posturografia_B1');
inputFile = fullfile(resultRoot, ...
    'IT1_posturo_normB1_per_trial_B2B3.csv');
outputDir = fullfile(resultRoot,'LMM_normB1');
assert(isfile(inputFile),'Falta la tabla normalizada: %s',inputFile);

T = readtable(inputFile,'TextType','string');
metricNames = { ...
    'area95_exc_cm2'; ...
    'Dmaj_exc_cm';'Dmin_exc_cm'; ...
    'RMS_ML_COPx_cm';'RMS_AP_COPy_cm'; ...
    'range_ML_COPx_cm';'range_AP_COPy_cm'; ...
    'pathLength_cm';'netDisplacement_cm'; ...
    'meanRadius_cm';'maxRadius_cm'};
metricLabels = { ...
    '95% CoP sway area';'Major-axis diameter';'Minor-axis diameter'; ...
    'Mediolateral CoP RMS';'Anteroposterior CoP RMS'; ...
    'Mediolateral range';'Anteroposterior range'; ...
    'Path length';'Net displacement'; ...
    'Mean radius';'Maximum radius'};
required = [{'TrialKey','Subject','Group','Block','ExperimentalTrial'}, ...
    strcat(metricNames','_dlogB1')];
assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Faltan identificadores o columnas _dlogB1 en el CSV de entrada.');

T.TrialKey = strtrim(string(T.TrialKey));
T.Subject = upper(strtrim(string(T.Subject)));
T.Group = lower(strtrim(string(T.Group)));
T.Block = upper(strtrim(string(T.Block)));
assert(height(T)==807 && numel(unique(T.TrialKey))==807, ...
    'Se esperaban 807 trials B2/B3 unicos.');
assert(numel(unique(T.Subject))==27 && ...
    sum(T.Group=="placebo")==447 && ...
    sum(T.Group=="anestesia")==360, ...
    'No coinciden sujetos o recuentos por grupo.');
assert(sum(T.Block=="B2")==403 && sum(T.Block=="B3")==404, ...
    'Los recuentos B2/B3 esperados son 403/404.');
assert(all(ismember(T.Group,["placebo","anestesia"])) && ...
    all(ismember(T.Block,["B2","B3"])), ...
    'Hay grupo o bloque inesperado.');
key = unique(T(:,{'Subject','Group','Block'}),'rows');
assert(height(key)==54 && ...
    sum(key.Group=="placebo")==30 && ...
    sum(key.Group=="anestesia")==24, ...
    'Se esperaban 54 combinaciones sujeto-bloque.');

excluded = table("meanVelocity_cm_s", ...
    "Cambio logaritmico identico al de pathLength_cm en 3 s", ...
    'VariableNames',{'Metric','Reason'});

effects = ["Group","Block","Group:Block"];
groups = ["placebo","anestesia"];
blocks = ["B2","B3"];
names = string(metricNames);
nMetrics = numel(metricNames);
models = cell(nMetrics,1);
anovaTables = cell(nMetrics,1);
omnibusRows = cell(nMetrics*3,10);
contrastRows = cell(nMetrics*4,13);
cellRows = cell(nMetrics*4,10);
diagnosticRows = cell(nMetrics,10);
omnibusIndex = 0;
contrastIndex = 0;
cellIndex = 0;

fprintf('\n=== ITERACION 1: LMM POSTUROGRAFIA NORMALIZADA B1 ===\n');
fprintf('Entrada: %s\n',inputFile);
fprintf('Trials: %d | sujetos: %d | sujeto x bloque: %d\n', ...
    height(T),numel(unique(T.Subject)),height(key));

for im = 1:nMetrics
    metric = metricNames{im};
    outcomeName = [metric '_dlogB1'];
    Y = double(T.(outcomeName));
    assert(all(isfinite(Y)), ...
        'La columna %s tiene valores no finitos.',outcomeName);

    M = table(Y, ...
        categorical(T.Subject), ...
        categorical(T.Group,{'placebo','anestesia'}), ...
        categorical(T.Block,{'B2','B3'}), ...
        double(T.ExperimentalTrial), ...
        'VariableNames',{'Y','Subject','Group','Block', ...
                         'ExperimentalTrial'});
    M = sortrows(M,{'Subject','Block','ExperimentalTrial'});
    lme = fitlme(M,'Y ~ Group*Block + (1|Subject)', ...
        'FitMethod','REML','DummyVarCoding','effects');
    a = anova(lme,'DFMethod','satterthwaite');
    models{im} = lme;
    anovaTables{im} = a;
    role = "Secondary";
    if im==1; role = "Primary"; end

    for ie = 1:numel(effects)
        row = a(string(a.Term)==effects(ie),:);
        assert(height(row)==1,'Falta el termino %s en %s.', ...
            effects(ie),metric);
        omnibusIndex = omnibusIndex+1;
        omnibusRows(omnibusIndex,:) = {string(metric), ...
            string(metricLabels{im}),role,effects(ie),height(M), ...
            numel(unique(T.Subject)),double(row.FStat), ...
            double(row.DF1),double(row.DF2),double(row.pValue)};
    end

    lmeRef = fitlme(M,'Y ~ Group*Block + (1|Subject)', ...
        'FitMethod','REML','DummyVarCoding','reference');
    beta = fixedEffects(lmeRef);
    V = lmeRef.CoefficientCovariance;
    coefNames = string(lmeRef.CoefficientNames);
    cPB2 = localCellVector(coefNames,"placebo","B2");
    cPB3 = localCellVector(coefNames,"placebo","B3");
    cAB2 = localCellVector(coefNames,"anestesia","B2");
    cAB3 = localCellVector(coefNames,"anestesia","B3");
    cellVectors = [cPB2;cPB3;cAB2;cAB3];
    cellGroups = ["placebo";"placebo";"anestesia";"anestesia"];
    cellBlocks = ["B2";"B3";"B2";"B3"];
    for ic = 1:4
        [est,lo,hi,~,df2] = localEstimate( ...
            lmeRef,cellVectors(ic,:),beta,V);
        cellIndex = cellIndex+1;
        cellRows(cellIndex,:) = {string(metric),role, ...
            cellGroups(ic),cellBlocks(ic),est,lo,hi, ...
            100*expm1(est),100*expm1(lo),100*expm1(hi)};
        assert(isfinite(df2),'DF invalido para %s.',metric);
    end

    comparisons = [ ...
        "B3-B2 within placebo"; ...
        "B3-B2 within anesthesia"; ...
        "Anesthesia-placebo within B2"; ...
        "Anesthesia-placebo within B3"];
    C = [cPB3-cPB2;cAB3-cAB2;cAB2-cPB2;cAB3-cPB3];
    for ic = 1:4
        [est,lo,hi,p,df2] = localEstimate( ...
            lmeRef,C(ic,:),beta,V);
        contrastIndex = contrastIndex+1;
        contrastRows(contrastIndex,:) = {string(metric),role, ...
            comparisons(ic),est,lo,hi, ...
            100*expm1(est),100*expm1(lo),100*expm1(hi), ...
            p,df2,height(M),numel(unique(T.Subject))};
    end

    r = residuals(lme,'ResidualType','Pearson');
    r = double(r(:));
    fittedY = double(fitted(lme));
    finite = isfinite(r) & isfinite(fittedY);
    assert(all(finite),'Hay residuos o predicciones no finitos en %s.', ...
        metric);
    lag1 = localMeanLag1(M,r);
    diagnosticRows(im,:) = {string(metric),role,numel(r), ...
        mean(r),std(r),skewness(r),kurtosis(r), ...
        sum(abs(r)>3),mean(abs(r)>3),lag1};

    if im==1
        primaryModel = lme;
        primaryData = M;
        primaryResidual = r;
        primaryFitted = fittedY;
    end
    fprintf('[%02d/%02d] %s completado\n',im,nMetrics,metric);
end

Omnibus = cell2table(omnibusRows,'VariableNames',{ ...
    'Metric','Label','Role','Effect','NTrials','NSubjects', ...
    'F','DF1','DF2','pValue'});
Omnibus.qValue_FDR_secondary_byEffect = nan(height(Omnibus),1);
for ie = 1:numel(effects)
    idx = Omnibus.Role=="Secondary" & Omnibus.Effect==effects(ie);
    assert(sum(idx)==10,'Se esperaban 10 metricas secundarias.');
    Omnibus.qValue_FDR_secondary_byEffect(idx) = ...
        localBH(Omnibus.pValue(idx));
end
Omnibus.SignificantPrimaryRaw = Omnibus.Role=="Primary" & ...
    Omnibus.pValue<0.05;
Omnibus.SignificantSecondaryFDR = Omnibus.Role=="Secondary" & ...
    Omnibus.qValue_FDR_secondary_byEffect<0.05;

Contrasts = cell2table(contrastRows,'VariableNames',{ ...
    'Metric','Role','Comparison','EstimateLogRatio', ...
    'CI95LowerLogRatio','CI95UpperLogRatio', ...
    'EstimatePercent','CI95LowerPercent','CI95UpperPercent', ...
    'pValue','DF2','NTrials','NSubjects'});
Contrasts.pHolm_withinMetric = nan(height(Contrasts),1);
for im = 1:nMetrics
    idx = Contrasts.Metric==names(im);
    Contrasts.pHolm_withinMetric(idx) = localHolm(Contrasts.pValue(idx));
end
Contrasts.SignificantHolm = Contrasts.pHolm_withinMetric<0.05;

Cells = cell2table(cellRows,'VariableNames',{ ...
    'Metric','Role','Group','Block','EstimateLogRatio', ...
    'CI95LowerLogRatio','CI95UpperLogRatio','EstimatePercentFromB1', ...
    'CI95LowerPercentFromB1','CI95UpperPercentFromB1'});
Diagnostics = cell2table(diagnosticRows,'VariableNames',{ ...
    'Metric','Role','NResiduals','ResidualMean','ResidualSD', ...
    'ResidualSkewness','ResidualKurtosis', ...
    'NAbsolutePearsonResidualAbove3', ...
    'FractionAbsolutePearsonResidualAbove3', ...
    'MeanLag1ResidualCorrelationBySubjectBlock'});

if ~isfolder(outputDir); mkdir(outputDir); end
omnibusFile = fullfile(outputDir,'IT1_posturo_LMM_omnibus.csv');
contrastFile = fullfile(outputDir,'IT1_posturo_LMM_contrasts.csv');
cellFile = fullfile(outputDir,'IT1_posturo_LMM_group_block_estimates.csv');
diagnosticFile = fullfile(outputDir,'IT1_posturo_LMM_diagnostics.csv');
excludedFile = fullfile(outputDir,'IT1_posturo_LMM_excluded_redundant.csv');
modelFile = fullfile(outputDir,'IT1_posturo_LMM_models.mat');
writetable(Omnibus,omnibusFile);
writetable(Contrasts,contrastFile);
writetable(Cells,cellFile);
writetable(Diagnostics,diagnosticFile);
writetable(excluded,excludedFile);
save(modelFile,'models','anovaTables','Omnibus','Contrasts', ...
    'Cells','Diagnostics','excluded','-v7.3');

fig = figure('Color','w','Position',[100 100 1100 430], ...
    'Visible','off');
subplot(1,2,1);
scatter(primaryFitted,primaryResidual,13,[0.3 0.45 0.65], ...
    'filled','MarkerFaceAlpha',0.25);
hold on; yline(0,'--','Color',[0.5 0.5 0.5]);
xlabel('Fitted log ratio'); ylabel('Pearson residual');
title('95% CoP sway area: residuals versus fitted');
box off;
subplot(1,2,2);
qqplot(primaryResidual);
title('95% CoP sway area: residual Q-Q');
diagnosticFigure = fullfile(outputDir, ...
    'IT1_posturo_LMM_primary_residual_diagnostics.png');
exportgraphics(fig,diagnosticFigure,'Resolution',200);
close(fig);

fprintf('\n=== AREA 95%%: OMNIBUS ===\n');
disp(Omnibus(Omnibus.Metric=="area95_exc_cm2",:));
fprintf('\n=== AREA 95%%: CONTRASTES PLANIFICADOS ===\n');
disp(Contrasts(Contrasts.Metric=="area95_exc_cm2",:));
fprintf('\nOmnibus: %s\n',omnibusFile);
fprintf('Contrastes: %s\n',contrastFile);
fprintf('Estimaciones B2/B3 frente a B1: %s\n',cellFile);
fprintf('Diagnosticos: %s\n',diagnosticFile);
fprintf('Figura diagnostica primaria: %s\n',diagnosticFigure);
fprintf(['IMPORTANTE: revise los diagnosticos y la dependencia entre ' ...
    'trials antes de interpretar P.\n']);

function c = localCellVector(coefNames,group,block)
    c = zeros(1,numel(coefNames));
    assert(any(coefNames=="(Intercept)"),'Falta intercepto.');
    c(coefNames=="(Intercept)") = 1;
    if group=="anestesia"
        assert(any(coefNames=="Group_anestesia"), ...
            'Falta Group_anestesia.');
        c(coefNames=="Group_anestesia") = 1;
    end
    if block=="B3"
        assert(any(coefNames=="Block_B3"),'Falta Block_B3.');
        c(coefNames=="Block_B3") = 1;
    end
    if group=="anestesia" && block=="B3"
        idx = ismember(coefNames,[ ...
            "Group_anestesia:Block_B3", ...
            "Block_B3:Group_anestesia"]);
        assert(sum(idx)==1,'Falta una interaccion Group:Block unica.');
        c(idx) = 1;
    end
end

function [estimate,lower,upper,p,df2] = localEstimate(lme,c,beta,V)
    estimate = double(c*beta);
    se = sqrt(double(c*V*c'));
    assert(isfinite(se) && se>0,'Error estandar invalido.');
    [p,~,~,df2] = coefTest(lme,c,0, ...
        'DFMethod','satterthwaite');
    assert(isfinite(p) && isfinite(df2) && df2>0, ...
        'No se obtuvo un contraste Satterthwaite valido.');
    critical = tinv(0.975,df2);
    lower = estimate-critical*se;
    upper = estimate+critical*se;
end

function q = localBH(p)
    p = double(p(:));
    assert(all(isfinite(p) & p>=0 & p<=1),'p invalido en BH.');
    m = numel(p);
    [sp,order] = sort(p);
    sq = sp.*m./(1:m)';
    for k=m-1:-1:1; sq(k)=min(sq(k),sq(k+1)); end
    sq = min(sq,1);
    q = zeros(m,1);
    q(order)=sq;
end

function adjusted = localHolm(p)
    p = double(p(:));
    assert(all(isfinite(p) & p>=0 & p<=1),'p invalido en Holm.');
    m = numel(p);
    [sp,order] = sort(p);
    sa = zeros(m,1);
    for k=1:m
        sa(k) = min(1,(m-k+1)*sp(k));
        if k>1; sa(k)=max(sa(k),sa(k-1)); end
    end
    adjusted = zeros(m,1);
    adjusted(order)=sa;
end

function meanLag1 = localMeanLag1(M,r)
    subjectBlock = string(M.Subject)+"|"+string(M.Block);
    keys = unique(subjectBlock);
    values = nan(numel(keys),1);
    for k=1:numel(keys)
        idx = find(subjectBlock==keys(k));
        if numel(idx)>=4
            a = r(idx(1:end-1));
            b = r(idx(2:end));
            R = corrcoef(a,b);
            if numel(R)==4; values(k)=R(1,2); end
        end
    end
    values = values(isfinite(values));
    if isempty(values); meanLag1=NaN; else; meanLag1=mean(values); end
end
