% Pendientes sEMG–sway por grupo/bloque y contrastes de cambio de pendiente.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;
fprintf('\n=== ITERACION 1: CAMBIO B2-B3 DE PENDIENTES SWAY-sEMG ===\n');
scriptPath = mfilename('fullpath');
assert(~isempty(scriptPath),'Ejecute este archivo .m guardado desde MATLAB.');
finalRoot = slst_path('final');
sourceDir = fullfile(finalRoot,'Iteracion_1','02_resultados', ...
    'asociacion_sway_semg_B2B3');
joinedFile = fullfile(sourceDir,'IT1_ASOC_02_joined_trials.csv');
oldInteractionFile = fullfile(sourceDir, ...
    'IT1_ASOC_02_group_block_slope_interactions.csv');
outputDir = fullfile(sourceDir,'pendientes_por_grupo_bloque');
assert(isfile(joinedFile) && isfile(oldInteractionFile), ...
    'Ejecute primero IT1_ASOC_02: faltan sus tablas de entrada.');

T = readtable(joinedFile,'TextType','string');
T.TrialKey = strtrim(string(T.TrialKey));
T.Subject = upper(strtrim(string(T.Subject)));
T.Group = lower(strtrim(string(T.Group)));
T.Block = upper(strtrim(string(T.Block)));
assert(height(T)==807 && numel(unique(T.TrialKey))==807 && ...
    numel(unique(T.Subject))==27,'Se esperaban 807 trials unicos y 27 sujetos.');
assert(all(ismember(T.Group,["placebo","anestesia"])) && ...
    all(ismember(T.Block,["B2","B3"])),'Grupo o bloque inesperado.');
assert(sum(T.Group=="placebo" & T.Block=="B2")==223 && ...
    sum(T.Group=="placebo" & T.Block=="B3")==224 && ...
    sum(T.Group=="anestesia" & T.Block=="B2")==180 && ...
    sum(T.Group=="anestesia" & T.Block=="B3")==180, ...
    'Los recuentos grupo x bloque no coinciden con los canonicos.');
assert(height(unique(T(:,{'Subject','Block'}),'rows'))==54, ...
    'Se esperaban 54 combinaciones sujeto x bloque.');

Y = double(T.area95_exc_cm2_dlogB1);
predictors = ["TA_RMS_dlogB1";"GM_RMS_dlogB1"; ...
    "RudolphCCI_deltaB1"];
groups = ["placebo","anestesia"];
blocks = ["B2","B3"];
assert(all(isfinite(Y)),'El log ratio de sway contiene datos no finitos.');
prior = readtable(oldInteractionFile,'TextType','string');

slopeRows = cell(12,16);
contrastRows = cell(6,15);
interactionRows = cell(3,9);
centerRows = cell(3,4);
slopeIndex = 0;
contrastIndex = 0;

for k = 1:numel(predictors)
    predictor = predictors(k);
    x = double(T.(char(predictor)));
    assert(all(isfinite(x)),'Datos no finitos en %s.',predictor);
    [idGroup,~,~] = findgroups(T.Subject,T.Block);
    xMean = splitapply(@mean,x,idGroup);
    xWithin = x-xMean(idGroup);
    withinSD = std(xWithin,0); % Igual que IT1_ASOC_02.
    maxCenterError = max(abs(splitapply(@mean,xWithin,idGroup)));
    assert(isfinite(withinSD) && withinSD>0 && maxCenterError<1e-10, ...
        'Error al centrar el predictor %s.',predictor);
    centerRows(k,:) = {predictor,withinSD,maxCenterError, ...
        numel(unique(idGroup))};

    D = table(Y,xWithin/withinSD,categorical(T.Subject), ...
        categorical(T.Group,{'placebo','anestesia'}), ...
        categorical(T.Block,{'B2','B3'}), ...
        'VariableNames',{'Y','Xz','Subject','Group','Block'});
    model = fitlme(D,'Y ~ Xz*Group*Block + (1|Subject)', ...
        'FitMethod','REML','DummyVarCoding','effects');
    X = double(designMatrix(model,'Fixed'));
    beta = double(fixedEffects(model));
    covBeta = double(model.CoefficientCovariance);
    assert(size(X,1)==807 && size(X,2)==numel(beta), ...
        'No coinciden la matriz de diseno y los coeficientes fijos.');

    H = cell(2,2);
    results = cell(2,2);
    for gi = 1:2
        for bi = 1:2
            H{gi,bi} = localSlopeVector(X,D,groups(gi),blocks(bi));
            results{gi,bi} = localContrast(model,beta,covBeta,H{gi,bi});
            c = results{gi,bi};
            slopeIndex = slopeIndex+1;
            keep = T.Group==groups(gi) & T.Block==blocks(bi);
            slopeRows(slopeIndex,:) = {predictor,groups(gi),blocks(bi), ...
                sum(keep),numel(unique(T.Subject(keep))),withinSD, ...
                c.Estimate,c.SE,c.Lower,c.Upper,c.DF2,c.pValue, ...
                100*expm1(c.Estimate),100*expm1(c.Lower), ...
                100*expm1(c.Upper),"log ratio de area por 1 SD"};
        end
    end

    for gi = 1:2
        h = H{gi,2}-H{gi,1}; % B3 menos B2, dentro del mismo grupo.
        c = localContrast(model,beta,covBeta,h);
        contrastIndex = contrastIndex+1;
        keep = T.Group==groups(gi);
        pctB2 = 100*expm1(results{gi,1}.Estimate);
        pctB3 = 100*expm1(results{gi,2}.Estimate);
        contrastRows(contrastIndex,:) = {predictor,groups(gi), ...
            sum(keep),numel(unique(T.Subject(keep))),withinSD, ...
            c.Estimate,c.SE,c.Lower,c.Upper,c.DF2,c.pValue, ...
            pctB2,pctB3,pctB3-pctB2, ...
            "B3-B2 de la pendiente logaritmica"};
    end

    hThreeWay = (H{2,2}-H{2,1})-(H{1,2}-H{1,1});
    threeWay = localContrast(model,beta,covBeta,hThreeWay);
    a = anova(model,'DFMethod','satterthwaite');
    terms = string(a.Term);
    item = contains(terms,"Xz") & contains(terms,"Group") & ...
        contains(terms,"Block");
    assert(sum(item)==1,'No se identifico Xz:Group:Block.');
    pCurrent = double(a.pValue(item));
    pPrevious = prior.pValue(prior.SwayMetric=="area95_exc_cm2" & ...
        prior.SwayScale=="LogRatioB1" & prior.Predictor==predictor);
    qPrevious = prior.qValueWithinFamily( ...
        prior.SwayMetric=="area95_exc_cm2" & ...
        prior.SwayScale=="LogRatioB1" & prior.Predictor==predictor);
    assert(isscalar(pPrevious) && abs(pCurrent-pPrevious)<1e-4 && ...
        abs(threeWay.pValue-pCurrent)<1e-4, ...
        'El modelo de %s no reproduce la interaccion previa.',predictor);
    interactionRows(k,:) = {predictor,threeWay.Estimate, ...
        threeWay.Lower,threeWay.Upper,threeWay.DF2,pCurrent, ...
        pPrevious,qPrevious,abs(pCurrent-pPrevious)};
    fprintf('[%d/3] %s: pendientes y contrastes calculados\n',k,predictor);
end

Slopes = cell2table(slopeRows,'VariableNames',{ ...
    'Predictor','Group','Block','NTrials','NSubjects', ...
    'PredictorWithinBlockSD','BetaLogAreaPer1SD','SE', ...
    'CI95LowerUnadjusted','CI95UpperUnadjusted', ...
    'DF_Satterthwaite','pRawSlopeVsZero', ...
    'PercentSwayPer1SD','CI95LowerPercentUnadjusted', ...
    'CI95UpperPercentUnadjusted','Interpretation'});
Contrasts = cell2table(contrastRows,'VariableNames',{ ...
    'Predictor','Group','NTrials','NSubjects','PredictorWithinBlockSD', ...
    'DeltaBeta_B3minusB2','SE','CI95LowerUnadjusted', ...
    'CI95UpperUnadjusted','DF_Satterthwaite','pRaw', ...
    'PercentEffect_B2','PercentEffect_B3', ...
    'PercentPointDifference_Descriptive','Interpretation'});
Contrasts.pHolmAcrossSix = localHolm(Contrasts.pRaw);
Contrasts.SignificantHolm = Contrasts.pHolmAcrossSix<0.05;
Interactions = cell2table(interactionRows,'VariableNames',{ ...
    'Predictor','DeltaDeltaBeta_AnesthesiaMinusPlacebo', ...
    'CI95LowerUnadjusted','CI95UpperUnadjusted', ...
    'DF_Satterthwaite','pCurrent','pPrevious', ...
    'qPreviousFDRacrossThree','AbsolutePError'});
CenterQC = cell2table(centerRows,'VariableNames',{ ...
    'Predictor','PredictorWithinBlockSD', ...
    'MaximumSubjectBlockMeanAfterCentering','NSubjectBlocks'});

if ~isfolder(outputDir); mkdir(outputDir); end
writetable(Slopes,fullfile(outputDir,'IT1_ASOC_03_slopes_by_group_block.csv'));
writetable(Contrasts,fullfile(outputDir, ...
    'IT1_ASOC_03_B3minusB2_within_group.csv'));
writetable(Interactions,fullfile(outputDir, ...
    'IT1_ASOC_03_between_group_interaction_QC.csv'));
writetable(CenterQC,fullfile(outputDir,'IT1_ASOC_03_centering_QC.csv'));
save(fullfile(outputDir,'IT1_ASOC_03_summary.mat'), ...
    'Slopes','Contrasts','Interactions','CenterQC','joinedFile', ...
    'oldInteractionFile');

fprintf('\n=== PENDIENTES POR GRUPO Y BLOQUE ===\n');
disp(Slopes(:,{'Predictor','Group','Block','PercentSwayPer1SD', ...
    'CI95LowerPercentUnadjusted','CI95UpperPercentUnadjusted'}));
fprintf('\n=== CAMBIO B3-B2 DE LA ASOCIACION DENTRO DE CADA GRUPO ===\n');
disp(Contrasts(:,{'Predictor','Group','DeltaBeta_B3minusB2', ...
    'CI95LowerUnadjusted','CI95UpperUnadjusted','pRaw', ...
    'pHolmAcrossSix','SignificantHolm'}));
fprintf('\n=== CONTROL: DIFERENCIA DE CAMBIOS ENTRE GRUPOS ===\n');
disp(Interactions(:,{'Predictor','pCurrent','qPreviousFDRacrossThree'}));
fprintf('Resultados: %s\n',outputDir);
fprintf(['Interpretacion: la prueba principal es la diferencia de ' ...
    'pendientes B3-B2 dentro de cada grupo, con Holm sobre 6 pruebas.\n']);

function h = localSlopeVector(X,D,group,block)
mask = string(D.Group)==group & string(D.Block)==block;
idx = find(mask);
assert(numel(idx)>=2,'No hay suficientes trials en %s/%s.',group,block);
[~,lo] = min(D.Xz(idx));
[~,hi] = max(D.Xz(idx));
deltaX = D.Xz(idx(hi))-D.Xz(idx(lo));
assert(deltaX>1e-6,'Variacion insuficiente de Xz en %s/%s.',group,block);
h = (X(idx(hi),:)-X(idx(lo),:))/deltaX;
end

function c = localContrast(model,beta,covBeta,h)
h = double(h(:)');
c.Estimate = h*beta;
c.SE = sqrt(max(0,h*covBeta*h'));
[c.pValue,~,~,c.DF2] = coefTest(model,h,0, ...
    'DFMethod','satterthwaite');
assert(all(isfinite([c.Estimate,c.SE,c.pValue,c.DF2])) && ...
    c.SE>0 && c.DF2>0,'Contraste invalido.');
halfWidth = tinv(0.975,c.DF2)*c.SE;
c.Lower = c.Estimate-halfWidth;
c.Upper = c.Estimate+halfWidth;
end

function adjusted = localHolm(p)
p = double(p(:));
assert(all(isfinite(p) & p>=0 & p<=1),'Valores P invalidos.');
[sorted,order] = sort(p);
n = numel(p);
sortedAdjusted = zeros(n,1);
for i = 1:n
    sortedAdjusted(i) = (n-i+1)*sorted(i);
    if i>1
        sortedAdjusted(i) = max(sortedAdjusted(i),sortedAdjusted(i-1));
    end
end
adjusted = zeros(n,1);
adjusted(order) = min(1,sortedAdjusted);
end
