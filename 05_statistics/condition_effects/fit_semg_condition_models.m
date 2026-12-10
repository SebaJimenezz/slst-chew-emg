% Modelos REML tipo III y contrastes Holm de amplitud y coactivación.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;
fprintf('\n=== PASO EMG 12: LMM REML FINALES CON OMNIBUS TIPO III ===\n');

thisFile = mfilename('fullpath');
if isempty(thisFile)
    error('Guarde y ejecute este archivo directamente desde MATLAB.');
end
scriptDir = fileparts(thisFile);

finalRoot = slst_path('final');
assert(isfolder(finalRoot),'No se encontro la carpeta final:\n%s',finalRoot);

ampDataFile = fullfile(finalRoot,'03_resultados','semg','amplitud', ...
    'normalizacion_B1','semg_amplitude_canonical_normB1_per_trial_3s.csv');
coactDataFile = fullfile(finalRoot,'03_resultados','semg', ...
    'coactivacion_rms_020_320','normalizacion_B1', ...
    'semg_coactivation_RMS50_canonical_normB1_per_trial_020_320.csv');

oldAmpLMMFile = fullfile(finalRoot,'03_resultados','semg','amplitud', ...
    'normalizacion_B1','estadistica', ...
    'LMM_amplitude_canonical_normB1_dlog_3s.csv');
oldCoactLMMFile = fullfile(finalRoot,'03_resultados','semg', ...
    'coactivacion_rms_020_320','normalizacion_B1','estadistica', ...
    'LMM_coactivation_RMS50_canonical_normB1_020_320.csv');
oldAmpPostFile = fullfile(finalRoot,'03_resultados','semg','amplitud', ...
    'normalizacion_B1','estadistica','posthoc_modelo_historico', ...
    'PostHoc_amplitude_normB1_complete_4contrasts_3s.csv');
oldCoactPostFile = fullfile(finalRoot,'03_resultados','semg', ...
    'coactivacion_rms_020_320','normalizacion_B1','estadistica', ...
    'posthoc_modelo_historico', ...
    'PostHoc_coactivation_normB1_complete_4contrasts_020_320.csv');

for f = {ampDataFile,coactDataFile}
    assert(isfile(f{1}),'Falta el archivo de entrada:\n%s',f{1});
end

outDir = fullfile(finalRoot,'03_resultados','semg', ...
    'LMM_REML_tipoIII_final');
if ~isfolder(outDir); mkdir(outDir); end

A = readtable(ampDataFile,'TextType','string');
ampMetrics = {'RMS_dlog','Peak_dlog','MeanPeak_dlog'};
requiredA = [{'TrialKey','Subject','Group','Block','Muscle', ...
    'AnalysisWindow_s'},ampMetrics];
assert_variables(A,requiredA,'amplitud normalizada');
A = A(A.AnalysisWindow_s==3,:);
A.Subject = categorical(upper(string(A.Subject)));
A.Group = categorical(lower(string(A.Group)),{'placebo','anestesia'});
A.Block = categorical(upper(string(A.Block)),{'B2','B3'});
A.Muscle = categorical(upper(string(A.Muscle)),{'TA','GM'});

assert(height(A)==1614,'Amplitud: se esperaban 1.614 filas.');
assert(numel(unique(A.TrialKey))==807, ...
    'Amplitud: se esperaban 807 trials B2/B3 unicos.');
assert(numel(unique(A.Subject))==27,'Amplitud: se esperaban 27 sujetos.');
assert(~any(isundefined(A.Group)|isundefined(A.Block)|isundefined(A.Muscle)), ...
    'Amplitud: existen categorias no reconocidas.');

C = readtable(coactDataFile,'TextType','string');
coactBaseMetrics = {'CCI_Rudolph_Mean','CCI_Rudolph_Peak', ...
    'CCI_Rudolph_TTP_s_from_onset','Overlap_pct', ...
    'CCI_FalconerWinter'};
coactMetrics = strcat(coactBaseMetrics,'_dB1');
requiredC = [{'TrialKey','Subject','Group','Block', ...
    'RMSWindowRequested_ms','AnalysisStart_s','AnalysisEnd_s'},coactMetrics];
assert_variables(C,requiredC,'coactivacion normalizada');
C.Subject = categorical(upper(string(C.Subject)));
C.Group = categorical(lower(string(C.Group)),{'placebo','anestesia'});
C.Block = categorical(upper(string(C.Block)),{'B2','B3'});

assert(height(C)==807 && numel(unique(C.TrialKey))==807, ...
    'Coactivacion: se esperaban 807 trials B2/B3 unicos.');
assert(numel(unique(C.Subject))==27, ...
    'Coactivacion: se esperaban 27 sujetos.');
assert(all(C.RMSWindowRequested_ms==50), ...
    'Coactivacion: la envolvente principal debe ser RMS de 50 ms.');
assert(all(abs(C.AnalysisEnd_s-C.AnalysisStart_s-3)<1e-12), ...
    'Coactivacion: la ventana debe durar exactamente 3 s.');
assert(~any(isundefined(C.Group)|isundefined(C.Block)), ...
    'Coactivacion: existen categorias no reconocidas.');

ampRoles = ["Principal","Secundaria","Secundaria"];
ampMuscles = ["TA","GM"];
effects = ["Group","Block","Group:Block"];
AmpModels = struct();
ampOmnibusRows = cell(numel(ampMuscles)*numel(ampMetrics)*numel(effects),14);
ampDiagnosticRows = cell(numel(ampMuscles)*numel(ampMetrics),9);
io = 0; diagnosticRow = 0;

for im = 1:numel(ampMuscles)
    muscle = ampMuscles(im);
    D = A(string(A.Muscle)==muscle,:);
    assert(height(D)==807,'%s: se esperaban 807 trials.',muscle);
    for ik = 1:numel(ampMetrics)
        metric = string(ampMetrics{ik});
        metricName = char(metric);
        assert(all(isfinite(D.(metricName))), ...
            '%s-%s contiene valores no finitos.',muscle,metric);
        formula = sprintf('%s ~ Group*Block + (1|Subject)',metricName);
        lme = fitlme(D,formula,'FitMethod','REML', ...
            'DummyVarCoding','effects');
        modelName = matlab.lang.makeValidName(char(muscle+"_"+metric));
        AmpModels.(modelName) = lme;
        AT = anova(lme);
        criterion = lme.ModelCriterion;

        for ie = 1:numel(effects)
            [F,df1,df2,p] = extract_effect(AT,effects(ie));
            eta = (F*df1)/(F*df1+df2);
            io = io+1;
            ampOmnibusRows(io,:) = {"Amplitude",muscle,metric, ...
                ampRoles(ik),effects(ie),height(D),numel(unique(D.Subject)), ...
                df1,df2,F,p,eta,criterion.AIC,criterion.BIC};
        end

        r = residuals(lme,'ResidualType','Pearson');
        diagnosticRow = diagnosticRow+1;
        ampDiagnosticRows(diagnosticRow,:) = {"Amplitude",muscle,metric,numel(r), ...
            mean(r),std(r),skewness(r),kurtosis(r),max(abs(r))};
    end
end

AmpOmnibusREML = cell2table(ampOmnibusRows,'VariableNames',{ ...
    'Domain','Muscle','Metric','MetricRole','Effect','NTrials','NSubjects', ...
    'DF1','DF2','F','pValue','PartialEtaSquaredApprox','AIC','BIC'});
AmpOmnibusREML.FitMethod = repmat("REML",height(AmpOmnibusREML),1);
AmpOmnibusREML.DummyVarCoding = repmat("effects",height(AmpOmnibusREML),1);
AmpOmnibusREML.OmnibusTest = repmat("Marginal Type III", ...
    height(AmpOmnibusREML),1);
AmpDiagnosticsREML = cell2table(ampDiagnosticRows,'VariableNames',{ ...
    'Domain','Muscle','Metric','NResiduals','MeanPearsonResidual', ...
    'SDPearsonResidual','SkewnessPearsonResidual', ...
    'KurtosisPearsonResidual','MaximumAbsolutePearsonResidual'});

coactRoles = ["Principal","Secundaria","Exploratoria", ...
    "Secundaria","Sensibilidad"];
CoactModels = struct();
coactOmnibusRows = cell(numel(coactMetrics)*numel(effects),14);
coactDiagnosticRows = cell(numel(coactMetrics),9);
io = 0; diagnosticRow = 0;

for ik = 1:numel(coactMetrics)
    metric = string(coactMetrics{ik});
    metricName = char(metric);
    assert(all(isfinite(C.(metricName))), ...
        '%s contiene valores no finitos.',metric);
    formula = sprintf('%s ~ Group*Block + (1|Subject)',metricName);
    lme = fitlme(C,formula,'FitMethod','REML', ...
        'DummyVarCoding','effects');
    CoactModels.(matlab.lang.makeValidName(char(metric))) = lme;
    AT = anova(lme);
    criterion = lme.ModelCriterion;

    for ie = 1:numel(effects)
        [F,df1,df2,p] = extract_effect(AT,effects(ie));
        eta = (F*df1)/(F*df1+df2);
        io = io+1;
        coactOmnibusRows(io,:) = {"Coactivation","TA_GM",metric, ...
            coactRoles(ik),effects(ie),height(C),numel(unique(C.Subject)), ...
            df1,df2,F,p,eta,criterion.AIC,criterion.BIC};
    end

    r = residuals(lme,'ResidualType','Pearson');
    diagnosticRow = diagnosticRow+1;
    coactDiagnosticRows(diagnosticRow,:) = {"Coactivation","TA_GM",metric,numel(r), ...
        mean(r),std(r),skewness(r),kurtosis(r),max(abs(r))};
end

CoactOmnibusREML = cell2table(coactOmnibusRows,'VariableNames',{ ...
    'Domain','Muscle','Metric','MetricRole','Effect','NTrials','NSubjects', ...
    'DF1','DF2','F','pValue','PartialEtaSquaredApprox','AIC','BIC'});
CoactOmnibusREML.FitMethod = repmat("REML",height(CoactOmnibusREML),1);
CoactOmnibusREML.DummyVarCoding = repmat("effects", ...
    height(CoactOmnibusREML),1);
CoactOmnibusREML.OmnibusTest = repmat("Marginal Type III", ...
    height(CoactOmnibusREML),1);
CoactDiagnosticsREML = cell2table(coactDiagnosticRows,'VariableNames',{ ...
    'Domain','Muscle','Metric','NResiduals','MeanPearsonResidual', ...
    'SDPearsonResidual','SkewnessPearsonResidual', ...
    'KurtosisPearsonResidual','MaximumAbsolutePearsonResidual'});

AmpPosthocREML = table();
AmpPosthocModelsReference = struct();
for im = 1:numel(ampMuscles)
    muscle = ampMuscles(im);
    D = A(string(A.Muscle)==muscle,:);
    for ik = 1:numel(ampMetrics)
        metric = string(ampMetrics{ik});
        key = char(muscle+"_"+metric);
        metricName = char(metric);
        formula = sprintf('%s ~ Group*Block + (1|Subject)',metricName);
        lme = fitlme(D,formula,'FitMethod','REML', ...
            'DummyVarCoding','reference');
        AmpPosthocModelsReference.(matlab.lang.makeValidName(key)) = lme;
        triggered = any(AmpOmnibusREML.Muscle==muscle & ...
            AmpOmnibusREML.Metric==metric & ...
            ismember(AmpOmnibusREML.Effect,["Block","Group:Block"]) & ...
            AmpOmnibusREML.pValue<0.05);
        P = four_contrasts(lme,"Amplitude",muscle,metric,ampRoles(ik));
        P.OmnibusTriggered_REML = repmat(triggered,height(P),1);
        AmpPosthocREML = [AmpPosthocREML;P]; %#ok<AGROW>
    end
end

CoactPosthocREML = table();
CoactPosthocModelsReference = struct();
for ik = 1:numel(coactMetrics)
    metric = string(coactMetrics{ik});
    metricName = char(metric);
    formula = sprintf('%s ~ Group*Block + (1|Subject)',metricName);
    lme = fitlme(C,formula,'FitMethod','REML', ...
        'DummyVarCoding','reference');
    CoactPosthocModelsReference.(matlab.lang.makeValidName(metricName)) = lme;
    triggered = any(CoactOmnibusREML.Metric==metric & ...
        ismember(CoactOmnibusREML.Effect,["Block","Group:Block"]) & ...
        CoactOmnibusREML.pValue<0.05);
    P = four_contrasts(lme,"Coactivation","TA_GM",metric,coactRoles(ik));
    P.OmnibusTriggered_REML = repmat(triggered,height(P),1);
    CoactPosthocREML = [CoactPosthocREML;P]; %#ok<AGROW>
end

OmnibusComparison = table();
if isfile(oldAmpLMMFile)
    Old = readtable(oldAmpLMMFile,'TextType','string');
    OmnibusComparison = [OmnibusComparison; ...
        compare_omnibus(Old,AmpOmnibusREML,"Amplitude")]; %#ok<AGROW>
else
    warning('No se encontro el LMM previo de amplitud para comparar.');
end
if isfile(oldCoactLMMFile)
    Old = readtable(oldCoactLMMFile,'TextType','string');
    OmnibusComparison = [OmnibusComparison; ...
        compare_omnibus(Old,CoactOmnibusREML,"Coactivation")]; %#ok<AGROW>
else
    warning('No se encontro el LMM previo de coactivacion para comparar.');
end

PosthocComparison = table();
if isfile(oldAmpPostFile)
    Old = readtable(oldAmpPostFile,'TextType','string');
    PosthocComparison = [PosthocComparison; ...
        compare_posthoc(Old,AmpPosthocREML,"Amplitude")]; %#ok<AGROW>
else
    warning('No se encontro el post hoc previo de amplitud para comparar.');
end
if isfile(oldCoactPostFile)
    Old = readtable(oldCoactPostFile,'TextType','string');
    PosthocComparison = [PosthocComparison; ...
        compare_posthoc(Old,CoactPosthocREML,"Coactivation")]; %#ok<AGROW>
else
    warning('No se encontro el post hoc previo de coactivacion para comparar.');
end

ampOmnibusFile = fullfile(outDir,'LMM_amplitude_normB1_REML_TypeIII.csv');
coactOmnibusFile = fullfile(outDir,'LMM_coactivation_normB1_REML_TypeIII.csv');
ampPostFile = fullfile(outDir,'PostHoc_amplitude_normB1_REML_all.csv');
coactPostFile = fullfile(outDir,'PostHoc_coactivation_normB1_REML_all.csv');
omnibusComparisonFile = fullfile(outDir, ...
    'Comparison_previous_referenceML_vs_REML_TypeIII_omnibus.csv');
posthocComparisonFile = fullfile(outDir, ...
    'Comparison_previousML_vs_REML_posthoc.csv');
diagnosticFile = fullfile(outDir,'LMM_REML_TypeIII_residual_diagnostics.csv');
matFile = fullfile(outDir,'LMM_normalized_REML_TypeIII_models.mat');
metadataFile = fullfile(outDir,'LMM_REML_TypeIII_metadata.txt');

writetable(AmpOmnibusREML,ampOmnibusFile);
writetable(CoactOmnibusREML,coactOmnibusFile);
writetable(AmpPosthocREML,ampPostFile);
writetable(CoactPosthocREML,coactPostFile);
if ~isempty(OmnibusComparison)
    writetable(OmnibusComparison,omnibusComparisonFile);
end
if ~isempty(PosthocComparison)
    writetable(PosthocComparison,posthocComparisonFile);
end
writetable([AmpDiagnosticsREML;CoactDiagnosticsREML],diagnosticFile);
save(matFile,'AmpOmnibusREML','CoactOmnibusREML','AmpPosthocREML', ...
    'CoactPosthocREML','OmnibusComparison','PosthocComparison', ...
    'AmpDiagnosticsREML','CoactDiagnosticsREML','AmpModels', ...
    'CoactModels','AmpPosthocModelsReference', ...
    'CoactPosthocModelsReference','-v7.3');

fid = fopen(metadataFile,'w');
assert(fid>0,'No se pudo escribir el archivo de metadatos.');
cleanup = onCleanup(@() fclose(fid));
fprintf(fid,'PASO EMG 12 — LMM finales REML con omnibus tipo III\n');
fprintf(fid,'Fecha: %s\n',char(datetime('now')));
fprintf(fid,'Metodo de ajuste: REML explicito\n');
fprintf(fid,'Omnibus: codificacion de efectos, pruebas marginales tipo III\n');
fprintf(fid,'Post hoc: modelo equivalente con codificacion de referencia\n');
fprintf(fid,'Estructura aleatoria: (1|Subject)\n');
fprintf(fid,'Efectos fijos: Group*Block\n');
fprintf(fid,'Amplitud: 6 modelos; 807 trials B2/B3 por musculo\n');
fprintf(fid,'Coactivacion: 5 modelos; 807 trials B2/B3\n');
fprintf(fid,'Post hoc: cuatro contrastes; Holm dentro de cada metrica\n');
fprintf(fid,'No se recalcularon metricas ni normalizaciones.\n');
clear cleanup;

fprintf('\n=== CONTROL PRINCIPAL ===\n');
fprintf('Metodo de ajuste: REML explicito\n');
fprintf('Omnibus: codificacion de efectos (tipo III)\n');
fprintf('Post hoc: codificacion de referencia equivalente\n');
fprintf('Modelos amplitud: %d (esperado: 6)\n', ...
    numel(fieldnames(AmpModels)));
fprintf('Modelos coactivacion: %d (esperado: 5)\n', ...
    numel(fieldnames(CoactModels)));
fprintf('Trials B2/B3 por musculo de amplitud: 807\n');
fprintf('Trials B2/B3 de coactivacion: 807\n');

fprintf('\n=== EFECTOS OMNIBUS REML TIPO III CON p < 0.05 ===\n');
SigOmnibus = [AmpOmnibusREML;CoactOmnibusREML];
SigOmnibus = SigOmnibus(SigOmnibus.pValue<0.05,:);
if isempty(SigOmnibus)
    fprintf('Ningun efecto omnibus alcanzo p < 0.05.\n');
else
    disp(SigOmnibus(:,{'Domain','Muscle','Metric','Effect','F', ...
        'DF1','DF2','pValue'}));
end

fprintf('\n=== POST HOC REML ACTIVADOS Y SIGNIFICATIVOS HOLM4 ===\n');
AllPost = [AmpPosthocREML;CoactPosthocREML];
SigPost = AllPost(AllPost.OmnibusTriggered_REML & ...
    AllPost.pValue_HolmAll4<0.05,:);
if isempty(SigPost)
    fprintf('Ningun contraste activado sobrevivio Holm sobre cuatro.\n');
else
    disp(SigPost(:,{'Domain','Muscle','Metric','Effect','Within', ...
        'Comparison','Estimate','CI95_Lower','CI95_Upper','pValue', ...
        'pValue_HolmAll4'}));
end

if ~isempty(OmnibusComparison)
    Changed = OmnibusComparison( ...
        OmnibusComparison.SignificanceChanged,:);
    fprintf(['\n=== CAMBIOS DE CLASIFICACION p < 0.05: ' ...
        'REFERENCIA-ML PREVIO vs REML-TIPO III ===\n']);
    if isempty(Changed)
        fprintf('Ningun efecto cambio su clasificacion nominal.\n');
    else
        disp(Changed(:,{'Domain','Muscle','Metric','Effect', ...
            'Previous_pValue','REML_pValue','Status'}));
    end
end

fprintf('\nPASO EMG 12 COMPLETADO.\n');
fprintf('Carpeta de resultados:\n  %s\n',outDir);
fprintf('Comparacion omnibus:\n  %s\n',omnibusComparisonFile);
fprintf('Comparacion post hoc:\n  %s\n',posthocComparisonFile);

function assert_variables(T,required,label)
missing = setdiff(required,T.Properties.VariableNames);
if ~isempty(missing)
    error('%s no contiene: %s',label,strjoin(missing,', '));
end
end

function [F,DF1,DF2,p] = extract_effect(A,effect)
if istable(A)
    vars = A.Properties.VariableNames;
    if ismember('Term',vars)
        names = string(A.Term);
    elseif ismember('Name',vars)
        names = string(A.Name);
    else
        names = string(A.Properties.RowNames);
    end
elseif isa(A,'dataset')
    vars = A.Properties.VarNames;
    if ismember('Term',vars)
        names = string(A.Term);
    elseif ismember('Name',vars)
        names = string(A.Name);
    else
        error('La salida dataset no contiene Term ni Name.');
    end
else
    error('Formato ANOVA no reconocido.');
end
idx = find(names==effect,1);
if isempty(idx); error('No se encontro el efecto %s.',effect); end
F = double(A.FStat(idx));
if ismember('DF1',vars)
    DF1 = double(A.DF1(idx));
    DF2 = double(A.DF2(idx));
elseif ismember('DF',vars) && ismember('DFDen',vars)
    DF1 = double(A.DF(idx));
    DF2 = double(A.DFDen(idx));
else
    error('No se reconocen los grados de libertad.');
end
p = double(A.pValue(idx));
end

function P = four_contrasts(lme,domain,muscle,metric,role)
names = string(lme.CoefficientNames);
blockB3 = "Block_B3";
groupAnesthesia = "Group_anestesia";
interactionB3 = interaction_name(names,"B3");

contrast = [ ...
    make_contrast(names,[blockB3],[]); ...
    make_contrast(names,[blockB3,interactionB3],[]); ...
    make_contrast(names,[groupAnesthesia],[]); ...
    make_contrast(names,[groupAnesthesia,interactionB3],[])];

effect = ["Block";"Block";"Group";"Group"];
within = ["placebo";"anestesia";"B2";"B3"];
comparison = ["B3-B2";"B3-B2"; ...
    "anestesia-placebo";"anestesia-placebo"];
family = ["B3-B2_within_group";"B3-B2_within_group"; ...
    "Group_within_block";"Group_within_block"];

beta = fixedEffects(lme);
V = lme.CoefficientCovariance;
n = 4;
estimate = nan(n,1); se = nan(n,1); tStat = nan(n,1);
F = nan(n,1); df1 = nan(n,1); df2 = nan(n,1); p = nan(n,1);
ciLow = nan(n,1); ciHigh = nan(n,1);
for i = 1:n
    [p(i),F(i),df1(i),df2(i)] = coefTest(lme,contrast(i,:));
    estimate(i) = contrast(i,:)*beta;
    se(i) = sqrt(contrast(i,:)*V*contrast(i,:)');
    tStat(i) = estimate(i)/se(i);
    critical = tinv(0.975,df2(i));
    ciLow(i) = estimate(i)-critical*se(i);
    ciHigh(i) = estimate(i)+critical*se(i);
end

pHolmFamily2 = nan(n,1);
pHolmFamily2(1:2) = holm_adjust(p(1:2));
pHolmFamily2(3:4) = holm_adjust(p(3:4));
pHolm4 = holm_adjust(p);

P = table(repmat(domain,n,1),repmat(muscle,n,1), ...
    repmat(metric,n,1),repmat(role,n,1),family,effect,within,comparison, ...
    estimate,se,tStat,F,df1,df2,ciLow,ciHigh,p,pHolmFamily2,pHolm4, ...
    'VariableNames',{'Domain','Muscle','Metric','MetricRole', ...
    'ContrastFamily','Effect','Within','Comparison','Estimate','SE','t', ...
    'F','DF1','DF2','CI95_Lower','CI95_Upper','pValue', ...
    'pValue_HolmFamily2','pValue_HolmAll4'});
P.FitMethod = repmat("REML",height(P),1);
P.DummyVarCoding = repmat("reference",height(P),1);
end

function C = make_contrast(names,positive,negative)
C = zeros(1,numel(names));
for term = positive
    idx = find(names==term,1);
    if isempty(idx); error('No existe el coeficiente %s.',term); end
    C(idx) = C(idx)+1;
end
for term = negative
    idx = find(names==term,1);
    if isempty(idx); error('No existe el coeficiente %s.',term); end
    C(idx) = C(idx)-1;
end
end

function name = interaction_name(names,block)
candidates = ["Group_anestesia:Block_"+block, ...
    "Block_"+block+":Group_anestesia"];
idx = find(ismember(candidates,names),1);
if isempty(idx); error('No se encontro la interaccion para %s.',block); end
name = candidates(idx);
end

function adjusted = holm_adjust(p)
p = double(p(:));
[ps,order] = sort(p,'ascend');
m = numel(ps);
a = (m-(1:m)'+1).*ps;
a = cummax(a);
a = min(a,1);
adjusted = nan(m,1);
adjusted(order) = a;
end

function Comparison = compare_omnibus(Old,New,domain)
required = {'Metric','Effect','pValue'};
assert_variables(Old,required,'LMM previo');
if ismember('Muscle',Old.Properties.VariableNames)
    oldMuscle = upper(string(Old.Muscle));
else
    oldMuscle = repmat("TA_GM",height(Old),1);
end
oldMetric = string(Old.Metric);
oldEffect = string(Old.Effect);

n = height(New);
previousP = nan(n,1);
for i = 1:n
    idx = oldMuscle==upper(string(New.Muscle(i))) & ...
        oldMetric==string(New.Metric(i)) & oldEffect==string(New.Effect(i));
    if nnz(idx)==1; previousP(i) = double(Old.pValue(idx)); end
end

remlP = double(New.pValue);
previousSig = previousP<0.05;
remlSig = remlP<0.05;
changed = isfinite(previousP) & previousSig~=remlSig;
status = repmat("Unchanged",n,1);
status(~isfinite(previousP)) = "Previous result unavailable";
status(changed & remlSig) = "Becomes significant in final Type III model";
status(changed & ~remlSig) = "No longer significant in final Type III model";

Comparison = table(repmat(domain,n,1),string(New.Muscle), ...
    string(New.Metric),string(New.Effect),previousP,remlP,remlP-previousP, ...
    previousSig,remlSig,changed,status, ...
    'VariableNames',{'Domain','Muscle','Metric','Effect', ...
    'Previous_pValue','REML_pValue','Delta_pValue','PreviousSignificant', ...
    'REMLSignificant','SignificanceChanged','Status'});
end

function Comparison = compare_posthoc(Old,New,domain)
required = {'Metric','Effect','Within','Comparison','pValue', ...
    'pValue_HolmAll4'};
assert_variables(Old,required,'post hoc previo');
if ismember('Muscle',Old.Properties.VariableNames)
    oldMuscle = upper(string(Old.Muscle));
else
    oldMuscle = repmat("TA_GM",height(Old),1);
end

n = height(New);
previousP = nan(n,1); previousHolm = nan(n,1);
for i = 1:n
    idx = oldMuscle==upper(string(New.Muscle(i))) & ...
        string(Old.Metric)==string(New.Metric(i)) & ...
        string(Old.Effect)==string(New.Effect(i)) & ...
        string(Old.Within)==string(New.Within(i)) & ...
        string(Old.Comparison)==string(New.Comparison(i));
    if nnz(idx)==1
        previousP(i) = double(Old.pValue(idx));
        previousHolm(i) = double(Old.pValue_HolmAll4(idx));
    end
end

remlP = double(New.pValue);
remlHolm = double(New.pValue_HolmAll4);
previousSig = previousHolm<0.05;
remlSig = remlHolm<0.05;
changed = isfinite(previousHolm) & previousSig~=remlSig;
status = repmat("Unchanged",n,1);
status(~isfinite(previousHolm)) = "Previous contrast unavailable";
status(changed & remlSig) = "Becomes significant with REML";
status(changed & ~remlSig) = "No longer significant with REML";

Comparison = table(repmat(domain,n,1),string(New.Muscle), ...
    string(New.Metric),string(New.Effect),string(New.Within), ...
    string(New.Comparison),previousP,remlP,previousHolm,remlHolm, ...
    previousSig,remlSig,changed,status, ...
    'VariableNames',{'Domain','Muscle','Metric','Effect','Within', ...
    'Comparison','Previous_pValue','REML_pValue', ...
    'Previous_pValue_HolmAll4','REML_pValue_HolmAll4', ...
    'PreviousSignificantHolm4','REMLSignificantHolm4', ...
    'SignificanceChanged','Status'});
end
