% Sensibilidad con pendientes aleatorias o medias por participante y bloque; no reemplaza los modelos finales.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

scriptPath = mfilename('fullpath');
if isempty(scriptPath)
    error('Ejecute este archivo guardado directamente desde MATLAB.');
end
codeDir = fileparts(scriptPath);
projectDir = slst_path('final');

ampTrialFile = fullfile(projectDir,'03_resultados','semg','amplitud', ...
    'normalizacion_B1','semg_amplitude_canonical_normB1_per_trial_3s.csv');
ampHistoricalFile = fullfile(projectDir,'03_resultados','semg', ...
    'amplitud','normalizacion_B1','estadistica', ...
    'LMM_amplitude_canonical_normB1_dlog_3s.csv');
ampOutputDir = fullfile(projectDir,'03_resultados','semg','amplitud', ...
    'normalizacion_B1','estadistica','validacion_sujeto');

coactTrialFile = fullfile(projectDir,'03_resultados','semg', ...
    'coactivacion_rms_020_320','normalizacion_B1', ...
    'semg_coactivation_RMS50_canonical_normB1_per_trial_020_320.csv');
coactHistoricalFile = fullfile(projectDir,'03_resultados','semg', ...
    'coactivacion_rms_020_320','normalizacion_B1','estadistica', ...
    'LMM_coactivation_RMS50_canonical_normB1_020_320.csv');
coactOutputDir = fullfile(projectDir,'03_resultados','semg', ...
    'coactivacion_rms_020_320','normalizacion_B1','estadistica', ...
    'validacion_sujeto');

jointOutputDir = fullfile(projectDir,'03_resultados','semg', ...
    'validacion_LMM_normalizados');

requiredFiles = {ampTrialFile,ampHistoricalFile, ...
    coactTrialFile,coactHistoricalFile};
for i=1:numel(requiredFiles)
    if ~isfile(requiredFiles{i})
        error('Falta un archivo requerido:\n%s',requiredFiles{i});
    end
end
if ~isfolder(ampOutputDir), mkdir(ampOutputDir); end
if ~isfolder(coactOutputDir), mkdir(coactOutputDir); end
if ~isfolder(jointOutputDir), mkdir(jointOutputDir); end

fprintf('\n=== PASO EMG 09: VALIDACION JERARQUICA DE LMM NORMALIZADOS ===\n');
fprintf('Estos modelos son analisis de sensibilidad.\n');

Amp = readtable(ampTrialFile,'TextType','string');
ampMetrics = {'RMS_dlog','Peak_dlog','MeanPeak_dlog'};
ampRoles = {'Principal','Secundaria','Secundaria'};
ampRequired = [{'Subject','Group','Block','Muscle','TrialKey'},ampMetrics];
assert_variables(Amp,ampRequired,'amplitud normalizada');

Amp.Subject = categorical(upper(string(Amp.Subject)));
Amp.Group = categorical(lower(string(Amp.Group)),{'placebo','anestesia'});
Amp.Block = categorical(upper(string(Amp.Block)),{'B2','B3'});
Amp.Muscle = categorical(upper(string(Amp.Muscle)),{'TA','GM'});

if height(Amp)~=1614 || numel(unique(Amp.Subject))~=27 || ...
        height(unique(Amp(:,{'Subject','Block','Muscle'}),'rows'))~=108
    error('La tabla de amplitud no conserva 1.614 filas, 27 sujetos y 108 celdas.');
end

[AmpValidation,AmpDiagnostics,AmpModels] = validate_domain( ...
    Amp,"Amplitude",["TA","GM"],ampMetrics,ampRoles,true);

AmpHistorical = readtable(ampHistoricalFile,'TextType','string');
AmpComparison = compare_historical(AmpHistorical,AmpValidation, ...
    "Amplitude",true);

writetable(AmpValidation,fullfile(ampOutputDir, ...
    'LMM_amplitude_normB1_random_slope_and_subject_block_mean_3s.csv'));
writetable(AmpDiagnostics,fullfile(ampOutputDir, ...
    'LMM_amplitude_normB1_validation_residual_diagnostics_3s.csv'));
writetable(AmpComparison,fullfile(ampOutputDir, ...
    'LMM_amplitude_normB1_three_model_comparison_3s.csv'));
save(fullfile(ampOutputDir, ...
    'LMM_amplitude_normB1_validation_models_3s.mat'), ...
    'AmpValidation','AmpDiagnostics','AmpComparison','AmpModels','-v7.3');

Coact = readtable(coactTrialFile,'TextType','string');
coactMetrics = {'CCI_Rudolph_Mean_dB1','CCI_Rudolph_Peak_dB1', ...
    'CCI_Rudolph_TTP_s_from_onset_dB1','Overlap_pct_dB1', ...
    'CCI_FalconerWinter_dB1'};
coactRoles = {'Principal','Secundaria','Exploratoria','Secundaria', ...
    'Sensibilidad historica'};
coactRequired = [{'Subject','Group','Block','TrialKey'},coactMetrics];
assert_variables(Coact,coactRequired,'coactivacion normalizada');

Coact.Subject = categorical(upper(string(Coact.Subject)));
Coact.Group = categorical(lower(string(Coact.Group)), ...
    {'placebo','anestesia'});
Coact.Block = categorical(upper(string(Coact.Block)),{'B2','B3'});

if height(Coact)~=807 || numel(unique(Coact.Subject))~=27 || ...
        height(unique(Coact(:,{'Subject','Block'}),'rows'))~=54
    error('La tabla de coactivacion no conserva 807 trials, 27 sujetos y 54 celdas.');
end

[CoactValidation,CoactDiagnostics,CoactModels] = validate_domain( ...
    Coact,"Coactivation","TA_GM",coactMetrics,coactRoles,false);

CoactHistorical = readtable(coactHistoricalFile,'TextType','string');
CoactComparison = compare_historical(CoactHistorical,CoactValidation, ...
    "Coactivation",false);

writetable(CoactValidation,fullfile(coactOutputDir, ...
    'LMM_coactivation_normB1_random_slope_and_subject_block_mean_020_320.csv'));
writetable(CoactDiagnostics,fullfile(coactOutputDir, ...
    'LMM_coactivation_normB1_validation_residual_diagnostics_020_320.csv'));
writetable(CoactComparison,fullfile(coactOutputDir, ...
    'LMM_coactivation_normB1_three_model_comparison_020_320.csv'));
save(fullfile(coactOutputDir, ...
    'LMM_coactivation_normB1_validation_models_020_320.mat'), ...
    'CoactValidation','CoactDiagnostics','CoactComparison', ...
    'CoactModels','-v7.3');

JointComparison = [AmpComparison;CoactComparison];
RobustEffects = JointComparison( ...
    JointComparison.FinalStatus=="Significant in all 3 models",:);
ModelDependentEffects = JointComparison( ...
    JointComparison.FinalStatus~="Significant in all 3 models" & ...
    JointComparison.FinalStatus~="Not significant in any model",:);

writetable(JointComparison,fullfile(jointOutputDir, ...
    'LMM_normB1_amplitude_coactivation_three_model_comparison.csv'));
writetable(RobustEffects,fullfile(jointOutputDir, ...
    'LMM_normB1_effects_significant_in_all_three_models.csv'));
writetable(ModelDependentEffects,fullfile(jointOutputDir, ...
    'LMM_normB1_effects_dependent_on_model.csv'));
save(fullfile(jointOutputDir, ...
    'LMM_normB1_amplitude_coactivation_validation_summary.mat'), ...
    'JointComparison','RobustEffects','ModelDependentEffects');

fprintf('\n=== CONTROL PRINCIPAL ===\n');
fprintf('Amplitud: %d modelos de sensibilidad esperados (6 x 2).\n',12);
fprintf('Coactivacion: %d modelos de sensibilidad esperados (5 x 2).\n',10);
fprintf('Ajustes de amplitud completados: %d de %d.\n', ...
    sum(AmpValidation.Effect=="Group" & AmpValidation.FitStatus=="OK"),12);
fprintf('Ajustes de coactivacion completados: %d de %d.\n', ...
    sum(CoactValidation.Effect=="Group" & ...
    CoactValidation.FitStatus=="OK"),10);

fprintf('\n=== EFECTOS SIGNIFICATIVOS EN LOS TRES MODELOS ===\n');
if isempty(RobustEffects)
    fprintf('Ningun efecto fue significativo en los tres modelos.\n');
else
    disp(RobustEffects(:,{'Domain','Muscle','Metric','Effect', ...
        'Historical_pValue','RandomSlope_pValue', ...
        'SubjectBlockMean_pValue','FinalStatus'}));
end

fprintf('\n=== EFECTOS DEPENDIENTES DEL MODELO ===\n');
if isempty(ModelDependentEffects)
    fprintf('No hubo efectos dependientes del modelo.\n');
else
    disp(ModelDependentEffects(:,{'Domain','Muscle','Metric','Effect', ...
        'Historical_pValue','RandomSlope_pValue', ...
        'SubjectBlockMean_pValue','FinalStatus'}));
end

fprintf('\nPASO EMG 09 COMPLETADO.\n');
fprintf('Sintesis conjunta:\n  %s\n',fullfile(jointOutputDir, ...
    'LMM_normB1_amplitude_coactivation_three_model_comparison.csv'));

function [Results,Diagnostics,Models] = validate_domain( ...
        T,domain,muscles,metrics,roles,hasMuscle)

Results = table();
Diagnostics = table();
Models = struct('RandomSlope',struct(),'SubjectBlockMean',struct());

for imus=1:numel(muscles)
    muscle=muscles(imus);
    if hasMuscle
        Tmus=T(string(T.Muscle)==muscle,:);
    else
        Tmus=T;
    end

    for im=1:numel(metrics)
        metric=string(metrics{im});
        role=string(roles{im});
        if any(~isfinite(Tmus.(char(metric))))
            error('%s-%s contiene valores no finitos.',muscle,metric);
        end

        Ttrial=Tmus(:,{'Subject','Group','Block',char(metric)});
        Ttrial=renamevars(Ttrial,char(metric),'Y');

        formulaA='Y ~ Group*Block + (1 + Block|Subject)';
        [RA,DA,lmeA] = fit_and_extract(Ttrial,domain,muscle,metric,role, ...
            "RandomSlope_Block",formulaA, ...
            "(1 + Block|Subject)",height(Ttrial));
        Results=[Results;RA]; %#ok<AGROW>
        Diagnostics=[Diagnostics;DA]; %#ok<AGROW>
        if ~isempty(lmeA)
            key=matlab.lang.makeValidName(char(muscle+"_"+metric));
            Models.RandomSlope.(key)=lmeA;
        end

        keys=unique(Ttrial(:,{'Subject','Group','Block'}),'rows','stable');
        yMean=nan(height(keys),1);
        nTrials=zeros(height(keys),1);
        for i=1:height(keys)
            idx=Ttrial.Subject==keys.Subject(i) & ...
                Ttrial.Block==keys.Block(i);
            yMean(i)=mean(Ttrial.Y(idx));
            nTrials(i)=sum(idx);
        end
        Tmean=keys;
        Tmean.Y=yMean;
        Tmean.NTrials=nTrials;
        formulaB='Y ~ Group*Block + (1|Subject)';
        [RB,DB,lmeB] = fit_and_extract(Tmean,domain,muscle,metric,role, ...
            "SubjectBlockMean",formulaB,"(1|Subject)",height(Tmean));
        Results=[Results;RB]; %#ok<AGROW>
        Diagnostics=[Diagnostics;DB]; %#ok<AGROW>
        if ~isempty(lmeB)
            key=matlab.lang.makeValidName(char(muscle+"_"+metric));
            Models.SubjectBlockMean.(key)=lmeB;
        end
    end
end
end

function [R,D,lme] = fit_and_extract(T,domain,muscle,metric,role, ...
        modelName,formula,randomStructure,nObs)
effects=["Group";"Block";"Group:Block"];
lme=[];
fitStatus="OK";
fitMessage="";
dfMethod="";
F=nan(3,1); DF1=nan(3,1); DF2=nan(3,1); p=nan(3,1); eta=nan(3,1);
r=nan;

try
    lme=fitlme(T,formula,'FitMethod','REML');
    try
        A=anova(lme,'DFMethod','satterthwaite');
        dfMethod="Satterthwaite";
    catch
        A=anova(lme);
        dfMethod="MATLAB default (Satterthwaite unavailable)";
    end
    for e=1:numel(effects)
        [F(e),DF1(e),DF2(e),p(e)]=extract_effect(A,effects(e));
        eta(e)=(F(e)*DF1(e))/(F(e)*DF1(e)+DF2(e));
    end
    r=residuals(lme,'ResidualType','Pearson');
catch ME
    fitStatus="FAILED";
    fitMessage=string(ME.message);
end

effectMagnitude=strings(3,1);
for iMagnitude=1:3
    effectMagnitude(iMagnitude)=classify_eta(eta(iMagnitude));
end

R=table(repmat(string(domain),3,1),repmat(string(muscle),3,1), ...
    repmat(string(metric),3,1),repmat(string(role),3,1), ...
    repmat(string(modelName),3,1),repmat(string(randomStructure),3,1), ...
    repmat(nObs,3,1),repmat(numel(unique(T.Subject)),3,1), ...
    repmat(string(dfMethod),3,1),effects,F,DF1,DF2,p,eta, ...
    effectMagnitude,repmat(fitStatus,3,1), ...
    repmat(fitMessage,3,1), ...
    'VariableNames',{'Domain','Muscle','Metric','MetricRole','Model', ...
    'RandomStructure','NObservations','NSubjects','DFMethod','Effect', ...
    'F','DF1','DF2','pValue','PartialEtaSquaredApprox', ...
    'EffectSizeMagnitude','FitStatus','FitMessage'});

if fitStatus=="OK"
    D=table(string(domain),string(muscle),string(metric),string(modelName), ...
        numel(r),mean(r),std(r),skewness(r),kurtosis(r),min(r),max(r), ...
        fitStatus,fitMessage,'VariableNames', ...
        {'Domain','Muscle','Metric','Model','NResiduals', ...
        'MeanPearsonResidual','SDPearsonResidual', ...
        'SkewnessPearsonResidual','KurtosisPearsonResidual', ...
        'MinimumPearsonResidual','MaximumPearsonResidual', ...
        'FitStatus','FitMessage'});
else
    D=table(string(domain),string(muscle),string(metric),string(modelName), ...
        0,NaN,NaN,NaN,NaN,NaN,NaN,fitStatus,fitMessage, ...
        'VariableNames',{'Domain','Muscle','Metric','Model', ...
        'NResiduals','MeanPearsonResidual','SDPearsonResidual', ...
        'SkewnessPearsonResidual','KurtosisPearsonResidual', ...
        'MinimumPearsonResidual','MaximumPearsonResidual', ...
        'FitStatus','FitMessage'});
end
end

function C = compare_historical(H,V,domain,hasMuscle)
if hasMuscle
    muscles=upper(string(H.Muscle));
else
    muscles=repmat("TA_GM",height(H),1);
end
metrics=string(H.Metric);
effects=string(H.Effect);
n=height(H);

C=table(repmat(string(domain),n,1),muscles,metrics,effects, ...
    H.DF1,H.DF2,H.pValue,nan(n,1),nan(n,1),nan(n,1),nan(n,1), ...
    strings(n,1),strings(n,1),strings(n,1), ...
    'VariableNames',{'Domain','Muscle','Metric','Effect', ...
    'Historical_DF1','Historical_DF2','Historical_pValue', ...
    'RandomSlope_DF1','RandomSlope_DF2','RandomSlope_pValue', ...
    'SubjectBlockMean_pValue','RandomSlope_FitStatus', ...
    'SubjectBlockMean_FitStatus','FinalStatus'});

for i=1:n
    idxA=V.Muscle==C.Muscle(i) & V.Metric==C.Metric(i) & ...
        V.Effect==C.Effect(i) & V.Model=="RandomSlope_Block";
    idxB=V.Muscle==C.Muscle(i) & V.Metric==C.Metric(i) & ...
        V.Effect==C.Effect(i) & V.Model=="SubjectBlockMean";
    if nnz(idxA)~=1 || nnz(idxB)~=1
        error('Validacion no unica para %s-%s-%s.', ...
            C.Muscle(i),C.Metric(i),C.Effect(i));
    end
    C.RandomSlope_DF1(i)=V.DF1(idxA);
    C.RandomSlope_DF2(i)=V.DF2(idxA);
    C.RandomSlope_pValue(i)=V.pValue(idxA);
    C.SubjectBlockMean_pValue(i)=V.pValue(idxB);
    C.RandomSlope_FitStatus(i)=V.FitStatus(idxA);
    C.SubjectBlockMean_FitStatus(i)=V.FitStatus(idxB);

    if V.FitStatus(idxA)~="OK" || V.FitStatus(idxB)~="OK"
        C.FinalStatus(i)="Incomplete validation";
        continue;
    end
    sig=[C.Historical_pValue(i)<0.05, ...
        C.RandomSlope_pValue(i)<0.05, ...
        C.SubjectBlockMean_pValue(i)<0.05];
    if all(sig)
        C.FinalStatus(i)="Significant in all 3 models";
    elseif ~any(sig)
        C.FinalStatus(i)="Not significant in any model";
    elseif isequal(sig,[true false false])
        C.FinalStatus(i)="Historical model only";
    elseif isequal(sig,[true true false])
        C.FinalStatus(i)="Historical + random slope";
    elseif isequal(sig,[true false true])
        C.FinalStatus(i)="Historical + subject-block mean";
    elseif isequal(sig,[false true true])
        C.FinalStatus(i)="Both sensitivity models only";
    else
        C.FinalStatus(i)="Model-dependent";
    end
end
end

function [F,DF1,DF2,p]=extract_effect(A,effect)
if istable(A)
    vars=A.Properties.VariableNames;
    if ismember('Term',vars)
        names=string(A.Term);
    elseif ismember('Name',vars)
        names=string(A.Name);
    else
        names=string(A.Properties.RowNames);
    end
elseif isa(A,'dataset')
    vars=A.Properties.VarNames;
    if ismember('Term',vars)
        names=string(A.Term);
    elseif ismember('Name',vars)
        names=string(A.Name);
    else
        error('ANOVA dataset sin Term ni Name.');
    end
else
    error('Formato ANOVA no reconocido.');
end
idx=find(names==string(effect),1);
if isempty(idx), error('No se encontro el efecto %s.',effect); end
F=double(A.FStat(idx));
if ismember('DF1',vars)
    DF1=double(A.DF1(idx)); DF2=double(A.DF2(idx));
elseif ismember('DF',vars) && ismember('DFDen',vars)
    DF1=double(A.DF(idx)); DF2=double(A.DFDen(idx));
else
    error('No se reconocen los grados de libertad.');
end
p=double(A.pValue(idx));
end

function label=classify_eta(eta)
if ~isfinite(eta) || eta<0.01
    label="None";
elseif eta<0.06
    label="Small";
elseif eta<0.14
    label="Medium";
else
    label="Large";
end
end

function assert_variables(T,required,label)
missing=setdiff(required,T.Properties.VariableNames);
if ~isempty(missing)
    error('%s no contiene: %s',label,strjoin(missing,', '));
end
end
