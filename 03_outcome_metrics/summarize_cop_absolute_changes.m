% Cambios descriptivos y entrada de sensibilidad en unidades originales.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;
scriptPath = mfilename('fullpath');
assert(~isempty(scriptPath),'Ejecute el archivo .m guardado.');
finalRoot = slst_path('final');
inputFile = fullfile(finalRoot,'05_metricas_posturo','canonicas', ...
    'posturography_metrics_canonical_per_trial_complete.csv');
outputDir = fullfile(finalRoot,'Iteracion_1','02_resultados', ...
    'posturografia_deltaB1');
assert(isfile(inputFile),'No existe la fuente canonica: %s',inputFile);

metrics = { ...
    'area95_exc_cm2';'Dmaj_exc_cm';'Dmin_exc_cm'; ...
    'RMS_ML_COPx_cm';'RMS_AP_COPy_cm'; ...
    'range_ML_COPx_cm';'range_AP_COPy_cm'; ...
    'pathLength_cm';'meanVelocity_cm_s'; ...
    'netDisplacement_cm';'meanRadius_cm';'maxRadius_cm'};
units = ["cm2";"cm";"cm";"cm";"cm";"cm";"cm"; ...
    "cm";"cm/s";"cm";"cm";"cm"];

T = readtable(inputFile,'TextType','string');
required = [{'Subject','Group','Block','ExperimentalTrial', ...
    'AnalysisTrial','CoPStoredIndex','WindowSeconds'},metrics'];
assert(all(ismember(required,T.Properties.VariableNames)), ...
    'Faltan columnas canonicas requeridas.');
T.Subject = upper(strtrim(string(T.Subject)));
T.Group = lower(strtrim(string(T.Group)));
T.Block = upper(strtrim(string(T.Block)));
T.TrialKey = compose('%s_%s_T%02d',T.Subject,T.Block, ...
    double(T.ExperimentalTrial));
assert(height(T)==1209 && numel(unique(T.TrialKey))==1209, ...
    'Se esperaban 1209 trials canonicos unicos.');
assert(numel(unique(T.Subject))==27 && ...
    sum(T.Block=="B1")==402 && sum(T.Block=="B2")==403 && ...
    sum(T.Block=="B3")==404, ...
    'No coinciden los recuentos de participantes o bloques.');
assert(all(ismember(T.Group,["placebo","anestesia"])) && ...
    all(isfinite(T.WindowSeconds) & abs(T.WindowSeconds-3)<1e-6), ...
    'Grupo o duracion de ventana inesperados.');
for im=1:numel(metrics)
    assert(all(isfinite(double(T.(metrics{im})))), ...
        'Valores no finitos en %s.',metrics{im});
end

subjects = unique(T.Subject,'stable');
nSubjects = numel(subjects);
B1 = table(subjects,'VariableNames',{'Subject'});
B1.Group = strings(nSubjects,1);
B1.N_B1_trials = zeros(nSubjects,1);
for im=1:numel(metrics)
    B1.(['B1_' metrics{im}]) = nan(nSubjects,1);
end
for is=1:nSubjects
    idxSubject = T.Subject==subjects(is);
    idxB1 = idxSubject & T.Block=="B1";
    group = unique(T.Group(idxSubject));
    assert(numel(group)==1 && any(idxB1), ...
        'Grupo ambiguo o B1 ausente en %s.',subjects(is));
    B1.Group(is)=group;
    B1.N_B1_trials(is)=sum(idxB1);
    for im=1:numel(metrics)
        metric=metrics{im};
        values=double(T.(metric));
        B1{is,['B1_' metric]}=mean(values(idxB1));
    end
end
assert(sum(B1.N_B1_trials)==402 && ...
    sum(B1.Group=="placebo")==15 && ...
    sum(B1.Group=="anestesia")==12, ...
    'Referencias B1 incompletas.');

idCols = {'TrialKey','Subject','Group','Block','ExperimentalTrial', ...
    'AnalysisTrial','CoPStoredIndex','WindowSeconds'};
D = T(ismember(T.Block,["B2","B3"]),[idCols,metrics']);
D = sortrows(D,{'Subject','Block','ExperimentalTrial'});
assert(height(D)==807 && numel(unique(D.TrialKey))==807, ...
    'Se esperaban 807 trials B2/B3 unicos.');
[found,j] = ismember(D.Subject,B1.Subject);
assert(all(found) && all(D.Group==B1.Group(j)), ...
    'Hay trials sin B1 propio o con grupo discordante.');
D.N_B1_trials = B1.N_B1_trials(j);

QC = table(string(metrics),units,zeros(numel(metrics),1), ...
    zeros(numel(metrics),1), ...
    'VariableNames',{'Metric','Unit','MaxReconstructionError', ...
                     'MaxSubjectBlockIdentityError'});
for im=1:numel(metrics)
    metric=metrics{im};
    raw=double(D.(metric));
    reference=B1.(['B1_' metric])(j);
    delta=raw-reference;
    D.(['B1_' metric])=reference;
    D.(['DeltaB1_' metric])=delta;
    QC.MaxReconstructionError(im)=max(abs((delta+reference)-raw));
    assert(QC.MaxReconstructionError(im) < ...
        1e-10*max(1,max(abs(raw))), ...
        'No se reconstruye la metrica %s.',metric);
end

SB = unique(D(:,{'Subject','Group','Block'}),'rows','stable');
SB = sortrows(SB,{'Subject','Block'});
SB.NTrials=zeros(height(SB),1);
for im=1:numel(metrics)
    metric=metrics{im};
    SB.(['MeanRaw_' metric])=nan(height(SB),1);
    SB.(['B1_' metric])=nan(height(SB),1);
    SB.(['MeanDeltaB1_' metric])=nan(height(SB),1);
end
for k=1:height(SB)
    idx=D.Subject==SB.Subject(k) & D.Block==SB.Block(k);
    SB.NTrials(k)=sum(idx);
    assert(SB.NTrials(k)>0,'Falta bloque en %s.',SB.Subject(k));
    for im=1:numel(metrics)
        metric=metrics{im};
        rawValues=double(D.(metric));
        refValues=double(D.(['B1_' metric]));
        deltaValues=double(D.(['DeltaB1_' metric]));
        raw=rawValues(idx);
        ref=refValues(idx);
        delta=deltaValues(idx);
        SB{k,['MeanRaw_' metric]}=mean(raw);
        SB{k,['B1_' metric]}=ref(1);
        SB{k,['MeanDeltaB1_' metric]}=mean(delta);
        assert(max(abs(ref-ref(1)))<1e-12, ...
            'La referencia B1 varia dentro de %s.',SB.Subject(k));
        QC.MaxSubjectBlockIdentityError(im)=max( ...
            QC.MaxSubjectBlockIdentityError(im), ...
            abs(mean(delta)-(mean(raw)-ref(1))));
    end
end
assert(height(SB)==54 && sum(SB.NTrials)==807, ...
    'El resumen sujeto-bloque no conserva los 807 trials.');

rows=cell(numel(metrics)*4,8);
ir=0;
for im=1:numel(metrics)
    metric=metrics{im};
    for group=["placebo","anestesia"]
        for block=["B2","B3"]
            idx=SB.Group==group & SB.Block==block;
            d=SB.(['MeanDeltaB1_' metric])(idx);
            raw=SB.(['MeanRaw_' metric])(idx);
            baseline=SB.(['B1_' metric])(idx);
            ir=ir+1;
            rows(ir,:)={string(metric),units(im),group,block, ...
                sum(idx),mean(baseline),mean(raw),mean(d)};
        end
    end
end
GB=cell2table(rows,'VariableNames',{'Metric','Unit','Group', ...
    'Block','NSubjects','MeanB1','MeanRawBlock','MeanDeltaB1'});
GB.SDDeltaB1=nan(height(GB),1);
for k=1:height(GB)
    idx=SB.Group==GB.Group(k) & SB.Block==GB.Block(k);
    values=SB.(['MeanDeltaB1_' char(GB.Metric(k))])(idx);
    GB.SDDeltaB1(k)=std(values);
end

Dictionary=table(string(metrics),units, ...
    repmat("media aritmetica de trials B1 del participante", ...
        numel(metrics),1), ...
    repmat("trial B2/B3 - media B1 del participante", ...
        numel(metrics),1), ...
    'VariableNames',{'Metric','Unit','B1Reference','DeltaFormula'});

if ~isfolder(outputDir); mkdir(outputDir); end
perTrialFile=fullfile(outputDir, ...
    'IT1_posturo_deltaB1_per_trial_B2B3.csv');
referenceFile=fullfile(outputDir,'IT1_posturo_deltaB1_reference.csv');
subjectFile=fullfile(outputDir, ...
    'IT1_posturo_deltaB1_subject_block.csv');
groupFile=fullfile(outputDir, ...
    'IT1_posturo_deltaB1_group_block_descriptives.csv');
qcFile=fullfile(outputDir,'IT1_posturo_deltaB1_QC.csv');
writetable(D,perTrialFile);
writetable(B1,referenceFile);
writetable(SB,subjectFile);
writetable(GB,groupFile);
writetable(QC,qcFile);
writetable(Dictionary,fullfile(outputDir, ...
    'IT1_posturo_deltaB1_dictionary.csv'));
save(fullfile(outputDir,'IT1_posturo_deltaB1_tables.mat'), ...
    'D','B1','SB','GB','QC','Dictionary','-v7.3');

fprintf('\n=== ITERACION 1: DIFERENCIAS POSTUROGRAFICAS DESDE B1 ===\n');
fprintf('Fuente: %s\n',inputFile);
fprintf('B1: 402 trials | B2/B3: %d trials | participantes: %d\n', ...
    height(D),height(B1));
fprintf('Tabla por trial: %s\n',perTrialFile);
fprintf('Resumen sujeto-bloque: %s\n',subjectFile);
fprintf('Resumen grupo-bloque: %s\n',groupFile);
fprintf('Control: %s\n',qcFile);
fprintf('No se calcularon log ratios, porcentajes ni valores P.\n');
