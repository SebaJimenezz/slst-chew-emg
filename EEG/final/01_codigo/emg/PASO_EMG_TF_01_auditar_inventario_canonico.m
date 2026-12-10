% Cruce de la máscara canónica con la validez TF original.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

scriptPath = mfilename('fullpath');
if isempty(scriptPath)
    error('Ejecute este archivo guardado directamente desde MATLAB.');
end
codeDir = fileparts(scriptPath);
projectDir = slst_path('final');
eegRoot = slst_path('eeg');

tfFile = fullfile(eegRoot,'Files','EMG_bipolar', ...
    'tf_emg_pertrial_final.mat');
maskFile = fullfile(projectDir,'08_integracion', ...
    'analysis_trial_mask_3s.csv');
outputDir = fullfile(projectDir,'03_resultados','semg', ...
    'tiempo_frecuencia','auditoria');

if ~isfolder(outputDir), mkdir(outputDir); end
for f = {tfFile,maskFile}
    if ~isfile(f{1}), error('Falta el archivo:\n%s',f{1}); end
end

fprintf('\n=== PASO EMG TF 01: AUDITORIA E INVENTARIO CANONICO ===\n');
fprintf('TF: %s\n',tfFile);
fprintf('Mascara: %s\n',maskFile);
fprintf(['El archivo TF es grande. La carga puede tardar varios minutos ' ...
    'y requerir bastante memoria.\n\n']);

M = readtable(maskFile,'TextType','string');
requiredMask = {'MaskRow','TrialKey','Subject','Group','Block', ...
    'ExperimentalTrial','EMGTrial','AnalysisWindow_s', ...
    'IncludePosturography','IncludeAmplitudeTA','IncludeAmplitudeGM', ...
    'MappingConfidence'};
assert_variables(M,requiredMask,'mascara canonica');

M.Subject = upper(string(M.Subject));
M.Group = lower(string(M.Group));
M.Block = upper(string(M.Block));
M.TrialKey = string(M.TrialKey);
M.MappingConfidence = string(M.MappingConfidence);
M = sortrows(M,'MaskRow');

if height(M)~=1209
    error('Se esperaban 1.209 trials canonicos; hay %d.',height(M));
end
if numel(unique(M.TrialKey))~=1209 || numel(unique(M.MaskRow))~=1209
    error('TrialKey o MaskRow no son unicos en la mascara canonica.');
end
if numel(unique(M.Subject))~=27 || ...
        height(unique(M(:,{'Subject','Block'}),'rows'))~=81
    error('La mascara no conserva 27 sujetos y 81 sujeto x bloque.');
end
if any(M.ExperimentalTrial~=M.EMGTrial)
    error(['ExperimentalTrial y EMGTrial no coinciden. Revise la mascara ' ...
        'antes de auditar TF.']);
end

fprintf('Cargando tf_emg_pertrial_final.mat...\n');
S = load(tfFile,'tf_pertrial');
if ~isfield(S,'tf_pertrial')
    error('El archivo no contiene la variable tf_pertrial.');
end
tf_pertrial = S.tf_pertrial;
clear S;
fprintf('Archivo TF cargado.\n\n');

subjectsTF = sort(string(slst_tf_participant_keys(tf_pertrial, {'B1','B2','B3'})));
if numel(subjectsTF)~=27
    warning('Se esperaban 27 sujetos TF; se encontraron %d.', ...
        numel(subjectsTF));
end

blocks = ["B1","B2","B3"];
muscles = ["TA","GM"];

rows = cell(0,21);
comboRows = cell(0,11);
referenceTimes = [];
referenceFrex = [];

for s = 1:numel(subjectsTF)
    subj = subjectsTF(s);
    subjChar = char(subj);

    for ib = 1:numel(blocks)
        blk = blocks(ib);
        blkChar = char(blk);

        for im = 1:numel(muscles)
            musc = muscles(im);
            muscChar = char(musc);

            structurePresent = isfield(tf_pertrial,subjChar) && ...
                isfield(tf_pertrial.(subjChar),blkChar) && ...
                isfield(tf_pertrial.(subjChar).(blkChar),muscChar);

            if ~structurePresent
                comboRows(end+1,:) = {subj,blk,musc,false, ...
                    NaN,NaN,NaN,false,false,false, ...
                    "MissingStructure"}; %#ok<AGROW>
                continue;
            end

            dat = tf_pertrial.(subjChar).(blkChar).(muscChar);
            requiredDat = {'tf_trials','valid_trials','rejected','frex', ...
                'times','slst_rel','nTrials','nTrials_orig'};
            assert_struct_fields(dat,requiredDat, ...
                sprintf('%s-%s-%s',subj,blk,musc));

            validIdx = double(dat.valid_trials(:));
            rejectedIdx = double(dat.rejected(:));
            slstRel = double(dat.slst_rel(:));
            times = double(dat.times(:));
            frex = double(dat.frex(:));
            nValid = double(dat.nTrials);
            nOrig = double(dat.nTrials_orig);

            if nValid~=numel(validIdx) || nValid~=numel(slstRel) || ...
                    nValid~=size(dat.tf_trials,1)
                error(['Dimensiones inconsistentes en %s-%s-%s: nTrials, ' ...
                    'valid_trials, slst_rel o tf_trials.'],subj,blk,musc);
            end
            if numel(unique(validIdx))~=numel(validIdx) || ...
                    numel(unique(rejectedIdx))~=numel(rejectedIdx)
                error('Indices validos o rechazados duplicados en %s-%s-%s.', ...
                    subj,blk,musc);
            end
            if any(validIdx<1 | validIdx>nOrig | mod(validIdx,1)~=0) || ...
                    any(rejectedIdx<1 | rejectedIdx>nOrig | ...
                    mod(rejectedIdx,1)~=0)
                error('Indices fuera de rango en %s-%s-%s.',subj,blk,musc);
            end
            if ~isempty(intersect(validIdx,rejectedIdx))
                error('Un trial es valido y rechazado en %s-%s-%s.', ...
                    subj,blk,musc);
            end

            partitionComplete = isequal(sort([validIdx;rejectedIdx]), ...
                (1:nOrig)');
            timeAxesMatch = true;
            freqAxesMatch = true;
            if isempty(referenceTimes)
                referenceTimes = times;
                referenceFrex = frex;
            else
                timeAxesMatch = numel(times)==numel(referenceTimes) && ...
                    max(abs(times-referenceTimes))<1e-10;
                freqAxesMatch = numel(frex)==numel(referenceFrex) && ...
                    max(abs(frex-referenceFrex))<1e-10;
            end

            statusCombo = "OK";
            if ~partitionComplete, statusCombo = "IncompletePartition"; end
            if ~timeAxesMatch, statusCombo = statusCombo+"|DifferentTimeAxis"; end
            if ~freqAxesMatch, statusCombo = statusCombo+"|DifferentFreqAxis"; end

            comboRows(end+1,:) = {subj,blk,musc,true,nOrig,nValid, ...
                numel(rejectedIdx),partitionComplete,timeAxesMatch, ...
                freqAxesMatch,statusCombo}; %#ok<AGROW>

            minTime = min(times);
            maxTime = max(times);
            minFreq = min(frex);
            maxFreq = max(frex);

            for tr = 1:nOrig
                pos = find(validIdx==tr,1);
                isValid = ~isempty(pos);
                isRejected = ismember(tr,rejectedIdx);

                storedIndex = NaN;
                onset = NaN;
                status = "UnavailableUnknown";
                complete0_3 = false;
                complete02_32 = false;
                onsetPlausible = false;

                if isValid
                    storedIndex = pos;
                    onset = slstRel(pos);
                    status = "Valid";
                    complete0_3 = onset>=minTime-1e-10 && ...
                        onset+3<=maxTime+1e-10;
                    complete02_32 = onset+0.2>=minTime-1e-10 && ...
                        onset+3.2<=maxTime+1e-10;
                    onsetPlausible = onset>=0 && onset<=3;
                elseif isRejected
                    status = "RejectedZ";
                end

                joinKey = make_join_key(subj,blk,musc,tr);
                rows(end+1,:) = {subj,blk,musc,tr,storedIndex,status, ...
                    isValid,isRejected,onset,onsetPlausible,minTime,maxTime, ...
                    numel(times),minFreq,maxFreq,numel(frex),nOrig,nValid, ...
                    complete0_3,complete02_32,joinKey}; %#ok<AGROW>
            end
        end
    end
end

TFIndex = cell2table(rows,'VariableNames', ...
    {'Subject','Block','Muscle','ExperimentalTrial','TFStoredIndex', ...
    'TFStatus','TFValid','RejectedZ','SLSTRel_s','SLSTRelPlausible', ...
    'MinTime_s','MaxTime_s','NTimes','MinFreq_Hz','MaxFreq_Hz','NFreq', ...
    'NTrialsOriginal','NTrialsValid','Window0_3Complete', ...
    'Window0p2_3p2Complete','JoinKey'});
TFIndex.Subject = string(TFIndex.Subject);
TFIndex.Block = string(TFIndex.Block);
TFIndex.Muscle = string(TFIndex.Muscle);
TFIndex.TFStatus = string(TFIndex.TFStatus);
TFIndex.JoinKey = string(TFIndex.JoinKey);

TFCombinations = cell2table(comboRows,'VariableNames', ...
    {'Subject','Block','Muscle','StructurePresent','NTrialsOriginal', ...
    'NTrialsValid','NTrialsRejected','PartitionComplete','TimeAxesMatch', ...
    'FreqAxesMatch','Status'});
TFCombinations.Subject = string(TFCombinations.Subject);
TFCombinations.Block = string(TFCombinations.Block);
TFCombinations.Muscle = string(TFCombinations.Muscle);
TFCombinations.Status = string(TFCombinations.Status);

if height(TFIndex)~=2592
    warning('Se esperaban 2.592 filas originales (1.296 x 2); hay %d.', ...
        height(TFIndex));
end
if numel(unique(TFIndex.JoinKey))~=height(TFIndex)
    error('El indice TF reconstruido contiene JoinKey duplicados.');
end

baseVars = {'MaskRow','TrialKey','Subject','Group','Block', ...
    'ExperimentalTrial','EMGTrial','AnalysisWindow_s', ...
    'MappingConfidence'};
CanonicalLong = [M(:,baseVars);M(:,baseVars)];
CanonicalLong.Muscle = [repmat("TA",height(M),1); ...
    repmat("GM",height(M),1)];
CanonicalLong.JoinKey = strings(height(CanonicalLong),1);
for i = 1:height(CanonicalLong)
    CanonicalLong.JoinKey(i) = make_join_key( ...
        CanonicalLong.Subject(i),CanonicalLong.Block(i), ...
        CanonicalLong.Muscle(i),CanonicalLong.ExperimentalTrial(i));
end

[found,loc] = ismember(CanonicalLong.JoinKey,TFIndex.JoinKey);
nLong = height(CanonicalLong);
CanonicalLong.TFStoredIndex = nan(nLong,1);
CanonicalLong.TFStatus = repmat("MissingStructureOrTrial",nLong,1);
CanonicalLong.TFValid = false(nLong,1);
CanonicalLong.RejectedZ = false(nLong,1);
CanonicalLong.SLSTRel_s = nan(nLong,1);
CanonicalLong.SLSTRelPlausible = false(nLong,1);
CanonicalLong.MinTime_s = nan(nLong,1);
CanonicalLong.MaxTime_s = nan(nLong,1);
CanonicalLong.MinFreq_Hz = nan(nLong,1);
CanonicalLong.MaxFreq_Hz = nan(nLong,1);
CanonicalLong.NFreq = nan(nLong,1);
CanonicalLong.NTimes = nan(nLong,1);
CanonicalLong.Window0_3Complete = false(nLong,1);
CanonicalLong.Window0p2_3p2Complete = false(nLong,1);

idxFound = find(found);
idxTF = loc(found);
copyVars = {'TFStoredIndex','TFStatus','TFValid','RejectedZ', ...
    'SLSTRel_s','SLSTRelPlausible','MinTime_s','MaxTime_s', ...
    'MinFreq_Hz','MaxFreq_Hz','NFreq','NTimes','Window0_3Complete', ...
    'Window0p2_3p2Complete'};
for v = 1:numel(copyVars)
    name = copyVars{v};
    CanonicalLong.(name)(idxFound) = TFIndex.(name)(idxTF);
end

CanonicalLong = sortrows(CanonicalLong,{'MaskRow','Muscle'});
CanonicalNotTFValid = CanonicalLong(~CanonicalLong.TFValid,:);

isCanonicalTF = ismember(TFIndex.JoinKey,CanonicalLong.JoinKey);
TFValidNonCanonical = TFIndex(TFIndex.TFValid & ~isCanonicalTF,:);

TA = sortrows(CanonicalLong(CanonicalLong.Muscle=="TA",:),'MaskRow');
GM = sortrows(CanonicalLong(CanonicalLong.Muscle=="GM",:),'MaskRow');
if height(TA)~=1209 || height(GM)~=1209 || ...
        any(TA.TrialKey~=GM.TrialKey)
    error('No se pudo alinear TA y GM sobre los 1.209 TrialKey.');
end

Wide = sortrows(M(:,baseVars),'MaskRow');
Wide.TFStatus_TA = TA.TFStatus;
Wide.TFStatus_GM = GM.TFStatus;
Wide.TFValid_TA = TA.TFValid;
Wide.TFValid_GM = GM.TFValid;
Wide.TFValid_Both = TA.TFValid & GM.TFValid;
Wide.SLSTRel_TA_s = TA.SLSTRel_s;
Wide.SLSTRel_GM_s = GM.SLSTRel_s;
Wide.SLSTRelAgreementAbs_s = nan(height(Wide),1);
both = Wide.TFValid_Both;
Wide.SLSTRelAgreementAbs_s(both) = abs( ...
    Wide.SLSTRel_TA_s(both)-Wide.SLSTRel_GM_s(both));
Wide.SLSTRelMean_s = mean([Wide.SLSTRel_TA_s,Wide.SLSTRel_GM_s], ...
    2,'omitnan');
Wide.Window0_3_TA = TA.Window0_3Complete;
Wide.Window0_3_GM = GM.Window0_3Complete;
Wide.Window0_3_Both = TA.Window0_3Complete & GM.Window0_3Complete;
Wide.Window0p2_3p2_TA = TA.Window0p2_3p2Complete;
Wide.Window0p2_3p2_GM = GM.Window0p2_3p2Complete;
Wide.Window0p2_3p2_Both = TA.Window0p2_3p2Complete & ...
    GM.Window0p2_3p2Complete;

summaryRows = cell(0,16);
subjectsCanonical = unique(M.Subject,'stable');
for s = 1:numel(subjectsCanonical)
    subj = subjectsCanonical(s);
    for ib = 1:numel(blocks)
        blk = blocks(ib);
        for im = 1:numel(muscles)
            musc = muscles(im);
            idx = CanonicalLong.Subject==subj & ...
                CanonicalLong.Block==blk & CanonicalLong.Muscle==musc;
            C = CanonicalLong(idx,:);

            idxCombo = TFCombinations.Subject==subj & ...
                TFCombinations.Block==blk & TFCombinations.Muscle==musc;
            nOrig = NaN; nValidOriginal = NaN; nRejectedOriginal = NaN;
            if nnz(idxCombo)==1
                nOrig = TFCombinations.NTrialsOriginal(idxCombo);
                nValidOriginal = TFCombinations.NTrialsValid(idxCombo);
                nRejectedOriginal = TFCombinations.NTrialsRejected(idxCombo);
            end

            vOnset = C.SLSTRel_s(C.TFValid);
            onsetMedian = NaN; onsetMin = NaN; onsetMax = NaN;
            if ~isempty(vOnset)
                onsetMedian = median(vOnset,'omitnan');
                onsetMin = min(vOnset);
                onsetMax = max(vOnset);
            end

            nonCanonicalHere = sum(TFValidNonCanonical.Subject==subj & ...
                TFValidNonCanonical.Block==blk & ...
                TFValidNonCanonical.Muscle==musc);

            summaryRows(end+1,:) = {subj,blk,musc,height(C), ...
                sum(C.TFValid),sum(C.RejectedZ), ...
                sum(~C.TFValid & ~C.RejectedZ), ...
                sum(C.Window0_3Complete),sum(C.Window0p2_3p2Complete), ...
                onsetMedian,onsetMin,onsetMax,nOrig,nValidOriginal, ...
                nRejectedOriginal,nonCanonicalHere}; %#ok<AGROW>
        end
    end
end

SummarySubjectBlockMuscle = cell2table(summaryRows,'VariableNames', ...
    {'Subject','Block','Muscle','NCanonical','NCanonicalTFValid', ...
    'NCanonicalRejectedZ','NCanonicalMissingOther', ...
    'NCanonicalWindow0_3Complete','NCanonicalWindow0p2_3p2Complete', ...
    'MedianSLSTRel_s','MinimumSLSTRel_s','MaximumSLSTRel_s', ...
    'NOriginalTF','NOriginalTFValid','NOriginalTFRejected', ...
    'NTFValidNonCanonical'});
SummarySubjectBlockMuscle.Subject = string( ...
    SummarySubjectBlockMuscle.Subject);
SummarySubjectBlockMuscle.Block = string( ...
    SummarySubjectBlockMuscle.Block);
SummarySubjectBlockMuscle.Muscle = string( ...
    SummarySubjectBlockMuscle.Muscle);

onsetRows = cell(0,9);
for im = 1:numel(muscles)
    musc = muscles(im);
    idx = CanonicalLong.Muscle==musc & CanonicalLong.TFValid;
    v = CanonicalLong.SLSTRel_s(idx);
    q = prctile(v,[25 75]);
    onsetRows(end+1,:) = {musc,numel(v),mean(v,'omitnan'), ...
        std(v,'omitnan'),min(v),q(1),median(v,'omitnan'),q(2),max(v)}; %#ok<AGROW>
end
SLSTRelSummary = cell2table(onsetRows,'VariableNames', ...
    {'Muscle','N','Mean_s','SD_s','Minimum_s','P25_s','Median_s', ...
    'P75_s','Maximum_s'});
SLSTRelSummary.Muscle = string(SLSTRelSummary.Muscle);

fprintf('\n=== CONTROL PRINCIPAL ===\n');
fprintf('Trials canonicos: %d (esperado: 1209)\n',height(Wide));
fprintf('Filas canonicas trial x musculo: %d (esperado: 2418)\n', ...
    height(CanonicalLong));
fprintf('Sujetos: %d (esperado: 27)\n',numel(unique(Wide.Subject)));
fprintf('Combinaciones TF presentes: %d de 162\n', ...
    sum(TFCombinations.StructurePresent));
fprintf('TF valido TA: %d de 1209\n',sum(Wide.TFValid_TA));
fprintf('TF valido GM: %d de 1209\n',sum(Wide.TFValid_GM));
fprintf('TF valido en ambos: %d de 1209\n',sum(Wide.TFValid_Both));
fprintf('Ventana 0-3 completa TA: %d\n',sum(Wide.Window0_3_TA));
fprintf('Ventana 0-3 completa GM: %d\n',sum(Wide.Window0_3_GM));
fprintf('Ventana 0-3 completa en ambos: %d\n', ...
    sum(Wide.Window0_3_Both));
fprintf('Ventana 0.2-3.2 completa en ambos: %d\n', ...
    sum(Wide.Window0p2_3p2_Both));
fprintf('TF validos no canonicos TA+GM: %d\n',height(TFValidNonCanonical));

fprintf('\n=== MARCA -> SLST_ONSET ===\n');
disp(SLSTRelSummary);

if any(~TFCombinations.PartitionComplete & TFCombinations.StructurePresent)
    warning('Hay combinaciones donde valid_trials + rejected no cubren todos los trials.');
end
if any(~TFCombinations.TimeAxesMatch & TFCombinations.StructurePresent)
    warning('Hay combinaciones con ejes temporales diferentes.');
end
if any(~TFCombinations.FreqAxesMatch & TFCombinations.StructurePresent)
    warning('Hay combinaciones con ejes frecuenciales diferentes.');
end
if any(Wide.SLSTRelAgreementAbs_s(both)>1e-10)
    warning('TA y GM contienen SLSTRel diferentes para algunos trials comunes.');
end
if any(CanonicalLong.TFValid & ~CanonicalLong.SLSTRelPlausible)
    warning('Hay latencias SLSTRel fuera del rango descriptivo 0-3 s.');
end

longCSV = fullfile(outputDir, ...
    'TF_canonical_trial_inventory_long.csv');
wideCSV = fullfile(outputDir, ...
    'TF_canonical_trial_inventory_wide.csv');
summaryCSV = fullfile(outputDir, ...
    'TF_canonical_summary_subject_block_muscle.csv');
missingCSV = fullfile(outputDir, ...
    'TF_canonical_rejected_or_missing.csv');
nonCanonicalCSV = fullfile(outputDir, ...
    'TF_valid_noncanonical_trials.csv');
onsetCSV = fullfile(outputDir, ...
    'TF_SLSTRel_summary.csv');
comboCSV = fullfile(outputDir, ...
    'TF_source_combination_QC.csv');
outputMAT = fullfile(outputDir, ...
    'TF_canonical_audit_inventory.mat');

writetable(CanonicalLong,longCSV);
writetable(Wide,wideCSV);
writetable(SummarySubjectBlockMuscle,summaryCSV);
writetable(CanonicalNotTFValid,missingCSV);
writetable(TFValidNonCanonical,nonCanonicalCSV);
writetable(SLSTRelSummary,onsetCSV);
writetable(TFCombinations,comboCSV);

Metadata = struct();
Metadata.SourceTF = tfFile;
Metadata.CanonicalMask = maskFile;
Metadata.TFOriginalEpoch_s = [-3 7];
Metadata.TFBaselineMarkerRelative_s = [-1 -0.4];
Metadata.PrimaryWindowOnsetRelative_s = [0 3];
Metadata.SensitivityWindowOnsetRelative_s = [0.2 3.2];
Metadata.TrialIdentityRule = ...
    'ExperimentalTrial = dat.valid_trials(TFStoredIndex)';
Metadata.NoPowerExtracted = true;

save(outputMAT,'CanonicalLong','Wide','SummarySubjectBlockMuscle', ...
    'CanonicalNotTFValid','TFValidNonCanonical','SLSTRelSummary', ...
    'TFCombinations','Metadata','-v7.3');

clear tf_pertrial;

fprintf('\nPASO EMG TF 01 COMPLETADO.\n');
fprintf('Inventario ancho:\n  %s\n',wideCSV);
fprintf('Inventario largo:\n  %s\n',longCSV);
fprintf('Resumen sujeto x bloque x musculo:\n  %s\n',summaryCSV);
fprintf('Trials rechazados/no disponibles:\n  %s\n',missingCSV);
fprintf('QC de combinaciones fuente:\n  %s\n',comboCSV);

function assert_variables(T,required,label)
missing = setdiff(required,T.Properties.VariableNames);
if ~isempty(missing)
    error('%s no contiene: %s',label,strjoin(missing,', '));
end
end

function assert_struct_fields(S,required,label)
missing = required(~isfield(S,required));
if ~isempty(missing)
    error('%s no contiene: %s',label,strjoin(missing,', '));
end
end

function key = make_join_key(subject,block,muscle,trial)
key = string(subject)+"|"+string(block)+"|"+string(muscle)+ ...
    "|T"+compose('%02d',double(trial));
end
