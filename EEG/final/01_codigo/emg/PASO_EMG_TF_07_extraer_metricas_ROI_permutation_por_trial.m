% Extrae potencia por ensayo del ROI completo y de sus bandas para asociaciones.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

fprintf('\n=== PASO EMG TF 07: METRICAS ROI POR TRIAL CANONICO ===\n');

scriptPath = mfilename('fullpath');
if isempty(scriptPath)
    error('Ejecute este archivo guardado directamente desde MATLAB.');
end
codeDir = fileparts(scriptPath);
finalRoot = slst_path('final');
eegRoot = slst_path('eeg');

tfFile = fullfile(eegRoot,'Files','EMG_bipolar', ...
    'tf_emg_pertrial_final.mat');
inventoryFile = fullfile(finalRoot,'03_resultados','semg', ...
    'tiempo_frecuencia','auditoria', ...
    'TF_canonical_trial_inventory_long.csv');
permutationDir = fullfile(finalRoot,'03_resultados','semg', ...
    'tiempo_frecuencia','permutation_cluster_markerlocked', ...
    'historico_t18_mc5_np5000');
permutationFile = fullfile(permutationDir, ...
    'TF_cluster_permutation_canonical_t18_mc5_np5000.mat');

outputDir = fullfile(finalRoot,'03_resultados','semg', ...
    'tiempo_frecuencia','metricas_ROI_permutation_trial');
if ~isfolder(outputDir); mkdir(outputDir); end

trialCSV = fullfile(outputDir, ...
    'TF_TA_permutation_ROI_canonical_per_trial.csv');
bandCSV = fullfile(outputDir, ...
    'TF_TA_permutation_ROI_canonical_per_trial_band_long.csv');
summaryCSV = fullfile(outputDir, ...
    'TF_TA_permutation_ROI_canonical_subject_block_summary.csv');
outputMAT = fullfile(outputDir, ...
    'TF_TA_permutation_ROI_canonical_metrics.mat');
qcTXT = fullfile(outputDir, ...
    'TF_TA_permutation_ROI_canonical_extraction_QC.txt');

for inputFile = {tfFile,inventoryFile,permutationFile}
    assert(isfile(inputFile{1}),'Falta el archivo:\n%s',inputFile{1});
end

fprintf('TF por trial: %s\n',tfFile);
fprintf('Inventario: %s\n',inventoryFile);
fprintf('Permutation: %s\n',permutationFile);
fprintf(['El archivo TF es grande. La carga y extraccion pueden tardar ' ...
    'varios minutos.\n\n']);

I = readtable(inventoryFile,'TextType','string');
requiredInventory = {'MaskRow','TrialKey','Subject','Group','Block', ...
    'ExperimentalTrial','Muscle','TFStoredIndex','TFStatus','TFValid'};
assert(all(ismember(requiredInventory,I.Properties.VariableNames)), ...
    'El inventario no contiene todas las columnas requeridas.');

I.Subject = upper(string(I.Subject));
I.Group = lower(string(I.Group));
I.Block = upper(string(I.Block));
I.Muscle = upper(string(I.Muscle));
I.TrialKey = string(I.TrialKey);
I.TFStatus = string(I.TFStatus);
I.TFValid = logical(I.TFValid);

I = sortrows(I(I.Muscle=="TA",:),'MaskRow');
assert(height(I)==1209,'Se esperaban 1.209 trials canonicos TA; hay %d.', ...
    height(I));
assert(numel(unique(I.MaskRow))==1209 && ...
    numel(unique(I.TrialKey))==1209, ...
    'MaskRow o TrialKey no son unicos en el inventario TA.');
assert(sum(I.TFValid)==1171, ...
    'Se esperaban 1.171 trials TA validos; hay %d.',sum(I.TFValid));

P = load(permutationFile,'results','ClusterSummary','Parameters');
res = P.results.TA.between;
clusterSummary = P.ClusterSummary;
clusterSummary.Muscle = string(clusterSummary.Muscle);
clusterSummary.TestType = string(clusterSummary.TestType);
clusterSummary.GroupOrDirection = string(clusterSummary.GroupOrDirection);
clusterSummary.ClusterSign = string(clusterSummary.ClusterSign);

mainRows = clusterSummary(clusterSummary.Muscle=="TA" & ...
    clusterSummary.TestType=="between" & ...
    clusterSummary.GroupOrDirection=="anestesia-placebo" & ...
    clusterSummary.SignificantBilateralFWER,:);
assert(height(mainRows)==1, ...
    'Se esperaba un unico cluster bilateral FWER significativo en TA.');
mainRow = mainRows(1,:);
clusterNumber = double(mainRow.ClusterNumber);

if mainRow.ClusterSign=="positive"
    roiPixels = res.clustersPos{clusterNumber};
else
    roiPixels = res.clustersNeg{clusterNumber};
end
roiMask = false(size(res.tReal));
roiMask(roiPixels) = true;
assert(any(roiMask(:)),'La mascara exacta del ROI esta vacia.');

roiFrex = double(res.frex(:)');
roiTimes = double(res.times(:)');
roiTimeRange_ms = 1000*[min(roiTimes(any(roiMask,1))) ...
    max(roiTimes(any(roiMask,1)))];
roiFrequencyRange_Hz = [min(roiFrex(any(roiMask,2))) ...
    max(roiFrex(any(roiMask,2)))];

bandNames = ["20–40 Hz","40–80 Hz","80–120 Hz","120–200 Hz"];
bandLimits = [20 40;40 80;80 120;120 200];
nBands = size(bandLimits,1);
bandROIMasks = cell(nBands,1);
bandSharePct = nan(nBands,1);
for ib = 1:nBands
    if ib<nBands
        frequencyInBand = roiFrex>=bandLimits(ib,1) & ...
            roiFrex<bandLimits(ib,2);
    else
        frequencyInBand = roiFrex>=bandLimits(ib,1) & ...
            roiFrex<=bandLimits(ib,2);
    end
    bandROIMasks{ib} = roiMask & frequencyInBand(:);
    assert(any(bandROIMasks{ib}(:)), ...
        'La banda %s no contiene muestras del ROI.',bandNames(ib));
    bandSharePct(ib) = 100*sum(bandROIMasks{ib}(:))/sum(roiMask(:));
end
assert(abs(sum(bandSharePct)-100)<1e-8, ...
    'Las bandas no particionan completamente el ROI exacto.');

fprintf('Cargando tf_emg_pertrial_final.mat...\n');
S = load(tfFile,'tf_pertrial');
assert(isfield(S,'tf_pertrial'), ...
    'El archivo TF no contiene la variable tf_pertrial.');
tfPerTrial = S.tf_pertrial;
clear S;
fprintf('Archivo TF cargado.\n\n');

TFTrial = I(:,{'MaskRow','TrialKey','Subject','Group','Block', ...
    'ExperimentalTrial','TFStoredIndex','TFStatus','TFValid'});
nTrials = height(TFTrial);

TFTrial.ROI_Mean_dB = nan(nTrials,1);
TFTrial.ROI_Median_dB = nan(nTrials,1);
TFTrial.ROI_Max_dB = nan(nTrials,1);
TFTrial.ROI_P25_dB = nan(nTrials,1);
TFTrial.ROI_P75_dB = nan(nTrials,1);
TFTrial.ROI_PeakFrequency_Hz = nan(nTrials,1);
TFTrial.ROI_PeakTime_ms_fromInstruction = nan(nTrials,1);
TFTrial.NFiniteROISamples = zeros(nTrials,1);

nBandRows = nTrials*nBands;
bandRows = cell(nBandRows,17);
bandRow = 0;

subjects = unique(TFTrial.Subject,'stable');
blocks = ["B1","B2","B3"];

for isub = 1:numel(subjects)
    subject = subjects(isub);
    subjectChar = char(subject);
    fprintf('[%02d/%02d] %s\n',isub,numel(subjects),subject);

    for iblock = 1:numel(blocks)
        block = blocks(iblock);
        blockChar = char(block);
        rowsHere = find(TFTrial.Subject==subject & TFTrial.Block==block);
        if isempty(rowsHere); continue; end

        assert(isfield(tfPerTrial,subjectChar) && ...
            isfield(tfPerTrial.(subjectChar),blockChar) && ...
            isfield(tfPerTrial.(subjectChar).(blockChar),'TA'), ...
            'Falta la estructura TF %s-%s-TA.',subject,block);
        dat = tfPerTrial.(subjectChar).(blockChar).TA;

        requiredDat = {'tf_trials','valid_trials','frex','times'};
        assert(all(isfield(dat,requiredDat)), ...
            'Estructura incompleta en %s-%s-TA.',subject,block);
        frex = double(dat.frex(:)');
        times = double(dat.times(:)');
        frequencyMask = frex>=20 & frex<=200;
        timeMask = times>=0 & times<=4;
        searchFrex = frex(frequencyMask);
        searchTimes = times(timeMask);

        assert(numel(searchFrex)==numel(roiFrex) && ...
            max(abs(searchFrex-roiFrex))<1e-10, ...
            'Eje frecuencial incompatible en %s-%s-TA.',subject,block);
        assert(numel(searchTimes)==numel(roiTimes) && ...
            max(abs(searchTimes-roiTimes))<1e-10, ...
            'Eje temporal incompatible en %s-%s-TA.',subject,block);

        for tableRow = rowsHere(:)'
            isValid = TFTrial.TFValid(tableRow);
            trialSearch = [];

            if isValid
                storedIndex = double(TFTrial.TFStoredIndex(tableRow));
                assert(isfinite(storedIndex) && storedIndex>=1 && ...
                    storedIndex<=size(dat.tf_trials,1) && ...
                    mod(storedIndex,1)==0, ...
                    'TFStoredIndex invalido en %s %s trial %d.', ...
                    subject,block,TFTrial.ExperimentalTrial(tableRow));
                assert(double(dat.valid_trials(storedIndex))== ...
                    double(TFTrial.ExperimentalTrial(tableRow)), ...
                    'Identidad TF inconsistente en %s %s trial %d.', ...
                    subject,block,TFTrial.ExperimentalTrial(tableRow));

                trialSearch = squeeze(double(dat.tf_trials( ...
                    storedIndex,frequencyMask,timeMask)));
                assert(isequal(size(trialSearch),size(roiMask)), ...
                    'Dimensiones TF incompatibles en %s %s trial %d.', ...
                    subject,block,TFTrial.ExperimentalTrial(tableRow));

                [metricValues,peakValue,peakFrequency,peakTime] = ...
                    localROIMetrics(trialSearch,roiMask,roiFrex,roiTimes);
                TFTrial.ROI_Mean_dB(tableRow) = metricValues(1);
                TFTrial.ROI_Median_dB(tableRow) = metricValues(2);
                TFTrial.ROI_Max_dB(tableRow) = peakValue;
                TFTrial.ROI_P25_dB(tableRow) = metricValues(3);
                TFTrial.ROI_P75_dB(tableRow) = metricValues(4);
                TFTrial.ROI_PeakFrequency_Hz(tableRow) = peakFrequency;
                TFTrial.ROI_PeakTime_ms_fromInstruction(tableRow) = ...
                    peakTime*1000;
                TFTrial.NFiniteROISamples(tableRow) = metricValues(5);
            end

            for ib = 1:nBands
                bandRow = bandRow+1;
                bandMean = NaN;
                bandMedian = NaN;
                bandMax = NaN;
                bandP25 = NaN;
                bandP75 = NaN;
                nFinite = 0;
                if isValid
                    bandValues = trialSearch(bandROIMasks{ib});
                    bandValues = double(bandValues(isfinite(bandValues)));
                    assert(~isempty(bandValues), ...
                        'Banda ROI sin datos en %s %s trial %d.', ...
                        subject,block,TFTrial.ExperimentalTrial(tableRow));
                    quartiles = prctile(bandValues,[25 75]);
                    bandMean = mean(bandValues);
                    bandMedian = median(bandValues);
                    bandMax = max(bandValues);
                    bandP25 = quartiles(1);
                    bandP75 = quartiles(2);
                    nFinite = numel(bandValues);
                end

                bandRows(bandRow,:) = { ...
                    TFTrial.MaskRow(tableRow),TFTrial.TrialKey(tableRow), ...
                    subject,TFTrial.Group(tableRow),block, ...
                    TFTrial.ExperimentalTrial(tableRow), ...
                    TFTrial.TFStoredIndex(tableRow), ...
                    TFTrial.TFStatus(tableRow),isValid,bandNames(ib), ...
                    bandLimits(ib,1),bandLimits(ib,2),bandSharePct(ib), ...
                    bandMean,bandMedian,bandMax,nFinite};
            end
        end
    end
end

assert(bandRow==nBandRows, ...
    'Se esperaban %d filas por banda; se generaron %d.',nBandRows,bandRow);

TFBand = cell2table(bandRows,'VariableNames',{ ...
    'MaskRow','TrialKey','Subject','Group','Block','ExperimentalTrial', ...
    'TFStoredIndex','TFStatus','TFValid','Band','MinimumFrequency_Hz', ...
    'MaximumFrequency_Hz','PercentOfExactROI','ROI_BandMean_dB', ...
    'ROI_BandMedian_dB','ROI_BandMax_dB','NFiniteROISamples'});
TFBand.Subject = string(TFBand.Subject);
TFBand.Group = string(TFBand.Group);
TFBand.Block = string(TFBand.Block);
TFBand.TrialKey = string(TFBand.TrialKey);
TFBand.TFStatus = string(TFBand.TFStatus);
TFBand.Band = string(TFBand.Band);
TFBand.TFValid = logical(TFBand.TFValid);

combos = unique(TFTrial(:,{'Subject','Group','Block'}),'rows','stable');
nCombos = height(combos);
summaryRows = cell(nCombos,11);
for ic = 1:nCombos
    idx = TFTrial.Subject==combos.Subject(ic) & ...
        TFTrial.Block==combos.Block(ic);
    values = TFTrial.ROI_Mean_dB(idx & TFTrial.TFValid);
    values = values(isfinite(values));
    quartiles = prctile(values,[25 75]);
    summaryRows(ic,:) = {combos.Subject(ic),combos.Group(ic), ...
        combos.Block(ic),sum(idx),numel(values),mean(values),std(values), ...
        median(values),quartiles(1),quartiles(2), ...
        sum(idx & ~TFTrial.TFValid)};
end
TFSubjectBlock = cell2table(summaryRows,'VariableNames',{ ...
    'Subject','Group','Block','NCanonicalTrials','NValidTFTrials', ...
    'MeanROI_Mean_dB','SDROI_Mean_dB','MedianROI_Mean_dB', ...
    'P25ROI_Mean_dB','P75ROI_Mean_dB','NUnavailableTFTrials'});
TFSubjectBlock.Subject = string(TFSubjectBlock.Subject);
TFSubjectBlock.Group = string(TFSubjectBlock.Group);
TFSubjectBlock.Block = string(TFSubjectBlock.Block);

ROIMetadata = struct();
ROIMetadata.Muscle = "TA";
ROIMetadata.Alignment = "MarkerLocked";
ROIMetadata.Contrast = "(B3-B2)_anestesia-(B3-B2)_placebo";
ROIMetadata.InternalClusterNumber = clusterNumber;
ROIMetadata.ClusterSign = mainRow.ClusterSign;
ROIMetadata.pBilateralFWER = double(mainRow.pBilateralFWER);
ROIMetadata.TimeRange_ms = roiTimeRange_ms;
ROIMetadata.FrequencyRange_Hz = roiFrequencyRange_Hz;
ROIMetadata.NExactROISamples = sum(roiMask(:));
ROIMetadata.BandNames = bandNames;
ROIMetadata.BandLimits_Hz = bandLimits;
ROIMetadata.BandSharePct = bandSharePct;
ROIMetadata.PrimaryMetric = "ROI_Mean_dB";
ROIMetadata.SecondaryMetrics = ["ROI_Median_dB","ROI_Max_dB"];
ROIMetadata.ROISelectionNote = [ ...
    "Exact significant permutation mask; rectangular figure envelope " ...
    "was not used for extraction"];

assert(height(TFTrial)==1209,'La tabla principal perdio trials canonicos.');
assert(sum(TFTrial.TFValid)==1171,'Cambio el numero de trials TA validos.');
assert(sum(isfinite(TFTrial.ROI_Mean_dB))==1171, ...
    'No se obtuvieron 1.171 medias ROI validas.');
assert(all(isnan(TFTrial.ROI_Mean_dB(~TFTrial.TFValid))), ...
    'Un trial TF no valido contiene una metrica numerica.');
assert(height(TFBand)==4836, ...
    'La tabla por bandas no contiene 1.209 x 4 filas.');
assert(height(TFSubjectBlock)==81, ...
    'El resumen no contiene 81 sujeto x bloque.');

writetable(TFTrial,trialCSV);
writetable(TFBand,bandCSV);
writetable(TFSubjectBlock,summaryCSV);
save(outputMAT,'TFTrial','TFBand','TFSubjectBlock','ROIMetadata', ...
    'roiMask','roiFrex','roiTimes','-v7.3');

fid = fopen(qcTXT,'w');
assert(fid~=-1,'No se pudo crear el archivo QC.');
fprintf(fid,'PASO EMG TF 07 — CONTROL DE EXTRACCION\n');
fprintf(fid,'Trials canonicos TA: %d\n',height(TFTrial));
fprintf(fid,'Trials TF validos TA: %d\n',sum(TFTrial.TFValid));
fprintf(fid,'Trials TF no disponibles TA: %d\n',sum(~TFTrial.TFValid));
fprintf(fid,'Sujetos: %d\n',numel(unique(TFTrial.Subject)));
fprintf(fid,'Sujeto x bloque: %d\n',height(TFSubjectBlock));
fprintf(fid,'ROI exacto: %.0f-%.0f ms; %.0f-%.0f Hz\n', ...
    roiTimeRange_ms(1),roiTimeRange_ms(2), ...
    roiFrequencyRange_Hz(1),roiFrequencyRange_Hz(2));
fprintf(fid,'Muestras del ROI exacto: %d\n',sum(roiMask(:)));
fprintf(fid,'p bilateral FWER: %.6f\n',mainRow.pBilateralFWER);
fprintf(fid,'Metrica principal: media dB del ROI exacto\n');
fprintf(fid,'Rectangulo visual utilizado para extraccion: NO\n');
fclose(fid);

fprintf('\n=== CONTROL PRINCIPAL ===\n');
fprintf('Trials canonicos TA: %d (esperado: 1209)\n',height(TFTrial));
fprintf('TF validos TA: %d (esperado: 1171)\n',sum(TFTrial.TFValid));
fprintf('TF no disponibles TA: %d (esperado: 38)\n',sum(~TFTrial.TFValid));
fprintf('Sujetos: %d (esperado: 27)\n',numel(unique(TFTrial.Subject)));
fprintf('Sujeto x bloque: %d (esperado: 81)\n',height(TFSubjectBlock));
fprintf('Filas por banda: %d (esperado: 4836)\n',height(TFBand));
fprintf('ROI exacto: %.0f-%.0f ms | %.0f-%.0f Hz | %d muestras\n', ...
    roiTimeRange_ms(1),roiTimeRange_ms(2), ...
    roiFrequencyRange_Hz(1),roiFrequencyRange_Hz(2),sum(roiMask(:)));
fprintf('Metrica principal: ROI_Mean_dB\n');
fprintf('Metricas secundarias: ROI_Median_dB y ROI_Max_dB\n');

fprintf('\nPASO EMG TF 07 COMPLETADO.\n');
fprintf('Tabla principal por trial:\n  %s\n',trialCSV);
fprintf('Tabla larga por bandas:\n  %s\n',bandCSV);
fprintf('Resumen sujeto x bloque:\n  %s\n',summaryCSV);
fprintf('Archivo MATLAB:\n  %s\n',outputMAT);
fprintf('Control de calidad:\n  %s\n',qcTXT);

function [metrics,peakValue,peakFrequency,peakTime] = ...
        localROIMetrics(tfMap,mask,frex,times)
linearIndices = find(mask);
allValues = double(tfMap(linearIndices));
finite = isfinite(allValues);
values = allValues(finite);
validLinearIndices = linearIndices(finite);
assert(~isempty(values),'El ROI no contiene valores TF finitos.');

quartiles = prctile(values,[25 75]);
[peakValue,peakPosition] = max(values);
[frequencyIndex,timeIndex] = ind2sub(size(mask), ...
    validLinearIndices(peakPosition));

metrics = [mean(values),median(values),quartiles(1),quartiles(2), ...
    numel(values)];
peakFrequency = frex(frequencyIndex);
peakTime = times(timeIndex);
end
