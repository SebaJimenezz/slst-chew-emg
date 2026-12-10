% Mapas por participante/bloque/músculo, promedio lineal y referencia preinstrucción.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

fprintf('\n=== PASO EMG TF 02: MAPAS MARKER-LOCKED CANONICOS ===\n');

eegRoot = slst_path('eeg');
finalRoot = fullfile(eegRoot, 'final');

inventoryFile = fullfile(finalRoot, '03_resultados', 'semg', ...
    'tiempo_frecuencia', 'auditoria', ...
    'TF_canonical_trial_inventory_long.csv');
sourceQCFile = fullfile(finalRoot, '03_resultados', 'semg', ...
    'tiempo_frecuencia', 'auditoria', ...
    'TF_source_combination_QC.csv');

eeglabDir = fullfile(eegRoot, 'Files', 'EMG_bipolar', 'eeglab2026.0.0');
setRoot = fullfile(eegRoot, 'Files');

outDir = fullfile(finalRoot, '03_resultados', 'semg', ...
    'tiempo_frecuencia', 'mapas_markerlocked_canonicos');
if ~exist(outDir, 'dir'); mkdir(outDir); end

outMat = fullfile(outDir, 'tf_emg_final_morlet_canonical_markerlocked.mat');
outQC  = fullfile(outDir, 'TF_canonical_markerlocked_map_QC.csv');
outMeta = fullfile(outDir, 'TF_canonical_markerlocked_metadata.txt');

assert(exist(inventoryFile, 'file') == 2, ...
    'No se encontro el inventario TF: %s', inventoryFile);
assert(exist(sourceQCFile, 'file') == 2, ...
    'No se encontro el control de combinaciones TF: %s', sourceQCFile);

if exist('pop_loadset', 'file') ~= 2
    assert(exist(eeglabDir, 'dir') == 7, ...
        'No se encontro EEGLAB en: %s', eeglabDir);
    addpath(eeglabDir);
    eeglab('nogui');
end
assert(exist('pop_loadset', 'file') == 2, ...
    'EEGLAB no quedo disponible (falta pop_loadset).');

srate = 1024;
epochRange_s = [-3 7];
baselineRange_s = [-1.0 -0.4];
saveRange_s = [-1.5 4.0];

frex = 20:1:200;
nCycles = 6;
waveletTime = -1:1/srate:1;
nWave = numel(waveletTime);
halfWave = floor(nWave/2);

blocks = {'B1','B2','B3'};
muscles = {'TA','GM'};
marks = [10 11 12];

I = readtable(inventoryFile, 'TextType', 'string');
required = ["Subject","Group","Block","Muscle","ExperimentalTrial", ...
    "TFValid","SLSTRel_s"];
assert(all(ismember(required, string(I.Properties.VariableNames))), ...
    'El inventario no contiene todas las columnas requeridas.');

Q = readtable(sourceQCFile, 'TextType', 'string');
requiredQC = ["Subject","Block","Muscle","NTrialsOriginal"];
assert(all(ismember(requiredQC, string(Q.Properties.VariableNames))), ...
    'El control de combinaciones no contiene las columnas requeridas.');
Q.Subject = string(Q.Subject);
Q.Block = string(Q.Block);
Q.Muscle = string(Q.Muscle);

I.Subject = string(I.Subject);
I.Group = string(I.Group);
I.Block = string(I.Block);
I.Muscle = string(I.Muscle);

subjects = cellstr(unique(I.Subject, 'stable'));
assert(numel(subjects) == 27, ...
    'Se esperaban 27 sujetos en el inventario canonico, se encontraron %d.', ...
    numel(subjects));

if ~islogical(I.TFValid)
    I.TFValid = logical(I.TFValid);
end

Ivalid = I(I.TFValid, :);
assert(height(Ivalid) == 2346, ...
    'Se esperaban 2346 filas TF validas (1171 TA + 1175 GM), se encontraron %d.', ...
    height(Ivalid));

nEpochSamples = round(diff(epochRange_s) * srate) + 1;
timesFull = linspace(epochRange_s(1), epochRange_s(2), nEpochSamples);
idxBase = timesFull >= baselineRange_s(1) & timesFull <= baselineRange_s(2);
idxSave = timesFull >= saveRange_s(1) & timesFull <= saveRange_s(2);
timesSaved = timesFull(idxSave);

assert(any(idxBase) && any(idxSave), 'No se pudieron definir baseline/ventana guardada.');

tf_emg_final = struct();
qcRows = cell(numel(subjects) * numel(blocks) * numel(muscles), 14);
iqc = 0;

for isub = 1:numel(subjects)
    subj = subjects{isub};
    fprintf('\n[%02d/%02d] %s\n', isub, numel(subjects), subj);

    for ib = 1:numel(blocks)
        blk = blocks{ib};
        mark = marks(ib);

        setFile = fullfile(setRoot, subj, 'EMG', 'EMG_bipolar', ...
            'Epoched_extended', blk, sprintf('%s_%s_block.set', subj, blk));
        assert(exist(setFile, 'file') == 2, 'No se encontro: %s', setFile);

        EEG = pop_loadset('filename', setFile);
        assert(abs(double(EEG.srate) - srate) < 1e-8, ...
            '%s-%s: frecuencia de muestreo inesperada.', subj, blk);

        labels = string({EEG.chanlocs.labels});
        idxMuscle = zeros(1, numel(muscles));
        for im = 1:numel(muscles)
            thisChannel = find(strcmpi(labels, muscles{im}), 1);
            assert(~isempty(thisChannel), ...
                '%s-%s: no se encontro el canal %s.', subj, blk, muscles{im});
            idxMuscle(im) = thisChannel;
        end

        eventLatency = [EEG.event.latency];
        eventRawTypes = {EEG.event.type};
        eventTypeStrings = string(eventRawTypes);
        eventTypes = nan(1, numel(EEG.event));
        for ie = 1:numel(EEG.event)
            value = eventRawTypes{ie};
            if isnumeric(value)
                eventTypes(ie) = double(value);
            else
                token = regexp(char(value), '\d+', 'match', 'once');
                if ~isempty(token)
                    eventTypes(ie) = str2double(token);
                end
            end
        end
        idxCondition = find(eventTypes == mark);
        idxOnset = find(contains(eventTypeStrings, 'SLST_onset', ...
            'IgnoreCase', true));

        epochStart = [];
        epochStop = [];
        slstRel = [];
        for ik = 1:numel(idxCondition)
            evIdx = idxCondition(ik);
            latencyMark = double(eventLatency(evIdx));
            ini = round(latencyMark + epochRange_s(1) * srate);
            fin = round(latencyMark + epochRange_s(2) * srate);

            if ini < 1 || fin > EEG.pnts
                continue;
            end

            laterOnsets = idxOnset(eventLatency(idxOnset) > latencyMark);
            if isempty(laterOnsets)
                continue;
            end

            epochStart(end+1) = ini; %#ok<SAGROW>
            epochStop(end+1) = fin; %#ok<SAGROW>
            slstRel(end+1) = ...
                (double(eventLatency(laterOnsets(1))) - latencyMark) / srate; %#ok<SAGROW>
        end

        nEpochs = numel(epochStart);
        expectedOriginal = unique(Q.NTrialsOriginal(Q.Subject == subj & Q.Block == blk));
        expectedOriginal = expectedOriginal(~isnan(expectedOriginal));
        assert(numel(expectedOriginal) == 1 && nEpochs == expectedOriginal, ...
            '%s-%s: epochs reconstruidos=%d, inventario original=%s.', ...
            subj, blk, nEpochs, mat2str(expectedOriginal));

        epochs = zeros(numel(muscles), nEpochSamples, nEpochs, 'double');
        for it = 1:nEpochs
            segment = double(EEG.data(idxMuscle, epochStart(it):epochStop(it)));
            assert(size(segment, 2) == nEpochSamples, ...
                '%s-%s trial %d: longitud de epoca inesperada.', subj, blk, it);
            epochs(:,:,it) = segment;
        end
        clear EEG segment;

        for im = 1:numel(muscles)
            musc = muscles{im};
            C = Ivalid(Ivalid.Subject == subj & Ivalid.Block == blk & ...
                Ivalid.Muscle == musc, :);
            C = sortrows(C, 'ExperimentalTrial');

            selectedTrials = double(C.ExperimentalTrial(:));
            assert(~isempty(selectedTrials), '%s-%s-%s: sin trials TF validos.', subj, blk, musc);
            assert(all(selectedTrials >= 1 & selectedTrials <= nEpochs), ...
                '%s-%s-%s: indices de trial fuera de rango.', subj, blk, musc);

            onsetDifference = abs(slstRel(selectedTrials)' - double(C.SLSTRel_s));
            maxOnsetDifference = max(onsetDifference, [], 'omitnan');
            assert(isempty(maxOnsetDifference) || maxOnsetDifference < 2/srate, ...
                '%s-%s-%s: el orden de trials no coincide con la auditoria TF.', ...
                subj, blk, musc);

            nSelected = numel(selectedTrials);
            nData = nEpochSamples;
            nConv = nWave + nData - 1;

            X = reshape(epochs(im,:,selectedTrials), nData, nSelected)';
            dataX = fft(X, nConv, 2);
            meanLinearPower = zeros(numel(frex), nData, 'double');

            fprintf('  %s-%s: %s, %d trials', subj, blk, musc, nSelected);
            for fi = 1:numel(frex)
                s = nCycles / (2*pi*frex(fi));
                wavelet = exp(2*1i*pi*frex(fi).*waveletTime) .* ...
                    exp(-(waveletTime.^2) ./ (2*s^2));
                waveletX = fft(wavelet, nConv);
                waveletX = waveletX ./ max(abs(waveletX));

                convResult = ifft(bsxfun(@times, dataX, waveletX), [], 2);
                convResult = convResult(:, halfWave+1:halfWave+nData);
                meanLinearPower(fi,:) = mean(abs(convResult).^2, 1);

                if mod(fi, 60) == 0
                    fprintf('.');
                end
            end
            fprintf(' listo.\n');

            baselinePower = median(meanLinearPower(:,idxBase), 2);
            assert(all(isfinite(baselinePower) & baselinePower > 0), ...
                '%s-%s-%s: baseline TF invalido.', subj, blk, musc);

            tfDBFull = 10 .* log10(meanLinearPower ./ baselinePower);
            tfDBSaved = single(tfDBFull(:,idxSave));

            S = struct();
            S.tf_dB = tfDBSaved;
            S.frex = frex;
            S.times = timesSaved;
            S.time_reference = 'experimental marker (t=0)';
            S.baseline = baselineRange_s;
            S.computation_epoch = epochRange_s;
            S.saved_window = saveRange_s;
            S.nCycles = nCycles;
            S.srate = srate;
            S.nTrials = nSelected;
            S.nTrials_orig = nEpochs;
            S.canonical_valid_trials = selectedTrials';
            S.slst_rel_times = slstRel(selectedTrials);
            S.slst_rel_mean = mean(slstRel(selectedTrials), 'omitnan');
            S.slst_rel_median = median(slstRel(selectedTrials), 'omitnan');
            S.slst_rel_p25 = localPercentile(slstRel(selectedTrials), 25);
            S.slst_rel_p75 = localPercentile(slstRel(selectedTrials), 75);
            S.group = char(C.Group(1));
            S.aggregation = 'mean linear power across trials, then dB';
            S.rejection = 'canonical mask intersected with historical TFValid';

            tf_emg_final.(subj).(blk).(musc) = S;

            iqc = iqc + 1;
            qcRows(iqc,:) = {string(subj), string(C.Group(1)), string(blk), ...
                string(musc), mark, nEpochs, nSelected, min(selectedTrials), ...
                max(selectedTrials), S.slst_rel_mean, S.slst_rel_median, ...
                S.slst_rel_p25, S.slst_rel_p75, maxOnsetDifference};

            clear X dataX meanLinearPower tfDBFull tfDBSaved convResult;
        end
        clear epochs;
    end
end

qcRows = qcRows(1:iqc,:);
QC = cell2table(qcRows, 'VariableNames', { ...
    'Subject','Group','Block','Muscle','MarkerCode','NTrialsOriginal', ...
    'NTrialsCanonicalTFValid','MinimumExperimentalTrial', ...
    'MaximumExperimentalTrial','SLSTRelMean_s','SLSTRelMedian_s', ...
    'SLSTRelP25_s','SLSTRelP75_s','MaximumOnsetAuditDifference_s'});
QC.Subject = string(QC.Subject);
QC.Group = string(QC.Group);
QC.Block = string(QC.Block);
QC.Muscle = string(QC.Muscle);

assert(height(QC) == 162, 'Se esperaban 162 mapas, se crearon %d.', height(QC));
assert(sum(QC.NTrialsCanonicalTFValid(QC.Muscle == "TA")) == 1171, ...
    'El total de trials TA no coincide con la auditoria.');
assert(sum(QC.NTrialsCanonicalTFValid(QC.Muscle == "GM")) == 1175, ...
    'El total de trials GM no coincide con la auditoria.');

Metadata = struct();
Metadata.created = char(datetime('now'));
Metadata.source = 'EEGLAB .set preprocessed epochs';
Metadata.inventory = inventoryFile;
Metadata.source_combination_QC = sourceQCFile;
Metadata.reference = 'experimental marker';
Metadata.marker_codes = struct('B1',10,'B2',11,'B3',12);
Metadata.computation_epoch_s = epochRange_s;
Metadata.saved_window_s = saveRange_s;
Metadata.baseline_s = baselineRange_s;
Metadata.frequencies_Hz = frex;
Metadata.nCycles = nCycles;
Metadata.aggregation = 'mean linear power across canonical TF-valid trials, then baseline dB';
Metadata.permutation_or_ROI_performed = false;

fprintf('\nGuardando archivo MAT (puede tardar varios minutos)...\n');
save(outMat, 'tf_emg_final', 'Metadata', 'QC', '-v7.3');
writetable(QC, outQC);

fid = fopen(outMeta, 'w');
assert(fid ~= -1, 'No se pudo crear el archivo de metadatos.');
fprintf(fid, 'PASO EMG TF 02 — MAPAS MARKER-LOCKED CANONICOS\n');
fprintf(fid, 'Referencia temporal: marca experimental (t=0)\n');
fprintf(fid, 'Marcas: B1=10, B2=11, B3=12\n');
fprintf(fid, 'Epoca usada en la convolucion: [-3 7] s\n');
fprintf(fid, 'Ventana almacenada: [-1.5 4.0] s\n');
fprintf(fid, 'Baseline: mediana [-1.0 -0.4] s\n');
fprintf(fid, 'Morlet: 20:1:200 Hz, 6 ciclos\n');
fprintf(fid, 'Agregacion: promedio de potencia lineal entre trials y luego dB\n');
fprintf(fid, 'Trials: mascara canonica intersectada con TFValid historico\n');
fprintf(fid, 'Permutation test ejecutado: NO\n');
fclose(fid);

fprintf('\n=== CONTROL PRINCIPAL ===\n');
fprintf('Mapas sujeto x bloque x musculo: %d (esperado: 162)\n', height(QC));
fprintf('Trials TA incluidos: %d (esperado: 1171)\n', ...
    sum(QC.NTrialsCanonicalTFValid(QC.Muscle == "TA")));
fprintf('Trials GM incluidos: %d (esperado: 1175)\n', ...
    sum(QC.NTrialsCanonicalTFValid(QC.Muscle == "GM")));
fprintf('Referencia: marca experimental; SLST_onset solo descriptivo.\n');
fprintf('No se aplicaron clusters, ROI ni permutation test.\n');

fprintf('\nPASO EMG TF 02 COMPLETADO.\n');
fprintf('Mapas canonicos:\n  %s\n', outMat);
fprintf('Control de calidad:\n  %s\n', outQC);
fprintf('Metadatos:\n  %s\n', outMeta);

function value = localPercentile(x, pct)
x = sort(x(isfinite(x)));
if isempty(x)
    value = NaN;
    return;
end
position = 1 + (numel(x)-1) * pct/100;
lo = floor(position);
hi = ceil(position);
if lo == hi
    value = x(lo);
else
    value = x(lo) + (position-lo) * (x(hi)-x(lo));
end
end
