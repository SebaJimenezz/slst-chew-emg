% Candidato de origen de derivaciones bipolares; comprobar cobertura y versión ejecutada.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;
eeglab;

basePath = slst_path('files');

cohort = slst_cohort('bipolar');
allSubjects = cellstr(cohort.Subject);

for s = 1:numel(allSubjects)
    subj = allSubjects{s};

    fprintf('\n========================================\n');
    fprintf(' Sujeto %s - EMG bipolar\n', subj);
    fprintf('========================================\n');

    folder_emg = fullfile(basePath, subj, 'EMG');

    if ~exist(folder_emg, 'dir')
        fprintf('⚠ No existe carpeta EMG para %s: %s\n', subj, folder_emg);
        continue;
    end

    f = dir(fullfile(folder_emg, '*emg_raw.set'));

    if isempty(f)
        fprintf('⚠ No se encontró archivo EMG .set para %s en %s\n', subj, folder_emg);
        continue;
    end

    inFile = fullfile(folder_emg, f(1).name);
    fprintf('→ Archivo fuente: %s\n', inFile);

    EEG = pop_loadset(inFile);

    if EEG.nbchan < 6
        fprintf('⚠ %s tiene solo %d canales (esperaba ≥6). Saltando.\n', subj, EEG.nbchan);
        continue;
    end

    EEG.data = double(EEG.data);

    esEspecial = cohort.AlternateChannels(s);

    if ~esEspecial
        RF_bip = EEG.data(1,:) - EEG.data(2,:);
        TA_bip = EEG.data(3,:) - EEG.data(4,:);
        GM_bip = EEG.data(5,:) - EEG.data(6,:);
        fprintf('  Configuración estándar usada (1-2 RF, 3-4 TA, 5-6 GM).\n');
    else
        RF_bip = EEG.data(1,:) - EEG.data(4,:);  % RF1 - RF2
        TA_bip = EEG.data(2,:) - EEG.data(3,:);  % TA1 - TA2
        GM_bip = EEG.data(5,:) - EEG.data(6,:);  % GM1 - GM2
        fprintf('  Configuración ESPECIAL usada para %s (1-4 RF, 2-3 TA, 5-6 GM).\n', subj);
    end

    EEG_bip = EEG;  % copia para mantener eventos, tiempos, etc.

    EEG_bip.data   = [RF_bip; TA_bip; GM_bip];
    EEG_bip.nbchan = 3;

    if numel(EEG.chanlocs) >= 3
        EEG_bip.chanlocs = EEG.chanlocs(1:3);  % mantiene estructura
    else
        EEG_bip.chanlocs = struct('labels', {}, 'type', {});
        EEG_bip.chanlocs(1).labels = 'RF';
        EEG_bip.chanlocs(2).labels = 'TA';
        EEG_bip.chanlocs(3).labels = 'GM';
    end

    EEG_bip.chanlocs(1).labels = 'RF';
    EEG_bip.chanlocs(2).labels = 'TA';
    EEG_bip.chanlocs(3).labels = 'GM';

    for ch = 1:3
        if ~isfield(EEG_bip.chanlocs(ch), 'type') || isempty(EEG_bip.chanlocs(ch).type)
            EEG_bip.chanlocs(ch).type = 'EMG';
        else
            EEG_bip.chanlocs(ch).type = 'EMG';
        end
    end

    EEG_bip = eeg_checkset(EEG_bip);

    folder_out = fullfile(folder_emg, 'EMG_bipolar');
    if ~exist(folder_out, 'dir')
        mkdir(folder_out);
    end

    [~, baseName, ~] = fileparts(inFile);
    outFileName = [baseName '_bipolar.set'];

    pop_saveset(EEG_bip, 'filename', outFileName, 'filepath', folder_out);
    fprintf('  ✔ Guardado bipolar: %s\n', fullfile(folder_out, outFileName));
end

fprintf('\n✅ Proceso de creación de EMG bipolares completado.\n');
