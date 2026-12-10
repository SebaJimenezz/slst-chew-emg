% Candidato de detección SLST_onset y respaldo para cotejar parámetros.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

baseDir = slst_path('files');

cohort = slst_cohort('onset');
subjects = cellstr(cohort.Subject);

fprintf('Procesando %d sujetos...\n', numel(subjects));

win_rms_ms = 50;     % RMS window
search_delay_s = 0.5;
search_win_s   = 3.0;

baseline_offset_ini_s = 1.5;
baseline_offset_end_s = 0.5;

k_thresh_TA = 4.5;
k_thresh_GM = 4.5;

min_above_ms      = 150;
condTargets = {'condition 10','condition 11','condition 12','10','11','12'};

for sIdx = 1:numel(subjects)
    subj = subjects{sIdx};
    fprintf('\n==============================\n');
    fprintf('>> Sujeto: %s (%d/%d)\n', subj, sIdx, numel(subjects));

    subjDir = fullfile(baseDir, subj, 'EMG', 'EMG_bipolar');
    inSetName  = sprintf('%s_emg_clean.set', subj);
    outSetName = sprintf('%s_emg_clean_onset.set', subj);

    if ~exist(fullfile(subjDir, inSetName), 'file')
        fprintf('   [SKIP] No existe el archivo %s\n', inSetName);
        continue;
    end

    EEG = pop_loadset('filename', inSetName, 'filepath', subjDir);
    fs  = EEG.srate;
    nSamples = size(EEG.data, 2);

    fprintf('   fs=%.0f Hz | canales=%d | muestras=%d | eventos=%d\n', ...
        fs, EEG.nbchan, EEG.pnts, numel(EEG.event));

    EEG_onset = EEG;   % copia segura

    labels = {EEG.chanlocs.labels};
    idxTA  = find(strcmpi(labels, 'TA'));
    idxGM  = find(strcmpi(labels, 'GM'));

    if isempty(idxTA)
        fprintf('   ERROR: No se encontró canal TA. Se omite sujeto.\n');
        continue;
    end
    if isempty(idxGM)
        fprintf('   AVISO: No se encontró GM. Se usará TA solo.\n');
    end

    xTA = double(EEG.data(idxTA, :));
    xGM = [];
    if ~isempty(idxGM)
        xGM = double(EEG.data(idxGM, :));
    end

    win_rms = round(win_rms_ms/1000 * fs);
    envTA = sqrt(movmean(xTA.^2, win_rms));
    if ~isempty(xGM)
        envGM = sqrt(movmean(xGM.^2, win_rms));
    end

    onset_events = struct('orig_type',{},'orig_latency',{},'onset_latency',{},'onset_time',{});

    fprintf('   Buscando SLST_onset...\n');

    for ev = 1:numel(EEG.event)
        evType = EEG.event(ev).type;
        if isnumeric(evType)
            evTypeStr = strtrim(num2str(evType));
        else
            evTypeStr = strtrim(evType);
        end

        if ~ismember(evTypeStr, condTargets)
            continue;
        end

        evLat   = round(EEG.event(ev).latency);
        t_event = evLat / fs;

        base_ini = max(evLat - round(baseline_offset_ini_s * fs), 1);
        base_end = max(min(evLat - round(baseline_offset_end_s * fs), nSamples), base_ini+10);

        baseTA = envTA(base_ini:base_end);
        muTA = mean(baseTA);  sdTA = std(baseTA);
        TH_TA = muTA + k_thresh_TA * sdTA;

        TH_GM = NaN;
        if ~isempty(xGM)
            baseGM = envGM(base_ini:base_end);
            muGM = mean(baseGM);  sdGM = std(baseGM);
            TH_GM = muGM + k_thresh_GM * sdGM;
        end

        search_ini = evLat + round(search_delay_s * fs);
        search_end = min(evLat + round(search_win_s * fs), nSamples);

        segTA = envTA(search_ini:search_end);
        segGM = [];
        if ~isempty(xGM)
            segGM = envGM(search_ini:search_end);
        end

        onset_sample = [];

        if ~isempty(segGM)
            aboveTA = segTA > TH_TA;
            aboveGM = segGM > TH_GM;
            aboveBoth = aboveTA & aboveGM;

            above_ext = [false, aboveBoth, false];
            d_above = diff(above_ext);
            run_starts = find(d_above == 1);
            run_ends   = find(d_above == -1) - 1;

            for r = 1:numel(run_starts)
                len_run = run_ends(r) - run_starts(r) + 1;
                if len_run >= round(min_above_ms/1000*fs)
                    onset_local = run_starts(r);
                    onset_sample = search_ini + onset_local - 1;
                    break;
                end
            end
        end

        if isempty(onset_sample)
            aboveTA = segTA > TH_TA;
            above_ext = [false, aboveTA, false];
            d_above = diff(above_ext);
            run_starts = find(d_above == 1);
            run_ends   = find(d_above == -1) - 1;

            for r = 1:numel(run_starts)
                len_run = run_ends(r) - run_starts(r) + 1;
                if len_run >= round(min_above_ms/1000*fs)
                    onset_local = run_starts(r);
                    onset_sample = search_ini + onset_local - 1;
                    break;
                end
            end

            if isempty(onset_sample)
                onset_sample = min(evLat + round(0.9*fs), nSamples);
            end
        end

        onset_time = onset_sample / fs;

        onset_events(end+1).orig_type   = evTypeStr;
        onset_events(end).orig_latency  = evLat;
        onset_events(end).onset_latency = onset_sample;
        onset_events(end).onset_time    = onset_time;
    end

    fprintf('   -> %d onsets detectados.\n', numel(onset_events));

    for k = 1:numel(onset_events)
        newEv = EEG_onset.event(1);
        newEv.type    = 'SLST_onset';
        newEv.latency = onset_events(k).onset_latency;

        if isfield(newEv, 'duration'), newEv.duration = 0; end
        if isfield(newEv, 'urevent')
            newEv.urevent = length(EEG_onset.event) + 1;
        end

        EEG_onset.event(end+1) = newEv;
    end

    [~,ord] = sort([EEG_onset.event.latency]);
    EEG_onset.event = EEG_onset.event(ord);
    EEG_onset = eeg_checkset(EEG_onset, 'eventconsistency');

    EEG_onset.setname = sprintf('%s_emg_clean_onset', subj);
    pop_saveset(EEG_onset, 'filename', outSetName, 'filepath', subjDir);

    fprintf('   Archivo guardado: %s\n', outSetName);

end

fprintf('\n=========================\n');
fprintf('Finalizado para todos los sujetos.\n');
fprintf('=========================\n');
