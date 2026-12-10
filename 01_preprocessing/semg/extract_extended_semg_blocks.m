% Candidato productor de los bloques .set extendidos.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

baseDir = slst_path('files');

cohort = slst_cohort('epochs');
subjects = cellstr(cohort.Subject);

baseline_sec = 3;          % segundos antes del primer condition del bloque
MAX_TRIALS  = 16;         % máximo de trials por bloque

start_codes = [10 11 12]; % B1, B2, B3 (sube pierna)
end_codes   = [20 21 22]; % B1, B2, B3 (baja pierna)

for s = 1:numel(subjects)
    subj = subjects{s};
    fprintf('\n===============================================\n');
    fprintf('Procesando sujeto %s (%d/%d)\n', subj, s, numel(subjects));
    fprintf('===============================================\n');
    
    subjDir = fullfile(baseDir, subj, 'EMG', 'EMG_bipolar');
    inSetName = sprintf('%s_emg_clean_onset.set', subj);
    inSetPath = fullfile(subjDir, inSetName);
    
    if ~exist(inSetPath, 'file')
        warning('  [WARN] No se encontró %s. Se salta este sujeto.\n', inSetPath);
        continue;
    end
    
    EEG = pop_loadset('filename', inSetName, 'filepath', subjDir);
    fs  = EEG.srate;
    fprintf('  -> Cargado: %s | fs = %.1f Hz | %d canales | %d eventos\n', ...
        EEG.setname, fs, EEG.nbchan, numel(EEG.event));
    
    event_times = [EEG.event.latency] / fs;   % en segundos
    event_types = {EEG.event.type};
    
    num_types = nan(size(event_types));
    for e = 1:numel(EEG.event)
        t = EEG.event(e).type;
        if isnumeric(t)
            num_types(e) = t;
        elseif ischar(t) || isstring(t)
            tok = regexp(char(t), '\d+', 'match', 'once');
            if ~isempty(tok)
                num_types(e) = str2double(tok);
            end
        end
    end
    
    for ib = 1:3
        sc = start_codes(ib); % 10 / 11 / 12
        ec = end_codes(ib);   % 20 / 21 / 22
        
        fprintf('\n  --- Bloque B%d (start=%d, end=%d) ---\n', ib, sc, ec);
        
        idx_starts = find(num_types == sc);
        idx_ends   = find(num_types == ec);
        
        if isempty(idx_starts) || isempty(idx_ends)
            fprintf('    [WARN] No se encontraron suficientes eventos %d/%d en %s. Se salta B%d.\n', ...
                sc, ec, subj, ib);
            continue;
        end
        
        trial_pairs = [];  % filas: [idx_start idx_end]
        for k = 1:numel(idx_starts)
            i_start = idx_starts(k);
            i_end = find(idx_ends > i_start, 1, 'first');
            if ~isempty(i_end)
                trial_pairs(end+1, :) = [i_start, idx_ends(i_end)]; %#ok<SAGROW>
            end
        end
        
        if isempty(trial_pairs)
            fprintf('    [WARN] No se pudo emparejar start/end para B%d en %s.\n', ib, subj);
            continue;
        end
        
        nTrials_block = size(trial_pairs, 1);
        fprintf('    Trials detectados en B%d: %d\n', ib, nTrials_block);
        
        if nTrials_block > MAX_TRIALS
            fprintf('    [INFO] Bloque B%d tiene %d trials. Se limitará a los primeros %d.\n', ...
                ib, nTrials_block, MAX_TRIALS);
            trial_pairs = trial_pairs(1:MAX_TRIALS, :);
        end
        
        idx_start_first = trial_pairs(1, 1);
        t_start_first   = event_times(idx_start_first);
        sample_start_first = EEG.event(idx_start_first).latency; % en samples
        
        idx_end_last  = trial_pairs(end, 2);
        t_end_last    = event_times(idx_end_last);
        sample_end_last = EEG.event(idx_end_last).latency;       % en samples
        
        fprintf('    Primer start (code %d) en t = %.3f s\n', sc, t_start_first);
        fprintf('    Último end   (code %d) en t = %.3f s\n', ec, t_end_last);
        
        block_ini_sample = round(sample_start_first - baseline_sec * fs);
        block_ini_sample = max(block_ini_sample, 1);  % que no sea <1
        
        post_margin_sec  = 0;   % si quieres 1 s extra, pon 1 aquí
        block_end_sample = round(sample_end_last + post_margin_sec * fs);
        block_end_sample = min(block_end_sample, EEG.pnts);
        
        fprintf('    Recorte en muestras: [%d  %d] (%.3f s  →  %.3f s)\n', ...
            block_ini_sample, block_end_sample, ...
            block_ini_sample/fs, block_end_sample/fs);
        
        EEG_block = pop_select(EEG, 'point', [block_ini_sample, block_end_sample]);
        EEG_block = eeg_checkset(EEG_block, 'eventconsistency');
        
        epDir = fullfile(subjDir, 'Epoched_extended', sprintf('B%d', ib));
        if ~exist(epDir, 'dir')
            mkdir(epDir);
        end
        
        outSetName = sprintf('%s_B%d_block.set', subj, ib);
        
        EEG_block.setname = sprintf('%s_B%d_block', subj, ib);
        pop_saveset(EEG_block, 'filename', outSetName, 'filepath', epDir);
        
        fprintf('    -> Bloque B%d guardado en:\n       %s\n', ib, fullfile(epDir, outSetName));
    end
end

fprintf('\n====================\nEpocaje por bloque COMPLETADO.\n====================\n');
