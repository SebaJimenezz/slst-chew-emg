% Productor de emg_norm_SLST.mat a partir de bloques extendidos.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

if ~exist('pop_loadset','file')
    warning('EEGLAB no está en el path. Asegúrate de cargarlo antes de correr este script.');
end

baseDir = slst_path('files');

outMatDir = fullfile(baseDir, 'EMG_bipolar');
if ~exist(outMatDir, 'dir')
    mkdir(outMatDir);
end

blocks      = {'B1','B2','B3'};
start_codes = [10 11 12];    % B1 -> 10, B2 -> 11, B3 -> 12

baseline_sec = 3;            % 3 segundos de baseline
SLST_dur_sec = 7;

cohort = slst_cohort('normalization');
subjects = cellstr(cohort.Subject);

emg_norm_SLST = struct();

for s = 1:numel(subjects)
    subj = subjects{s};
    fprintf('\n======================================\n');
    fprintf('Normalizando sujeto %s (%d/%d)\n', subj, s, numel(subjects));
    fprintf('======================================\n');
    
    for ib = 1:numel(blocks)
        blk         = blocks{ib};
        target_code = start_codes(ib);
        
        blkDir  = fullfile(baseDir, subj, 'EMG', 'EMG_bipolar', ...
                           'Epoched_extended', blk);
        setName = sprintf('%s_%s_block.set', subj, blk);
        setPath = fullfile(blkDir, setName);
        
        if ~exist(setPath, 'file')
            fprintf('  [%s %s] No existe %s. Saltando bloque.\n', subj, blk, setPath);
            continue;
        end
        
        fprintf('\n  --- Bloque %s (%s) ---\n', blk, setName);
        EEG = pop_loadset('filename', setName, 'filepath', blkDir);
        fs  = EEG.srate;
        
        data       = double(EEG.data);   % [nChan x nSamples]
        [nChan, nPts] = size(data);
        chanlabels = {EEG.chanlocs.labels};
        
        event_times = [EEG.event.latency] / fs;
        event_types = {EEG.event.type};
        
        num_types = nan(size(event_types));
        for e = 1:numel(event_types)
            t = event_types{e};
            if isnumeric(t)
                num_types(e) = t;
            else
                tok = regexp(char(t), '\d+', 'match', 'once');
                if ~isempty(tok)
                    num_types(e) = str2double(tok);
                end
            end
        end
        
        idx_conds = find(num_types == target_code);
        if isempty(idx_conds)
            fprintf('    [WARN] No se encontraron condition %d en %s %s.\n', ...
                    target_code, subj, blk);
            continue;
        end
        
        fprintf('    %d conditions %d detectadas en %s.\n', numel(idx_conds), target_code, blk);
        
        baseline_RMS = nan(nChan, numel(idx_conds));
        
        for k = 1:numel(idx_conds)
            ev_idx   = idx_conds(k);
            ev_lat   = EEG.event(ev_idx).latency;   % en samples (del bloque)
            
        base_ini = ev_lat - baseline_sec * fs;
        base_end = ev_lat - 1;
        
        base_ini = max(base_ini, 1);
        base_end = min(base_end, nPts);
        
        base_ini = floor(base_ini);
        base_end = floor(base_end);
        
        if base_end <= base_ini
            fprintf('      [WARN] baseline vacío en trial de %s %s.\n', subj, blk);
            continue;
        end
            
            seg_base = data(:, base_ini:base_end);      % [nChan x nBase]
            baseline_RMS(:, k) = sqrt(mean(seg_base.^2, 2));
        end
        
        baseline_median = nanmedian(baseline_RMS, 2);   % [nChan x 1]
        
        eps_val = 1e-12;
        baseline_median_safe = baseline_median;
        baseline_median_safe(baseline_median_safe < eps_val) = eps_val;
        
        fprintf('    Baseline mediano calculado por canal.\n');
        
        is_onset = false(size(event_types));
        for e = 1:numel(event_types)
            t = event_types{e};
            if ischar(t) || isstring(t)
                if contains(string(t), 'SLST_onset')
                    is_onset(e) = true;
                end
            end
        end
        
        onset_idx   = find(is_onset);
        onset_times = event_times(onset_idx);
        
        if isempty(onset_idx)
            fprintf('    [WARN] No se encontraron SLST_onset en %s %s.\n', subj, blk);
            continue;
        end
        
        fprintf('    %d eventos SLST_onset detectados.\n', numel(onset_idx));
        
        nSamples_SLST = round(SLST_dur_sec * fs);
        
        trials_blk = struct('onset_time', {}, 'data_norm', {});
        tcount = 0;
        
        for k = 1:numel(onset_idx)
            ev_idx = onset_idx(k);
            onset_lat = round(EEG.event(ev_idx).latency);   % en samples
            
            seg_ini = onset_lat;
            seg_end = onset_lat + nSamples_SLST - 1;
            
            if seg_end > nPts
                fprintf('      [WARN] Trial %d en %s %s no tiene 7 s completos. Saltando.\n', ...
                        k, subj, blk);
                continue;
            end
            
            seg = data(:, seg_ini:seg_end);       % [nChan x nSamples_SLST]
            
            seg_norm = seg ./ baseline_median_safe;
            
            tcount = tcount + 1;
            trials_blk(tcount).onset_time = onset_times(k);   % en segundos (tiempo dentro del bloque)
            trials_blk(tcount).data_norm  = single(seg_norm); % para ahorrar espacio
        end
        
        fprintf('    Trials normalizados guardados para %s %s: %d\n', subj, blk, tcount);
        
        if tcount > 0
            emg_norm_SLST.(subj).(blk).srate           = fs;
            emg_norm_SLST.(subj).(blk).chanlabels      = chanlabels;
            emg_norm_SLST.(subj).(blk).baseline_median = baseline_median;
            emg_norm_SLST.(subj).(blk).trials          = trials_blk;
        end
    end
end

outMatPath = fullfile(outMatDir, 'emg_norm_SLST.mat');
save(outMatPath, 'emg_norm_SLST', '-v7.3');

fprintf('\n=====================================================\n');
fprintf('Normalización completada.\n');
fprintf('Archivo guardado en:\n  %s\n', outMatPath);
fprintf('=====================================================\n');
