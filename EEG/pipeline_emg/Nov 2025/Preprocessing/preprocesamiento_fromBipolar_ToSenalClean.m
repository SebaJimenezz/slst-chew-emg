% Candidato de preprocesamiento continuo; verificar cadena y cobertura, incluido el caso especial procesado por separado.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

baseDir = slst_path('files');
outMatDir = fullfile(baseDir, 'EMG_bipolar');   % donde guardar el .mat global
if ~exist(outMatDir, 'dir')
    mkdir(outMatDir);
end

cohort = slst_cohort('clean');
subjects = cellstr(cohort.Subject);

fs_clean = 1024;        % frecuencia de muestreo objetivo

[b_bp, a_bp] = butter(4, [20 450] / (fs_clean/2), 'bandpass');

noise_center = 50;   % Hz
noise_bw     = 2;    % ancho de banda ±2 Hz (48–52 Hz)

nfft    = 4096;
win_len = 2048;
win     = hamming(win_len);
noverlp = round(win_len/2);

emg_clean = struct();
snr_rows  = {};   % para acumular filas de la tabla SNR

for s = 1:numel(subjects)
    subj = subjects{s};
    fprintf('\n=== Procesando %s (%d/%d) ===\n', subj, s, numel(subjects));
    
    subjDir   = fullfile(baseDir, subj, 'EMG', 'EMG_bipolar');
    inSetName = sprintf('%s_emg_raw_bipolar.set', subj);
    inSetPath = fullfile(subjDir, inSetName);
    
    if ~exist(inSetPath, 'file')
        warning('No se encontró el archivo: %s. Se salta este sujeto.', inSetPath);
        continue;
    end
    
    EEG = pop_loadset('filename', inSetName, 'filepath', subjDir);
    fprintf('  -> Dataset cargado: %s (fs = %.1f Hz, %d canales, %d puntos)\n', ...
        EEG.setname, EEG.srate, EEG.nbchan, EEG.pnts);
    
    fs_original = EEG.srate;
    
    if fs_original ~= fs_clean
        fprintf('  -> Resample de %.1f Hz a %.1f Hz...\n', fs_original, fs_clean);
        EEG = pop_resample(EEG, fs_clean);
    else
        fprintf('  -> fs ya es %.1f Hz, no se resamplea.\n', fs_clean);
    end
    
    data = double(EEG.data);   % [nCanales x nPuntos]
    [nChan, nPts] = size(data);
    
    fprintf('  -> Filtrado (quitar DC + bandpass 20–450 Hz)...\n');
    for ch = 1:nChan
        x = data(ch, :);
        x = x - mean(x);                  % quitar DC
        x = filtfilt(b_bp, a_bp, x);      % bandpass
        data(ch, :) = x;
    end
    
    EEG.data  = data;
    EEG.srate = fs_clean;
    
    fprintf('  -> Calculando SNR en 50 Hz por canal...\n');
    for ch = 1:nChan
        x = data(ch, :);
        [pxx, f] = pwelch(x, win, noverlp, nfft, fs_clean);
        
        idx_signal = (f >= 20 & f <= 450);
        P_signal   = trapz(f(idx_signal), pxx(idx_signal));
        
        idx_noise = (f >= (noise_center - noise_bw) & f <= (noise_center + noise_bw));
        P_noise   = trapz(f(idx_noise), pxx(idx_noise));
        
        if P_noise == 0
            SNR_50_dB = Inf;
        else
            SNR_50_dB = 10 * log10(P_signal / P_noise);
        end
        
        if isfield(EEG, 'chanlocs') && numel(EEG.chanlocs) >= ch && isfield(EEG.chanlocs(ch), 'labels')
            chLabel = EEG.chanlocs(ch).labels;
        else
            chLabel = sprintf('Ch%d', ch);
        end
        
        snr_rows(end+1, :) = {subj, ch, chLabel, SNR_50_dB, P_signal, P_noise}; %#ok<SAGROW>
    end
    
    outSetName = sprintf('%s_emg_clean.set', subj);
    fprintf('  -> Guardando dataset limpio: %s\n', outSetName);
    EEG.setname = sprintf('%s_emg_clean', subj);
    EEG = pop_saveset(EEG, 'filename', outSetName, 'filepath', subjDir);
    
    emg_clean.(subj).data       = single(EEG.data);                  % [canales x tiempo]
    emg_clean.(subj).srate      = EEG.srate;
    emg_clean.(subj).chanlabels = {EEG.chanlocs.labels};
    emg_clean.(subj).npoints    = EEG.pnts;
    emg_clean.(subj).events     = EEG.event;   % muy útil para Fase 2 (epocaje)
end

if ~isempty(snr_rows)
    snr_table = cell2table(snr_rows, ...
        'VariableNames', {'Subject','ChannelIndex','ChannelLabel','SNR_50_dB','P_signal','P_noise'});
else
    snr_table = table();
end

outMatPath = fullfile(outMatDir, 'emg_clean_1024Hz.mat');
save(outMatPath, 'emg_clean', 'snr_table', 'fs_clean', '-v7.3');

fprintf('\n====================================================\n');
fprintf('Fase 1 completada.\n');
fprintf('  -> .set limpios guardados por sujeto en cada carpeta EMG_bipolar.\n');
fprintf('  -> Archivo global: %s\n', outMatPath);
fprintf('====================================================\n');
