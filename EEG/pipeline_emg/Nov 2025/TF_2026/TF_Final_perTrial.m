% Productor de tf_emg_pertrial_final.mat, con Morlet de seis ciclos fijos y rechazo previo.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

baseDir = slst_path('files');

cohort = slst_cohort('tf');
subjects = cellstr(cohort.Subject);

blocks      = {'B1','B2','B3'};
start_codes = [10 11 12];

muscles_of_interest = {'TA','GM'};

frex     = 20 : 1 : 200;
num_frex = numel(frex);
nCycles  = 6;

epoch_win   = [-3 7];
tf_base_win = [-1 -0.4];
active_win  = [-1  4];

z_thresh = 3.0;

fprintf('=== TF POR TRIAL — VERSIÓN FINAL ===\n');
fprintf('Banda:    %d-%d Hz (%d frec)\n', frex(1), frex(end), num_frex);
fprintf('Ciclos:   %d\n', nCycles);
fprintf('Epoch:    [%.0f %.0f] s\n', epoch_win(1), epoch_win(2));
fprintf('Baseline: [%.1f %.1f] s\n', tf_base_win(1), tf_base_win(2));
fprintf('Z-thresh: %.1f\n\n', z_thresh);

tf_pertrial = struct();

for s = 1:numel(subjects)

    subj = subjects{s};
    fprintf('\n========================================\n');
    fprintf('Procesando %s (%d/%d)\n', subj, s, numel(subjects));
    fprintf('========================================\n');

    for ib = 1:numel(blocks)

        blk         = blocks{ib};
        target_code = start_codes(ib);

        blkDir  = fullfile(baseDir, subj, 'EMG', 'EMG_bipolar', ...
                           'Epoched_extended', blk);
        setName = sprintf('%s_B%d_block.set', subj, ib);

        if ~exist(fullfile(blkDir, setName), 'file')
            fprintf('  [SKIP] %s %s — no encontrado\n', subj, blk);
            continue;
        end

        EEG = pop_loadset('filename', setName, 'filepath', blkDir);
        fs  = EEG.srate;

        data       = double(EEG.data);
        chanlabels = {EEG.chanlocs.labels};

        event_lat   = [EEG.event.latency];
        event_types = {EEG.event.type};

        num_types = nan(size(event_types));
        for e = 1:numel(event_types)
            tok = regexp(char(event_types{e}), '\d+', 'match', 'once');
            if ~isempty(tok)
                num_types(e) = str2double(tok);
            end
        end

        idx_cond  = find(num_types == target_code);
        idx_onset = find(contains(string(event_types), 'SLST_onset'));

        epochs         = {};
        slst_rel_times = [];

        for k = 1:numel(idx_cond)
            lat_c = event_lat(idx_cond(k));

            onset_after = idx_onset(event_lat(idx_onset) > lat_c);
            if isempty(onset_after), continue; end

            lat_o    = event_lat(onset_after(1));
            slst_rel = (lat_o - lat_c) / fs;

            n_pre  = round(abs(epoch_win(1)) * fs);
            n_post = round(epoch_win(2) * fs);

            ini = round(lat_c) - n_pre;
            fin = round(lat_c) + n_post;

            if ini < 1 || fin > size(data,2), continue; end

            epochs{end+1}         = data(:, ini:fin);
            slst_rel_times(end+1) = slst_rel;
        end

        if isempty(epochs)
            fprintf('  [SKIP] %s %s — sin epochs\n', subj, blk);
            continue;
        end

        nTrials_orig = numel(epochs);
        nPnts        = size(epochs{1}, 2);

        [~, idx_muscles] = ismember(muscles_of_interest, chanlabels);

        n_pre    = round(abs(epoch_win(1)) * fs);
        times    = ((0:nPnts-1) - n_pre) / fs;
        idx_base = times >= tf_base_win(1) & times <= tf_base_win(2);
        idx_act  = times >= active_win(1)  & times <= active_win(2);

        timew     = -1 : 1/fs : 1;
        half_wave = (length(timew) - 1) / 2;
        nConv     = nPnts + length(timew) - 1;

        for ch = 1:2

            muscle_name = muscles_of_interest{ch};

            powr_base = zeros(nTrials_orig, 1);
            powr_max  = zeros(nTrials_orig, 1);

            for tr = 1:nTrials_orig
                x = epochs{tr}(idx_muscles(ch), :);
                p = x.^2;
                powr_base(tr) = mean(p(idx_base));
                powr_max(tr)  = max(p(idx_act));
            end

            z_base = (powr_base - mean(powr_base)) / (std(powr_base) + eps);
            z_max  = (powr_max  - mean(powr_max))  / (std(powr_max)  + eps);

            bad_trials  = abs(z_base) > z_thresh | abs(z_max) > z_thresh;
            valid_trials = find(~bad_trials);
            nValid       = numel(valid_trials);

            if nValid == 0
                fprintf('  [SKIP] %s %s %s — sin trials válidos\n', ...
                        subj, blk, muscle_name);
                continue;
            end

            fprintf('  %s %s %s — %d/%d trials válidos\n', ...
                    subj, blk, muscle_name, nValid, nTrials_orig);

            tf_trials_dB = zeros(nValid, num_frex, nPnts, 'single');

            for fi = 1:num_frex
                f   = frex(fi);
                s_w = nCycles / (2 * pi * f);

                wavelet  = exp(2*1i*pi*f*timew) .* exp(-timew.^2/(2*s_w^2));
                waveletX = fft(wavelet, nConv);
                waveletX = waveletX ./ max(abs(waveletX));

                for ti = 1:nValid
                    tr = valid_trials(ti);
                    x  = double(epochs{tr}(idx_muscles(ch), :));

                    conv_res = ifft(waveletX .* fft(x, nConv));
                    conv_res = conv_res(half_wave+1 : half_wave+nPnts);

                    powr_trial = abs(conv_res).^2;

                    base_val = median(powr_trial(idx_base));
                    if base_val <= 0, base_val = eps; end

                    tf_trials_dB(ti, fi, :) = 10 * log10(powr_trial / base_val);
                end

                if mod(fi, 50) == 0
                    fprintf('    fi=%d/%d (%.0f Hz)\n', fi, num_frex, f);
                end
            end

            tf_pertrial.(subj).(blk).(muscle_name).tf_trials    = tf_trials_dB;
            tf_pertrial.(subj).(blk).(muscle_name).valid_trials  = valid_trials;
            tf_pertrial.(subj).(blk).(muscle_name).rejected      = find(bad_trials);
            tf_pertrial.(subj).(blk).(muscle_name).z_base        = z_base;
            tf_pertrial.(subj).(blk).(muscle_name).z_max         = z_max;
            tf_pertrial.(subj).(blk).(muscle_name).frex          = frex;
            tf_pertrial.(subj).(blk).(muscle_name).times         = times;
            tf_pertrial.(subj).(blk).(muscle_name).slst_rel      = slst_rel_times(valid_trials);
            tf_pertrial.(subj).(blk).(muscle_name).nTrials       = nValid;
            tf_pertrial.(subj).(blk).(muscle_name).nTrials_orig  = nTrials_orig;
        end
    end
end

outMat = fullfile(baseDir, 'EMG_bipolar', 'tf_emg_pertrial_final.mat');
save(outMat, 'tf_pertrial', '-v7.3');

fprintf('\n========================================\n');
fprintf('LISTO.\n');
fprintf('Archivo: %s\n', outMat);
fprintf('========================================\n');
