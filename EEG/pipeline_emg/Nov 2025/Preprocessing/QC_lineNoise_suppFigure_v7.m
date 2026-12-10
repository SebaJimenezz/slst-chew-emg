% Figura suplementaria de QC de línea (v7); verificar PDF incluido en la entrega.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

baseDir = slst_path('files');
if ~exist(baseDir, 'dir')
    error('No existe la carpeta baseDir: %s', baseDir);
end
outDir  = fullfile(baseDir, 'EMG_bipolar', 'QC_lineNoise');
version = 'v7';

colorMode = 'participant';

letterSize = 9;              % pt
letterFont = 'Arial Black';

cohort = slst_cohort('line_noise');
subjects = cellstr(cohort.Subject);

muscles = {'RF','TA','GM'};

colAnes = [0.25 0.60 0.80];
colPlac = [0.85 0.60 0.15];

P.fs      = 1024;
P.nfft    = 4096;
P.win     = hamming(2048);
P.noverlp = 1024;

P.bandSignal = [20 450];
P.bandNoise  = [48 52];
P.lineFreqs  = [50 100 150 200 250];   % fundamental y armónicos

thrModerate = 10;
thrRemoval  = 15;

thrPeakVisible = 3;

if ~exist(outDir, 'dir')
    mkdir(outDir);
end

[T, f, psdMat, psdSubj] = computeQC(baseDir, subjects, muscles, P, cohort);

subjList = unique(T.Subject, 'stable');
subjCol  = assignColors(subjList, colorMode, colAnes, colPlac, cohort);

subjLabels = arrayfun(@(k) sprintf('S%02d', k), 1:numel(subjList), 'UniformOutput', false);

reportQC(T, muscles, thrModerate, thrRemoval, thrPeakVisible);

writetable(T, fullfile(outDir, sprintf('QC_lineNoise_perChannel_%s.csv', version)));
S = groupsummary(T, 'Muscle', {'median','min','max'}, ...
    {'NoisePct','SNR50_dB','Prom50_dB','Prom100_dB','Prom150_dB','Prom200_dB','Prom250_dB'});
writetable(S, fullfile(outDir, sprintf('QC_lineNoise_summary_%s.csv', version)));

fig = plotQC(T, f, psdMat, psdSubj, muscles, subjList, subjLabels, subjCol, colorMode, ...
             colAnes, colPlac, thrModerate, thrRemoval, thrPeakVisible, letterSize, letterFont);

set(fig, 'Units', 'centimeters', 'Position', [2 2 18.3 18]);
drawnow;
fprintf('Tamaño de la figura al exportar: %.1f x %.1f cm\n', fig.Position(3), fig.Position(4));

exportgraphics(fig, fullfile(outDir, sprintf('FigS_QC_lineNoise_%s.pdf', version)), ...
    'ContentType', 'vector', 'BackgroundColor', 'white');
exportgraphics(fig, fullfile(outDir, sprintf('FigS_QC_lineNoise_%s.png', version)), ...
    'Resolution', 300, 'BackgroundColor', 'white');

fprintf('\nListo. Archivos guardados en:\n%s\n', outDir);

function [T, f, psdMat, psdSubj] = computeQC(baseDir, subjects, muscles, P, cohort)

    rows    = {};
    f       = [];
    psdMat  = cell(1, numel(muscles));
    psdSubj = cell(1, numel(muscles));

    for s = 1:numel(subjects)
        subj  = subjects{s};
        fpath = fullfile(baseDir, subj, 'EMG', 'EMG_bipolar');
        fname = sprintf('%s_emg_clean.set', subj);

        if ~exist(fullfile(fpath, fname), 'file')
            warning('No se encontró %s. Se omite este sujeto.', fullfile(fpath, fname));
            continue;
        end

        EEG = pop_loadset('filename', fname, 'filepath', fpath);

        if EEG.srate ~= P.fs
            warning('%s tiene fs = %.1f Hz (se esperaba %d).', subj, EEG.srate, P.fs);
        end

        labels = {EEG.chanlocs.labels};

        if cohort.Group(s) == "anesthesia"
            grp = 'Anesthesia';
        else
            grp = 'Placebo';
        end

        for m = 1:numel(muscles)
            idx = find(strcmpi(labels, muscles{m}), 1);
            if isempty(idx)
                warning('%s: no se encontró el canal %s.', subj, muscles{m});
                continue;
            end

            x = double(EEG.data(idx, :));
            [pxx, f] = pwelch(x, P.win, P.noverlp, P.nfft, EEG.srate);

            [snr50, noisePct, relPSD] = lineNoiseMetrics(pxx, f, P);

            prom = zeros(1, numel(P.lineFreqs));
            for k = 1:numel(P.lineFreqs)
                prom(k) = peakProminence(pxx, f, P.lineFreqs(k));
            end

            rows(end+1, :) = [{subj, grp, muscles{m}, snr50, noisePct}, num2cell(prom)]; %#ok<AGROW>
            psdMat{m}  = [psdMat{m}, relPSD(:)];
            psdSubj{m} = [psdSubj{m}, {subj}];
        end
    end

    if isempty(rows)
        error('No se cargó ningún registro. Revisa los archivos de sEMG preprocesados en: %s', baseDir);
    end

    T = cell2table(rows, 'VariableNames', ...
        {'Subject','Group','Muscle','SNR50_dB','NoisePct', ...
         'Prom50_dB','Prom100_dB','Prom150_dB','Prom200_dB','Prom250_dB'});
end

function [snr50, noisePct, relPSD] = lineNoiseMetrics(pxx, f, P)

    inBand = @(b) f >= b(1) & f <= b(2);

    P_signal = trapz(f(inBand(P.bandSignal)), pxx(inBand(P.bandSignal)));
    P_noise  = trapz(f(inBand(P.bandNoise)),  pxx(inBand(P.bandNoise)));

    noisePct = 100 * P_noise / P_signal;
    snr50    = 10 * log10(P_signal / P_noise);
    relPSD   = 10 * log10(pxx / P_signal);
end

function prom = peakProminence(pxx, f, fc)

    peakDens  = mean(pxx(f >= fc-1 & f <= fc+1));
    flankDens = mean(pxx((f >= fc-6 & f <= fc-3) | (f >= fc+3 & f <= fc+6)));
    prom      = 10 * log10(peakDens / flankDens);
end

function subjCol = assignColors(subjList, colorMode, colAnes, colPlac, cohort)

    n = numel(subjList);

    if strcmpi(colorMode, 'participant')
        base    = turbo(n + 4);
        base    = base(3:end-2, :);
        subjCol = 0.85 * base;
    else
        subjCol = zeros(n, 3);
        for s = 1:n
            if any(cohort.Subject == string(subjList{s}) & cohort.Group == "anesthesia")
                subjCol(s, :) = colAnes;
            else
                subjCol(s, :) = colPlac;
            end
        end
    end
end

function reportQC(T, muscles, thrModerate, thrRemoval, thrPeakVisible)

    fprintf('\n================ RESUMEN QC RED ELÉCTRICA ================\n');
    fprintf('Canales analizados: %d (%d sujetos)\n', height(T), numel(unique(T.Subject)));

    for m = 1:numel(muscles)
        r = strcmp(T.Muscle, muscles{m});
        fprintf('%s | 48-52 Hz: mediana %.1f %% (%.1f-%.1f) | SNR50: %.1f dB (%.1f-%.1f) | Pico 50 Hz: %.2f dB (%.2f a %.2f)\n', ...
            muscles{m}, median(T.NoisePct(r)), min(T.NoisePct(r)), max(T.NoisePct(r)), ...
            median(T.SNR50_dB(r)), min(T.SNR50_dB(r)), max(T.SNR50_dB(r)), ...
            median(T.Prom50_dB(r)), min(T.Prom50_dB(r)), max(T.Prom50_dB(r)));
    end

    fprintf('Global | 48-52 Hz: mediana %.1f %% (%.1f-%.1f) | Pico 50 Hz: mediana %.2f dB (%.2f a %.2f)\n', ...
        median(T.NoisePct), min(T.NoisePct), max(T.NoisePct), ...
        median(T.Prom50_dB), min(T.Prom50_dB), max(T.Prom50_dB));

    fprintf('\nCanales >= %d %%: %d | >= %d %% (umbral de remoción): %d\n', ...
        thrModerate, sum(T.NoisePct >= thrModerate), thrRemoval, sum(T.NoisePct >= thrRemoval));

    harmVars = {'Prom100_dB','Prom150_dB','Prom200_dB','Prom250_dB'};
    fprintf('\nArmónicos con pico visible (> %d dB sobre los flancos):\n', thrPeakVisible);
    for k = 1:numel(harmVars)
        r = T.(harmVars{k}) > thrPeakVisible;
        fprintf('  %s: %d canales\n', harmVars{k}, sum(r));
        if any(r)
            disp(T(r, {'Subject','Muscle', harmVars{k}}));
        end
    end
    fprintf('==========================================================\n');
end

function fig = plotQC(T, f, psdMat, psdSubj, muscles, subjList, subjLabels, subjCol, colorMode, ...
                      colAnes, colPlac, thrModerate, thrRemoval, thrPeakVisible, letterSize, letterFont)

    fig = figure('Units', 'centimeters', 'Position', [2 2 18.3 18], 'Color', 'w');
    tl  = tiledlayout(fig, 3, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

    lettersRow1 = {'a','b','c'};
    lettersRow2 = {'d','e','f'};
    shade = [0.90 0.90 0.90];
    hLeg  = gobjects(numel(subjList), 1);   % una línea por sujeto, para la leyenda

    fFull  = f >= 20 & f <= 200;
    fZoom  = f >= 40 & f <= 60;
    refRow1 = f >= 20 & f <= 200;                            % media 20-200 Hz
    refRow2 = (f >= 44 & f <= 47) | (f >= 53 & f <= 56);    % flancos de 50 Hz
    psdRow1 = cellfun(@(M) normToBand(M, refRow1), psdMat, 'UniformOutput', false);
    psdRow2 = cellfun(@(M) normToBand(M, refRow2), psdMat, 'UniformOutput', false);

    yRow1 = rowLimits(psdRow1, fFull, 5);   % redondeado a 5 dB
    yRow2 = rowLimits(psdRow2, fZoom, 1);   % redondeado a 1 dB

    for m = 1:numel(muscles)
        ax = nexttile(tl, m);
        hold(ax, 'on');
        if m == 1
            axFirst = ax;   % la leyenda de colores se asocia a este panel
        end

        for k = 1:size(psdMat{m}, 2)
            s = find(strcmp(subjList, psdSubj{m}{k}));
            h = plot(ax, f(fFull), psdRow1{m}(fFull, k), 'Color', subjCol(s, :), 'LineWidth', 0.5);
            if m == 1
                hLeg(s) = h;
            end
        end
        plot(ax, f(fFull), median(psdRow1{m}(fFull, :), 2), 'Color', 'k', 'LineWidth', 1.4);

        yl = yRow1;
        for lf = 50:50:200
            plot(ax, [lf lf], yl, ':', 'Color', [0.5 0.5 0.5], 'LineWidth', 0.75);
        end
        ylim(ax, yl);

        xlim(ax, [20 200]);
        xticks(ax, 50:50:200);
        xlabel(ax, 'Frequency (Hz)');
        if m == 1
            ylabel(ax, 'Normalized power (dB)');
        end
        setPanelTitle(ax, letterSize, letterFont, lettersRow1{m}, sprintf('%s (n = %d)', muscles{m}, size(psdMat{m}, 2)));
        styleAxes(ax);
    end

    for m = 1:numel(muscles)
        ax = nexttile(tl, 3 + m);
        hold(ax, 'on');

        for k = 1:size(psdMat{m}, 2)
            s = find(strcmp(subjList, psdSubj{m}{k}));
            plot(ax, f(fZoom), psdRow2{m}(fZoom, k), 'Color', subjCol(s, :), 'LineWidth', 0.5);
        end
        plot(ax, f(fZoom), median(psdRow2{m}(fZoom, :), 2), 'Color', 'k', 'LineWidth', 1.4);
        plot(ax, [40 60], [0 0], '--', 'Color', [0.4 0.4 0.4], 'LineWidth', 0.75);   % nivel local = 0 dB

        yl = yRow2;
        pa = patch(ax, [48 52 52 48], [yl(1) yl(1) yl(2) yl(2)], shade, 'EdgeColor', 'none');
        uistack(pa, 'bottom');
        ylim(ax, yl);

        xlim(ax, [40 60]);
        xticks(ax, 40:5:60);
        xlabel(ax, 'Frequency (Hz)');
        if m == 1
            ylabel(ax, {'Power relative to', 'neighbouring frequencies (dB)'});
        end
        setPanelTitle(ax, letterSize, letterFont, lettersRow2{m}, sprintf('%s, 40–60 Hz', muscles{m}));
        styleAxes(ax);
    end

    ax = nexttile(tl, 7, [1 3]);
    [hP, hA] = plotStrip(ax, T, muscles, subjList, subjCol);

    yTop    = max(20, ceil(max(T.NoisePct)) + 2);
    redLine = [0.80 0.15 0.15];
    redZone = [0.98 0.88 0.88];
    pz = patch(ax, [0.5 numel(muscles)+0.5 numel(muscles)+0.5 0.5], ...
               [thrRemoval thrRemoval yTop yTop], redZone, 'EdgeColor', 'none');
    uistack(pz, 'bottom');
    y2 = yline(ax, thrRemoval, '-', sprintf('Line-noise removal threshold (%d %%)', thrRemoval), ...
        'Color', redLine, 'LineWidth', 1, 'LabelHorizontalAlignment', 'left');
    y2.FontSize = ax.FontSize;   % mismo tamaño que el texto de los ejes
    ylim(ax, [0 yTop]);
    ylabel(ax, '48–52 Hz power (% of 20–450 Hz)');
    lgShape = legend(ax, [hP hA], {'Placebo','Anesthesia'}, 'Box', 'off', 'Location', 'northeast');
    lgShape.FontSize = 1.2 * ax.FontSize;   % 20 % más grande que el texto de los ejes
    setPanelTitle(ax, letterSize, letterFont, 'g', 'Power-line contamination per channel');
    styleAxes(ax);

    if strcmpi(colorMode, 'participant')
        valid = isgraphics(hLeg);
        lg = legend(hLeg(valid), subjLabels(valid), 'Box', 'off', 'NumColumns', 9);
    else
        g1 = plot(axFirst, nan, nan, '-', 'Color', colPlac, 'LineWidth', 1);
        g2 = plot(axFirst, nan, nan, '-', 'Color', colAnes, 'LineWidth', 1);
        lg = legend([g1 g2], {'Placebo','Anesthesia'}, 'Box', 'off', 'Orientation', 'horizontal');
    end
    lg.Layout.Tile = 'south';
    lg.FontSize    = ax.FontSize;
end

function lims = rowLimits(psdMat, idx, step)

    mn = min(cellfun(@(M) min(M(idx, :), [], 'all'), psdMat));
    mx = max(cellfun(@(M) max(M(idx, :), [], 'all'), psdMat));
    lims = [floor(mn / step) * step, ceil(mx / step) * step];
end

function Mn = normToBand(M, refIdx)

    lin = 10 .^ (M / 10);
    ref = 10 * log10(mean(lin(refIdx, :), 1));
    Mn  = M - ref;
end

function [hP, hA] = plotStrip(ax, T, muscles, subjList, subjCol)

    hold(ax, 'on');
    rng(1);   % dispersión reproducible
    offset = 0.17;

    for m = 1:numel(muscles)
        for g = 1:2
            if g == 1
                grp = 'Placebo';    mk = 'o'; xc = m - offset;
            else
                grp = 'Anesthesia'; mk = 's'; xc = m + offset;
            end

            r = find(strcmp(T.Muscle, muscles{m}) & strcmp(T.Group, grp));
            if isempty(r)
                continue;
            end
            y = T.NoisePct(r);
            x = xc + (rand(size(y)) - 0.5) * 0.14;

            C = zeros(numel(r), 3);
            for k = 1:numel(r)
                C(k, :) = subjCol(strcmp(subjList, T.Subject{r(k)}), :);
            end

            scatter(ax, x, y, 60, C, 'filled', 'Marker', mk, 'MarkerEdgeColor', 'none');
            plot(ax, [xc - 0.11, xc + 0.11], [median(y) median(y)], 'Color', 'k', 'LineWidth', 1.2);
        end
    end

    hP = plot(ax, nan, nan, 'o', 'MarkerSize', 9, 'MarkerFaceColor', [0.3 0.3 0.3], 'MarkerEdgeColor', 'none');
    hA = plot(ax, nan, nan, 's', 'MarkerSize', 9, 'MarkerFaceColor', [0.3 0.3 0.3], 'MarkerEdgeColor', 'none');

    xlim(ax, [0.5, numel(muscles) + 0.5]);
    xticks(ax, 1:numel(muscles));
    xticklabels(ax, muscles);
end

function setPanelTitle(ax, letterSize, letterFont, letter, label)

    if isempty(letterSize)
        title(ax, sprintf('\\bf%s\\rm   %s', letter, label));
    else
        fsTitle = ax.FontSize * ax.TitleFontSizeMultiplier;
        title(ax, sprintf('\\fontname{%s}\\fontsize{%g}%s\\fontname{%s}\\fontsize{%g}\\rm   %s', ...
              letterFont, letterSize, letter, 'Arial', fsTitle, label));   % Arial = fuente de styleAxes
    end
    ax.TitleHorizontalAlignment = 'left';
end

function styleAxes(ax)

    set(ax, 'FontName', 'Arial', 'LineWidth', 0.75, ...
        'TickDir', 'out', 'Box', 'off', 'Layer', 'top');
end
