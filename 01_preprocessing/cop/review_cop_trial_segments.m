function segmentos = review_cop_trial_segments(ruta_csv, fs)
% Segment continuous CoP CSVs using automatic detection and interactive review.
% The detection filter does not alter the recorded signal returned in Data.
persistent showedBanner
if isempty(showedBanner) || ~showedBanner
    fprintf('[SLST] review_cop_trial_segments v3 (hysteresis+derivative) activo.\n');
    showedBanner = true;
end

ventana_s = 10;
ventana_muestras = ventana_s * fs;
duracion_efectiva = 9.0;
ventana_util_muestras = round(duracion_efectiva * fs);

offset = round(0.30 * fs);
umbral_std = 0.050;
umbral_desplazamiento = 0.008;

descanso_esperado_s   = 5;
backtrack_reinicio_s  = 0.5;
paso_exploracion_s    = 1.0;

pre_skip_s = 1.95;                   % arrancar la búsqueda dentro del bloque detectado

data = readtable(ruta_csv);
if ~ismember('COPx', data.Properties.VariableNames)
    error('La tabla no contiene la columna "COPx". Variables: %s', strjoin(data.Properties.VariableNames, ', '));
end
COPx = data.COPx;
t = (0:length(COPx)-1) / fs;

% === FILTRO SOLO PARA DETECTAR ===
[bb, aa] = butter(2, [0.05 5] / (fs/2), 'bandpass');
COPx_det = filtfilt(bb, aa, COPx);

ventana_suavizado = round(0.10 * fs);
COPx_suave = movmean(COPx_det, ventana_suavizado);

i = 1; bloques_validos = [];
while i <= (length(COPx_suave) - ventana_muestras)
    ventana = COPx_suave(i : i + ventana_muestras - 1);
    if std(ventana) < umbral_std && abs(mean(ventana)) > umbral_desplazamiento
        bloques_validos(end+1, :) = [i, i + ventana_muestras - 1]; %#ok<AGROW>
        idx_ini_estimado   = i;
        idx_ini_real_aprox = idx_ini_estimado + offset;
        idx_fin_real_aprox = idx_ini_real_aprox + ventana_util_muestras - 1;
        i_esperado = idx_fin_real_aprox + round(descanso_esperado_s * fs);
        i = max(1, i_esperado - round(backtrack_reinicio_s * fs));
    else
        i = i + round(paso_exploracion_s * fs);
    end
end

if ~isempty(bloques_validos)
    bloques_validos = bloques_validos(2:end, :);
end

segmentos = struct('Data', {}, 'Tiempo', {}, 'manual', {});
for k = 1:size(bloques_validos, 1)
    idx_ini_estimado = bloques_validos(k, 1) + round(pre_skip_s * fs);

    % Ajuste fino con histeresis + pendiente (usa COPx_det)
    idx_estable = buscar_inicio_post_estable_v3(COPx, idx_ini_estimado, fs, COPx_det);

    idx_ini = max(1, idx_estable + offset);
    idx_fin = idx_ini + ventana_util_muestras - 1;

    if idx_fin <= height(data)
        seg = struct();
        seg.Data   = data(idx_ini:idx_fin, :);
        seg.Tiempo = (0:height(seg.Data)-1)'/fs + (idx_ini - 1)/fs;
        seg.manual = false;
        segmentos(end+1) = seg; %#ok<AGROW>
    end
end

figure('Color', [1 1 1]);
plot(t, COPx, 'Color', [0.7 0.7 0.7]); hold on;
xlabel('Tiempo [s]'); ylabel('COPx [m]');
try
    titulo_rel = extractAfter(ruta_csv, 'Files');
catch
    titulo_rel = ruta_csv;
end
title(['SLST detectados en ', titulo_rel]); grid on;

for k = 1:numel(segmentos)
    t_ini = segmentos(k).Tiempo(1);
    t_fin = segmentos(k).Tiempo(end);
    patch([t_ini t_fin t_fin t_ini], ...
          [min(COPx) min(COPx) max(COPx) max(COPx)], ...
          [0.6 1.0 0.6], 'FaceAlpha', 0.3, 'EdgeColor', 'none');
    text(t_ini + 0.3, max(COPx)*0.9, num2str(k), 'FontSize', 8, 'FontWeight', 'bold');
end
legend('COPx'); drawnow;

% === SELECCIÓN DE AUTOMÁTICOS (con rango tipo 9:16) ===
if isempty(segmentos)
    fprintf(' No se detectaron ensayos automáticos. Pasando a siguiente archivo.\n');
    return;
end

res_str = input('Ensayos automáticos a conservar (p. ej. 1 2 4 9:16; vacío = todos): ', 's');
idx_sel = parse_trial_indices(res_str, numel(segmentos));
segmentos = segmentos(idx_sel);

n_auto_seleccionados = sum(~[segmentos.manual]);
fprintf(' Automáticos seleccionados: %d\n', n_auto_seleccionados);

% === ¿AÑADIR MANUAL? ===
n_manual_agregados = 0;
respuesta_manual = input(' ¿Desea añadir ensayos manualmente? (s/n): ', 's');
if strcmpi(respuesta_manual, 's')
    continuar = true;
    while continuar
        fprintf(' Marque el INICIO del SLST manualmente en el gráfico...\n');
        [x_manual, ~] = ginput(1);
        idx_ini_manual = round(x_manual * fs);
        idx_fin_manual = idx_ini_manual + ventana_util_muestras - 1;

        if idx_ini_manual >= 1 && idx_fin_manual <= height(data)
            nuevo = struct();
            nuevo.Data   = data(idx_ini_manual:idx_fin_manual, :);
            nuevo.Tiempo = (0:height(nuevo.Data)-1)'/fs + (idx_ini_manual - 1)/fs;
            nuevo.manual = true;
            segmentos(end+1) = nuevo; %#ok<AGROW>
            n_manual_agregados = n_manual_agregados + 1;
            fprintf(' Ensayo manual añadido. (Manuales acumulados: %d)\n', n_manual_agregados);
        else
            fprintf(' Índices fuera de rango. Ensayo descartado.\n');
        end

        seguir = input('¿Desea añadir otro ensayo manual? (s/n): ', 's');
        continuar = strcmpi(seguir, 's');
    end
end

figure('Color',[1 1 1]);
plot(t, COPx, 'Color', [0.8 0.8 0.8]); hold on;
xlabel('Tiempo [s]'); ylabel('COPx [m]');
title(sprintf('Ensayos seleccionados en %s', titulo_rel)); grid on;

for k = 1:numel(segmentos)
    t_ini = segmentos(k).Tiempo(1);
    t_fin = segmentos(k).Tiempo(end);
    color = [0.2 0.6 1.0] * segmentos(k).manual + [0.3 0.9 0.3] * (~segmentos(k).manual);
    patch([t_ini t_fin t_fin t_ini], ...
          [min(COPx)-0.01 min(COPx)-0.01 max(COPx)+0.01 max(COPx)+0.01], ...
          color, 'FaceAlpha', 0.25, 'EdgeColor', 'none');
end
legend('COPx','Segmentos seleccionados'); drawnow;

[~, nombre_archivo, ~] = fileparts(ruta_csv);
partes = split(ruta_csv, filesep);
sujeto_actual = 'SUJETO';
if numel(partes) >= 3, sujeto_actual = partes{end-2}; end
bloque_actual = upper(nombre_archivo);

n_total   = numel(segmentos);
n_auto    = sum(~[segmentos.manual]);
n_manual  = sum([segmentos.manual]);
fprintf(' %s %s: %d ensayos (Automáticos: %d | Manuales: %d)\n', ...
        sujeto_actual, bloque_actual, n_total, n_auto, n_manual);

respuesta_guardar = input(' ¿Guardar imagen y continuar? (s/n): ', 's');
if strcmpi(respuesta_guardar, 's')
    out_dir = fullfile(slst_path('eeg'), 'deteccion_COP_Plot');
    if ~exist(out_dir, 'dir'); mkdir(out_dir); end
    nombre_figura = sprintf('Segmentos_%s_%s.png', sujeto_actual, nombre_archivo);
    saveas(gcf, fullfile(out_dir, nombre_figura));
    fprintf(' Figura guardada como: %s\n', nombre_figura);
else
    fprintf(' No se guardó la figura.\n');
end
end  % ===== FIN FUNCIÓN PRINCIPAL =====

function idx_ajustado = buscar_inicio_post_estable_v3(COPx, idx_ini_candidato, fs, COPx_det)
if nargin < 4 || isempty(COPx_det), COPx_det = COPx; end
N = numel(COPx_det);
idx_ajustado = idx_ini_candidato;

win_std_s = 0.25;  win_vel_s = 0.10;
hold_s    = 0.40;  guard_s   = 0.10;  search_s = 1.50;
k_std_hi = 2.2; k_std_lo = 1.6; k_vel_hi = 2.0; k_vel_lo = 1.4;
min_slope_std = 0.5; min_slope_vel = 0.5;

wSTD = max(3, round(win_std_s*fs));
wVEL = max(3, round(win_vel_s*fs));
mstd = movstd(COPx_det, wSTD, 'omitnan');
vel  = [0; abs(diff(COPx_det))];
mvel = movmean(vel, wVEL, 'omitnan');
dSTD = [0; diff(mstd)] * fs;
dVEL = [0; diff(mvel)] * fs;

pre_a = max(1, idx_ini_candidato - round(0.8*fs));
pre_b = max(1, idx_ini_candidato - round(0.2*fs));
if pre_b <= pre_a, pre_b = max(pre_a+1, idx_ini_candidato-1); end
std_rest = median(mstd(pre_a:pre_b));
vel_rest = median(mvel(pre_a:pre_b));
thr_std_hi = max(eps, k_std_hi * std_rest);  thr_std_lo = max(eps, k_std_lo * std_rest);
thr_vel_hi = max(eps, k_vel_hi * vel_rest);  thr_vel_lo = max(eps, k_vel_lo * vel_rest);

hold_N  = max(3, round(hold_s*fs));
guard_N = round(guard_s*fs);
start_i = min(N-1, idx_ini_candidato + round(0.05*fs));
end_i   = min(N-1, idx_ini_candidato + round(search_s*fs));

found = false; i = start_i;
while i <= end_i - hold_N
    if mstd(i) >= thr_std_hi && mvel(i) >= thr_vel_hi && ...
       dSTD(i) >= min_slope_std && dVEL(i) >= min_slope_vel
        i_end = i + hold_N - 1;
        if i_end <= end_i && ...
           all(mstd(i:i_end) >= thr_std_lo) && all(mvel(i:i_end) >= thr_vel_lo)
            idx_ajustado = min(i + guard_N, N);
            found = true; break;
        end
    end
    i = i + 1;
end

% Fallback (favorece inicios más tardíos)
if ~found
    ventana_var = max(3, round(0.20*fs));
    mejor_score = inf;
    for k2 = start_i : min(end_i, N-ventana_var)
        seg = COPx_det(k2:k2+ventana_var-1);
        score = var(seg) + 0.02 * (k2 - start_i);
        if score < mejor_score
            mejor_score = score; idx_ajustado = k2;
        end
    end
end
end

function idx = parse_trial_indices(selection, n)
selection = strtrim(selection);
if isempty(selection)
    idx = 1:n;
    return
end
if startsWith(selection,'[') && endsWith(selection,']')
    selection = strtrim(selection(2:end-1));
end
selection = regexprep(selection, '\s*:\s*', ':');
tokens = regexp(selection, '[,;\s]+', 'split');
idx = [];
for k = 1:numel(tokens)
    fields = regexp(tokens{k}, '^(\d+)(?::(\d+))?$', 'tokens', 'once');
    assert(~isempty(fields), 'Use índices enteros y rangos simples como 3:7.');
    a = str2double(fields{1});
    if numel(fields) > 1
        b = str2double(fields{2});
        assert(isfinite(a) && isfinite(b) && a>=1 && b<=n && a<=b, ...
            'El rango de ensayos está fuera de los límites.');
        idx = [idx, a:b]; %#ok<AGROW>
    else
        assert(isfinite(a) && a>=1 && a<=n, 'El índice de ensayo está fuera de los límites.');
        idx = [idx, a]; %#ok<AGROW>
    end
end
idx = unique(idx);
end
