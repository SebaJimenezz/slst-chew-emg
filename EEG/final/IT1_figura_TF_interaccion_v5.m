% Mapa de interacción y distribución de la máscara (`fig:tf_roi`, a–b).
% Study inputs and generated outputs are not distributed with this code.

clear; clc;
eegRoot = slst_path('eeg');
finalRoot = fullfile(eegRoot,'final');
permutationFile = fullfile(finalRoot,'03_resultados','semg', ...
    'tiempo_frecuencia','permutation_cluster_markerlocked', ...
    'historico_t18_mc5_np5000', ...
    'TF_cluster_permutation_canonical_t18_mc5_np5000.mat');
mapFile = fullfile(finalRoot,'03_resultados','semg', ...
    'tiempo_frecuencia','mapas_markerlocked_canonicos', ...
    'tf_emg_final_morlet_canonical_markerlocked.mat');
runFolder = ['separadas_Chew_NoChew_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))];
outputDir = fullfile(finalRoot,'Iteracion_1','03_figuras', ...
    'TF_interaccion_v5',runFolder);
outputBase = 'Fig_TA_interaction_v5';

assert(exist(permutationFile,'file') == 2,'Falta %s',permutationFile);
assert(exist(mapFile,'file') == 2,'Falta %s',mapFile);
P = load(permutationFile,'results','ClusterSummary');
M = load(mapFile,'tf_emg_final');
tfData = M.tf_emg_final;
res = P.results.TA.between;
S = P.ClusterSummary;
S.Muscle = string(S.Muscle);
S.TestType = string(S.TestType);
S.GroupOrDirection = string(S.GroupOrDirection);
S.ClusterSign = string(S.ClusterSign);
row = S(S.Muscle == "TA" & S.TestType == "between" & ...
    S.GroupOrDirection == "anestesia-placebo" & ...
    S.SignificantBilateralFWER,:);
assert(height(row) == 1, ...
    'Se esperaba un solo cluster TA entre grupos en el archivo original.');
row = row(1,:);
if row.ClusterSign == "positive"
    pixels = res.clustersPos{row.ClusterNumber};
else
    pixels = res.clustersNeg{row.ClusterNumber};
end
clusterMask = false(size(res.tReal));
clusterMask(pixels) = true;
pFWER = double(row.pBilateralFWER);
edges_s = [double(row.MinimumTime_s),double(row.MaximumTime_s)];
assert(all(abs(edges_s-[0.948 1.734]) < 0.02), ...
    'El cluster temporal no corresponde al de la figura original.');
envelopeHz = [20 200];
insideEnvelope = res.frex >= envelopeHz(1) & res.frex <= envelopeHz(2);
covered = clusterMask & repmat(insideEnvelope(:),1,numel(res.times));
assert(sum(covered(:)) == sum(clusterMask(:)), ...
    'La ventana de frecuencias debe contener el cluster completo.');

[effectMap,frex,times] = localBetweenEffect(tfData,res);
timeWindow = [-0.12 2.0];
showTime = times >= timeWindow(1) & times <= timeWindow(2);
showTimes = times(showTime);
showEffect = effectMap(:,showTime);
showMask = localMapMask(clusterMask,res.frex,res.times,frex,showTimes);
expected = sum(clusterMask(:,res.times >= timeWindow(1) & ...
    res.times <= timeWindow(2)),'all');
assert(sum(showMask(:)) == expected, ...
    'La mascara exacta no se pudo trasladar al mapa completo.');

onset_s = localMedianOnset(tfData);

clusterValues = showEffect(showMask);
clusterValues = clusterValues(isfinite(clusterValues));
assert(~isempty(clusterValues),'No hay valores finitos dentro del cluster.');
minClusterDB = min(clusterValues);
maxClusterDB = max(clusterValues);
maxAbsClusterDB = max(abs([minClusterDB maxClusterDB]));
fprintf('Delta-Delta dentro del cluster: minimo = %.4f dB; maximo = %.4f dB.\n', ...
    minClusterDB,maxClusterDB);
if maxAbsClusterDB > 6
    colorLimitDB = 2*ceil(maxAbsClusterDB/2);
    climDB = [-colorLimitDB colorLimitDB];
    fprintf(2,['AVISO: el cluster supera +/-6 dB. Escala usada: ' ...
        '[%.0f %.0f] dB. Usa la misma escala en la figura por grupo.\n'], ...
        climDB(1),climDB(2));
else
    climDB = [-6 6];
    fprintf('Escala usada: [-6 6] dB; no requiere cambio en la figura por grupo.\n');
end

bandLimits = [20 40;40 80;80 120;120 200];
bandLabels = {'20–40 Hz','40–80 Hz','80–120 Hz','120–200 Hz'};
nBands = size(bandLimits,1);
pixelCount = zeros(nBands,1);
for ib=1:nBands
    if ib<nBands
        selectedFrex = res.frex>=bandLimits(ib,1) & ...
            res.frex<bandLimits(ib,2);
    else
        selectedFrex = res.frex>=bandLimits(ib,1) & ...
            res.frex<=bandLimits(ib,2);
    end
    pixelCount(ib) = sum(clusterMask(selectedFrex,:),'all');
end
assert(sum(pixelCount)==sum(clusterMask(:)) && all(pixelCount>0), ...
    'Las cuatro bandas no particionan el cluster exacto.');
sharePct = 100*pixelCount/sum(pixelCount);
assert(abs(sum(sharePct)-100)<1e-10, ...
    'Los porcentajes por banda no suman 100%.');
BandSummary = table(string(bandLabels(:)),pixelCount,sharePct, ...
    'VariableNames',{'Band','NClusterPixels','ShareOfClusterPixelsPct'});

fontName = 'Arial';
axisColor = [0.15 0.15 0.15];
onsetColor = [0.3 0.3 0.3];
if ~exist(outputDir,'dir'); mkdir(outputDir); end
mapBase = [outputBase '_map_Chew_NoChew'];
bandsBase = [outputBase '_cluster_distribution'];
outputMapPNG = fullfile(outputDir,[mapBase '.png']);
outputMapPDF = fullfile(outputDir,[mapBase '.pdf']);
outputMapFIG = fullfile(outputDir,[mapBase '.fig']);
outputBandsPNG = fullfile(outputDir,[bandsBase '.png']);
outputBandsPDF = fullfile(outputDir,[bandsBase '.pdf']);
outputBandsFIG = fullfile(outputDir,[bandsBase '.fig']);
outputTXT = fullfile(outputDir,[outputBase '_info.txt']);
captionTXT = fullfile(outputDir,[outputBase '_caption_draft.txt']);
outputCSV = fullfile(outputDir,[outputBase '_band_summary.csv']);

figMap = figure('Color','w','Units','pixels','Position',[40 40 1700 1050], ...
    'Name','TA TF: Anesthesia - Placebo, Chew - No-chew','NumberTitle','off');
mapPosition = [0.11 0.14 0.72 0.76];
ax = axes(figMap,'Position',mapPosition);

magnitude = min(abs(showEffect)/max(abs(climDB)),1);
grayIntensity = 0.95-0.20*magnitude;
grayRGB = repmat(grayIntensity,1,1,3);
image(ax,'XData',[showTimes(1) showTimes(end)], ...
    'YData',[frex(1) frex(end)],'CData',grayRGB);
axis(ax,'xy'); hold(ax,'on');

colorLayer = imagesc(ax,showTimes,frex,showEffect);
colorLayer.AlphaData = double(showMask);
colorLayer.HitTest = 'off';
clim(ax,climDB);
cmap = localBlueWhiteRed(256);
colormap(ax,cmap);
xlim(ax,timeWindow); ylim(ax,[20 200]);

contour(ax,res.times,res.frex,double(clusterMask),[0.5 0.5], ...
    'LineColor','k','LineWidth',1.55, ...
    'HandleVisibility','off');

xline(ax,0,'-','Color',axisColor,'LineWidth',1.55, ...
    'HandleVisibility','off');
xline(ax,onset_s,'--','Color',onsetColor,'LineWidth',1.9, ...
    'HandleVisibility','off');
text(ax,0,103,'Instr.','Rotation',90, ...
    'HorizontalAlignment','center','VerticalAlignment','bottom', ...
    'FontName',fontName,'FontSize',15,'FontWeight','bold', ...
    'Color',axisColor,'BackgroundColor','w','Margin',1);
text(ax,onset_s,130,'SLST onset', ...
    'Rotation',90,'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom','FontName',fontName, ...
    'FontSize',15,'FontWeight','bold','Color',onsetColor, ...
    'BackgroundColor','w','Margin',1);

ax.FontName = fontName;
ax.FontSize = 17;
ax.LineWidth = 1.2;
ax.TickDir = 'out';
ax.Layer = 'top';
ax.Box = 'on';
ticks = [0 0.5 0.94 1.73];
tickLabels = {'0','0.5','0.94','1.73'};
xticks(ax,ticks);
xticklabels(ax,tickLabels);
yticks(ax,[20 40 80 120 160 200]);
xlabel(ax,'Time from instruction (s)','FontName',fontName, ...
    'FontSize',20,'FontWeight','bold');
ylabel(ax,'Frequency (Hz)','FontName',fontName, ...
    'FontSize',20,'FontWeight','bold');
title(ax,'Anesthesia − Placebo (Chew − No-chew)', ...
    'FontName',fontName,'FontSize',21,'FontWeight','bold');
cb = colorbar(ax);
cb.Units = 'normalized';
cb.Position = [0.86 0.14 0.025 0.76];
ax.Position = mapPosition;
cb.Label.String = 'TA ΔΔ power (dB)';
cb.Label.Interpreter = 'none';
cb.Label.FontName = fontName;
cb.Label.FontSize = 17;
cb.FontName = fontName;
cb.FontSize = 15;

redHalf = cmap(floor(size(cmap,1)/2)+1:end,:);
redRows = 1+round(linspace(0.50,1.00,nBands)*(size(redHalf,1)-1));
bandColors = redHalf(redRows,:);
figBands = figure('Color','w','Units','pixels','Position',[100 70 1450 1050], ...
    'Name','TA TF: cluster pixels by frequency band','NumberTitle','off');
bx = axes(figBands,'Position',[0.22 0.14 0.70 0.76]);
bars = barh(bx,(1:nBands)',sharePct,0.60, ...
    'FaceColor','flat','EdgeColor','none');
bars.CData = bandColors;
hold(bx,'on');
for ib=1:nBands
    text(bx,sharePct(ib)+0.5,ib,sprintf('%.1f%%',sharePct(ib)), ...
        'VerticalAlignment','middle','HorizontalAlignment','left', ...
        'FontName',fontName,'FontSize',15,'FontWeight','normal', ...
        'Color',[0.2 0.2 0.2],'Clipping','off');
end
bx.YDir='normal';
bx.FontName=fontName; bx.FontSize=17; bx.LineWidth=1.2;
bx.TickDir='out'; bx.Box='off';
grid(bx,'off');
yticks(bx,1:nBands); yticklabels(bx,bandLabels);
ylim(bx,[0.5 4.5]); xlim(bx,[0 40]);
xticks(bx,0:10:40);
xlabel(bx,'Cluster pixels (%)', ...
    'FontName',fontName,'FontSize',18,'FontWeight','bold');

drawnow;
try, ax.Toolbar.Visible = 'off'; catch, end
try, bx.Toolbar.Visible = 'off'; catch, end
localExportAsDisplayed(figMap,outputMapPNG,outputMapPDF);
localExportAsDisplayed(figBands,outputBandsPNG,outputBandsPDF);
savefig(figMap,outputMapFIG);
savefig(figBands,outputBandsFIG);
writetable(BandSummary,outputCSV);

fid = fopen(outputTXT,'w');
assert(fid ~= -1,'No se pudo escribir el registro.');
fprintf(fid,'IT1 TF: mapa de interaccion y distribucion por banda, figuras separadas\n');
fprintf(fid,'Contraste: (Chew - No-chew) anestesia menos (Chew - No-chew) placebo\n');
fprintf(fid,'Fuente de permutaciones: %s\n',permutationFile);
fprintf(fid,'P FWER original, 5000 permutaciones: %.8f\n',pFWER);
fprintf(fid,'Sensibilidad ya realizada, 10000 permutaciones: 0.05119488\n');
fprintf(fid,'Limites exactos del cluster: %.3f-%.3f s\n',edges_s);
fprintf(fid,'Ventana de la mascara: %.3f-%.3f s; %.0f-%.0f Hz\n', ...
    edges_s(1),edges_s(2),envelopeHz(1),envelopeHz(2));
fprintf(fid,'Contorno: mascara exacta; sin rectangulo ni barra temporal\n');
fprintf(fid,'Rango Delta-Delta dentro del cluster: %.4f a %.4f dB\n', ...
    minClusterDB,maxClusterDB);
fprintf(fid,'Escala cromatica: %.0f a %.0f dB; eje temporal: %.2f a %.2f s\n', ...
    climDB(1),climDB(2),timeWindow);
fprintf(fid,'Distribucion por banda: proporcion descriptiva de los pixeles de la mascara\n');
fprintf(fid,'No se recalcularon pruebas ni se modificaron los datos\n');
fclose(fid);

fid = fopen(captionTXT,'w');
assert(fid ~= -1,'No se pudo escribir el borrador de caption.');
fprintf(fid,['Between-group difference in tibialis anterior time-frequency ' ...
    'power modulation, calculated as (Chew - No-chew) in anesthesia minus (Chew - No-chew) ' ...
    'in placebo. Only the exact cluster mask is shown in blue-white-red; ' ...
    'the remaining contrast map is displayed in grayscale. The thin ' ...
    'contour follows the exact cluster mask; no bounding rectangle or ' ...
    'temporal bar is displayed. The x-axis labels use approximate ' ...
    'two-decimal time markers. ' ...
    'The cluster extended from %.3f to %.3f s after instruction and ' ...
    'from %.0f to %.0f Hz ' ...
    '(original 5000-permutation P_FWER = %.4f). The dark-gray dashed line ' ...
    'marks the median SLST onset. The separate band-distribution figure shows the percentage ' ...
    'of exact-cluster pixels in each non-overlapping frequency band; ' ...
    'these percentages sum to 100%% and are descriptive, not tests ' ...
    'of band-specific significance.\n'], ...
    edges_s(1),edges_s(2),double(row.MinimumFrequency_Hz), ...
    double(row.MaximumFrequency_Hz),pFWER);
fclose(fid);

fprintf('\n=== IT1 TF: MAPA Y DISTRIBUCION EN FIGURAS SEPARADAS ===\n');
fprintf('Cluster exacto: %.3f-%.3f s | P_FWER=%.6f\n',edges_s,pFWER);
fprintf('Mapa PDF: %s\nMapa PNG: %s\nMapa FIG: %s\n',outputMapPDF,outputMapPNG,outputMapFIG);
fprintf('Distribucion PDF: %s\nDistribucion PNG: %s\nDistribucion FIG: %s\n', ...
    outputBandsPDF,outputBandsPNG,outputBandsFIG);
fprintf('Bandas: %s\n',outputCSV);

function localExportAsDisplayed(fig,pngFile,pdfFile)
figure(fig);
drawnow;
frame = getframe(fig);
rgb = frame.cdata;
assert(~isempty(rgb) && size(rgb,3)==3, ...
    'No se pudo capturar la figura visible para exportarla.');
imwrite(rgb,pngFile);

printWidthCm = 18.3;
printHeightCm = printWidthCm*size(rgb,1)/size(rgb,2);
pdfFig = figure('Visible','off','Color','white', ...
    'Units','centimeters', ...
    'Position',[1 1 printWidthCm printHeightCm]);
pdfAx = axes('Parent',pdfFig,'Units','normalized', ...
    'Position',[0 0 1 1]);
image(pdfAx,rgb);
axis(pdfAx,'image');
axis(pdfAx,'off');
set(pdfAx,'Units','normalized','Position',[0 0 1 1]);
exportgraphics(pdfAx,pdfFile, ...
    'ContentType','image','Resolution',300, ...
    'Width',printWidthCm,'Height',printHeightCm, ...
    'Units','centimeters','Padding',0, ...
    'BackgroundColor','white');
close(pdfFig);
fprintf('PDF preparado para impresion: %.1f x %.1f cm.\n', ...
    printWidthCm,printHeightCm);
end

function [effectMap,frex,times] = localBetweenEffect(tfData,res)
muscle = 'TA';
allGroups = {res.subjectsAnesthesia,res.subjectsPlacebo};
groupMean = cell(1,2);
for ig = 1:2
    subjects = allGroups{ig};
    maps = [];
    for isub = 1:numel(subjects)
        subject = subjects{isub};
        d = double(tfData.(subject).B3.(muscle).tf_dB) - ...
            double(tfData.(subject).B2.(muscle).tf_dB);
        if isempty(maps)
            maps = zeros([size(d),numel(subjects)]);
        end
        maps(:,:,isub) = d;
    end
    groupMean{ig} = mean(maps,3,'omitnan');
end
effectMap = groupMean{1}-groupMean{2};
reference = tfData.(res.subjectsAnesthesia{1}).B1.TA;
frex = double(reference.frex(:)');
times = double(reference.times(:)');
end

function displayMask = localMapMask(mask,roiFrex,roiTimes,frex,times)
displayMask = false(numel(frex),numel(times));
fTolerance = max(eps,0.51*median(diff(frex)));
tTolerance = max(eps,0.51*median(diff(times)));
for fi = 1:numel(roiFrex)
    [fDistance,fTarget] = min(abs(frex-roiFrex(fi)));
    if fDistance > fTolerance; continue; end
    for ti = 1:numel(roiTimes)
        if ~mask(fi,ti); continue; end
        [tDistance,tTarget] = min(abs(times-roiTimes(ti)));
        if tDistance <= tTolerance
            displayMask(fTarget,tTarget) = true;
        end
    end
end
end

function onset = localMedianOnset(tfData)
subjects = slst_tf_participant_keys(tfData, {'B2','B3'});
values = [];
for isub = 1:numel(subjects)
    for block = {'B2','B3'}
        S = tfData.(subjects{isub}).(block{1}).TA;
        values = [values double(S.slst_rel_times(:)')]; %#ok<AGROW>
    end
end
onset = median(values,'omitnan');
end

function cmap = localBlueWhiteRed(n)
half = floor(n/2);
blue = [linspace(0.10,1,half)',linspace(0.25,1,half)',ones(half,1)];
redCount = n-half;
red = [ones(redCount,1),linspace(1,0.20,redCount)', ...
    linspace(1,0.10,redCount)'];
cmap = [blue;red];
end
