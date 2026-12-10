% Extrae cambios de los mapas por banda; alimenta la comparación por grupos.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

fprintf('\n=== PASO EMG TF 06: ROI PERMUTATION Y BANDAS ===\n');

eegRoot = slst_path('eeg');
finalRoot = fullfile(eegRoot,'final');

resultDir = fullfile(finalRoot,'03_resultados','semg', ...
    'tiempo_frecuencia','permutation_cluster_markerlocked', ...
    'historico_t18_mc5_np5000');
resultFile = fullfile(resultDir, ...
    'TF_cluster_permutation_canonical_t18_mc5_np5000.mat');
mapFile = fullfile(finalRoot,'03_resultados','semg', ...
    'tiempo_frecuencia','mapas_markerlocked_canonicos', ...
    'tf_emg_final_morlet_canonical_markerlocked.mat');

publicationDir = fullfile(finalRoot,'07_figuras_publicacion','semg', ...
    'tiempo_frecuencia');
traceDir = fullfile(resultDir,'figuras_publicacion');
if ~exist(publicationDir,'dir'); mkdir(publicationDir); end
if ~exist(traceDir,'dir'); mkdir(traceDir); end

roiBaseName = 'Figura_TF_01_TA_ROI_permutation';
bandBaseName = 'Figura_TF_02_TA_ROI_power_change_by_band';

roiPNG = fullfile(publicationDir,[roiBaseName '.png']);
roiPDF = fullfile(publicationDir,[roiBaseName '.pdf']);
roiFIG = fullfile(publicationDir,[roiBaseName '.fig']);

bandPNG = fullfile(publicationDir,[bandBaseName '.png']);
bandPDF = fullfile(publicationDir,[bandBaseName '.pdf']);
bandFIG = fullfile(publicationDir,[bandBaseName '.fig']);

subjectCSV = fullfile(resultDir, ...
    'TF_TA_permutation_ROI_relative_power_subject_band.csv');
summaryCSV = fullfile(resultDir, ...
    'TF_TA_permutation_ROI_relative_power_group_band_summary.csv');
infoTXT = fullfile(publicationDir, ...
    'Figura_TF_ROI_permutation_and_bands_info.txt');

assert(exist(resultFile,'file') == 2,'Falta: %s',resultFile);
assert(exist(mapFile,'file') == 2,'Falta: %s',mapFile);

P = load(resultFile,'results','ClusterSummary','Parameters');
M = load(mapFile,'tf_emg_final');
tfData = M.tf_emg_final;
res = P.results.TA.between;
summary = P.ClusterSummary;

summary.Muscle = string(summary.Muscle);
summary.TestType = string(summary.TestType);
summary.GroupOrDirection = string(summary.GroupOrDirection);
summary.ClusterSign = string(summary.ClusterSign);

mainRows = summary(summary.Muscle == "TA" & ...
    summary.TestType == "between" & ...
    summary.GroupOrDirection == "anestesia-placebo" & ...
    summary.SignificantBilateralFWER,:);
assert(height(mainRows) == 1,'Se esperaba un unico cluster bilateral TA between.');
mainRow = mainRows(1,:);
clusterNumber = mainRow.ClusterNumber;

if mainRow.ClusterSign == "positive"
    roiPixels = res.clustersPos{clusterNumber};
else
    roiPixels = res.clustersNeg{clusterNumber};
end
roiMask = false(size(res.tReal));
roiMask(roiPixels) = true;

roiTime_s = [mainRow.MinimumTime_s mainRow.MaximumTime_s];
roiFrequency_Hz = [mainRow.MinimumFrequency_Hz mainRow.MaximumFrequency_Hz];
[~,peakLocalIndex] = max(double(res.tReal(roiPixels)));
peakPixel = roiPixels(peakLocalIndex);
[peakFrequencyIndex,peakTimeIndex] = ind2sub(size(roiMask),peakPixel);
peakFrequency_Hz = res.frex(peakFrequencyIndex);
peakTime_ms = res.times(peakTimeIndex)*1000;

candidateUpperFrequency_Hz = [120 140 160 180 200];
targetCoveragePct = 90;
envelopeLowerFrequency_Hz = 20;
envelopeUpperFrequency_Hz = 200;
envelopeCoveragePct = 100;
for candidate = candidateUpperFrequency_Hz
    frequencyInside = res.frex >= envelopeLowerFrequency_Hz & ...
        res.frex <= candidate;
    timeInside = res.times >= roiTime_s(1) & res.times <= roiTime_s(2);
    candidateMask = frequencyInside(:) & timeInside(:)';
    candidateCoverage = 100*sum(roiMask(:) & candidateMask(:))/sum(roiMask(:));
    if candidateCoverage >= targetCoveragePct
        envelopeUpperFrequency_Hz = candidate;
        envelopeCoveragePct = candidateCoverage;
        break;
    end
end
assert(envelopeCoveragePct >= targetCoveragePct, ...
    'No fue posible construir una envolvente con la cobertura solicitada.');

[effectMap,fullFrex,fullTimes] = localBetweenEffectFull(tfData,res,'TA');
fullTimes_ms = fullTimes*1000;
displayRange_ms = [-400 3000];
displayMask = fullTimes_ms >= displayRange_ms(1) & ...
    fullTimes_ms <= displayRange_ms(2);
displayEffect = effectMap(:,displayMask);
displayTimes_ms = fullTimes_ms(displayMask);

displayEnvelopeFrequencyMask = fullFrex >= envelopeLowerFrequency_Hz & ...
    fullFrex <= envelopeUpperFrequency_Hz;
displayEnvelopeTimeMask = displayTimes_ms >= roiTime_s(1)*1000 & ...
    displayTimes_ms <= roiTime_s(2)*1000;
displayEnvelopeMask = displayEnvelopeFrequencyMask(:) & ...
    displayEnvelopeTimeMask(:)';

onsets_ms = localCollectOnsets(tfData,'TA')*1000;
onsetMedian_ms = median(onsets_ms,'omitnan');
onsetP25_ms = localPercentile(onsets_ms,25);
onsetP75_ms = localPercentile(onsets_ms,75);

absoluteValues = abs(displayEffect(isfinite(displayEffect)));
colorLimit = ceil(localPercentile(absoluteValues,99.5)*2)/2;
if ~isfinite(colorLimit) || colorLimit <= 0; colorLimit = 1; end

figROI = figure('Color','w','Position',[80 80 1800 900]);
ax = axes(figROI);
colorMap = localBlueWhiteRed(256);
displayRGB = localROIColorComposite(displayEffect,displayEnvelopeMask, ...
    colorLimit,colorMap);
image(ax,'XData',[displayTimes_ms(1) displayTimes_ms(end)], ...
    'YData',[fullFrex(1) fullFrex(end)],'CData',displayRGB);
axis(ax,'xy'); hold(ax,'on');
xlim(ax,displayRange_ms); ylim(ax,[20 200]);
clim(ax,[-colorLimit colorLimit]);
colormap(figROI,colorMap);

patch(ax,[onsetP25_ms onsetP75_ms onsetP75_ms onsetP25_ms], ...
    [20 20 200 200],[0.75 0.05 0.05], ...
    'FaceAlpha',0.035,'EdgeColor','none','HandleVisibility','off');

xline(ax,0,'-','Instruction','Color',[0.68 0.00 0.03], ...
    'LineWidth',2.8,'FontSize',18,'FontWeight','bold', ...
    'LabelVerticalAlignment','bottom','HandleVisibility','off');
xline(ax,onsetMedian_ms,'--','SLST onset', ...
    'Color',[0.82 0.05 0.05],'LineWidth',2.8,'FontSize',18, ...
    'FontWeight','bold','LabelVerticalAlignment','bottom', ...
    'HandleVisibility','off');

rectangle(ax,'Position',[roiTime_s(1)*1000 envelopeLowerFrequency_Hz ...
    diff(roiTime_s)*1000 ...
    envelopeUpperFrequency_Hz-envelopeLowerFrequency_Hz], ...
    'EdgeColor',[0 0 0],'LineWidth',2.2,'LineStyle','-');

text(ax,roiTime_s(1)*1000,envelopeUpperFrequency_Hz+3, ...
    sprintf('%.0f ms',roiTime_s(1)*1000), ...
    'HorizontalAlignment','left','VerticalAlignment','bottom', ...
    'FontSize',17,'FontWeight','bold','Color',[0 0 0], ...
    'BackgroundColor',[1 1 1],'Margin',2,'Clipping','on');
text(ax,roiTime_s(2)*1000,envelopeUpperFrequency_Hz+3, ...
    sprintf('%.0f ms',roiTime_s(2)*1000), ...
    'HorizontalAlignment','right','VerticalAlignment','bottom', ...
    'FontSize',17,'FontWeight','bold','Color',[0 0 0], ...
    'BackgroundColor',[1 1 1],'Margin',2,'Clipping','on');

ax.FontSize = 20; ax.LineWidth = 1.5; ax.Layer = 'top';
ax.Box = 'on'; ax.TickDir = 'out';
xticks(ax,[-400 0 500 1000 1500 2000 2500 3000]);
yticks(ax,20:20:200); grid(ax,'off');
xlabel(ax,'Time from instruction (ms)','FontSize',22,'FontWeight','bold');
ylabel(ax,'Frequency (Hz)','FontSize',22,'FontWeight','bold');
title(ax,'TA time–frequency permutation ROI', ...
    'FontSize',26,'FontWeight','bold');
cb = colorbar(ax);
cb.Label.String = 'Group contrast (dB)';
cb.Label.FontSize = 21; cb.FontSize = 18;

exportgraphics(figROI,roiPNG,'Resolution',350);
exportgraphics(figROI,roiPDF,'ContentType','image','Resolution',350);
savefig(figROI,roiFIG);

copyfile(roiPNG,fullfile(traceDir,[roiBaseName '.png']),'f');
copyfile(roiPDF,fullfile(traceDir,[roiBaseName '.pdf']),'f');
copyfile(roiFIG,fullfile(traceDir,[roiBaseName '.fig']),'f');

bandNames = ["20–40 Hz","40–80 Hz","80–120 Hz","120–200 Hz"];
bandLimits = [20 40; 40 80; 80 120; 120 200];
nBands = size(bandLimits,1);
bandPixelMasks = cell(nBands,1);
areaPct = zeros(nBands,1);

for ib = 1:nBands
    if ib < nBands
        frequencyMask = res.frex >= bandLimits(ib,1) & ...
            res.frex < bandLimits(ib,2);
    else
        frequencyMask = res.frex >= bandLimits(ib,1) & ...
            res.frex <= bandLimits(ib,2);
    end
    bandMask = repmat(frequencyMask(:),1,numel(res.times));
    bandPixelMasks{ib} = roiMask & bandMask;
    areaPct(ib) = 100*sum(bandPixelMasks{ib}(:))/sum(roiMask(:));
end
assert(abs(sum(areaPct)-100) < 1e-8, ...
    'Las bandas no particionan completamente la mascara C29.');

subjects = [res.subjectsAnesthesia(:);res.subjectsPlacebo(:)];
groups = [repmat("anestesia",numel(res.subjectsAnesthesia),1); ...
    repmat("placebo",numel(res.subjectsPlacebo),1)];

subjectRows = cell(numel(subjects)*nBands,9);
rowIndex = 0;
for isub = 1:numel(subjects)
    subject = subjects{isub};
    deltaFull = double(tfData.(subject).B3.TA.tf_dB) - ...
        double(tfData.(subject).B2.TA.tf_dB);
    reference = tfData.(subject).B1.TA;
    frequencyMask = reference.frex >= 20 & reference.frex <= 200;
    timeMask = reference.times >= 0 & reference.times <= 4;
    deltaSearch = deltaFull(frequencyMask,timeMask);
    assert(isequal(size(deltaSearch),size(roiMask)), ...
        '%s: dimensiones incompatibles con C29.',subject);

    for ib = 1:nBands
        meanDelta_dB = mean(deltaSearch(bandPixelMasks{ib}),'omitnan');
        relativePowerPct = 100*10.^(meanDelta_dB/10);
        percentPowerChange = relativePowerPct-100;
        rowIndex = rowIndex+1;
        subjectRows(rowIndex,:) = {string(subject),groups(isub), ...
            bandNames(ib),bandLimits(ib,1),bandLimits(ib,2), ...
            sum(bandPixelMasks{ib}(:)),meanDelta_dB,relativePowerPct, ...
            percentPowerChange};
    end
end

BandSubject = cell2table(subjectRows,'VariableNames',{ ...
    'Subject','Group','Band','MinimumFrequency_Hz','MaximumFrequency_Hz', ...
    'NROIPixels','MeanB3minusB2_dB','RelativePowerPct_B3vsB2', ...
    'PercentPowerChange_B3vsB2'});
BandSubject.Subject = string(BandSubject.Subject);
BandSubject.Group = string(BandSubject.Group);
BandSubject.Band = string(BandSubject.Band);
writetable(BandSubject,subjectCSV);

groupNames = ["placebo","anestesia"];
summaryRows = cell(nBands*2,14);
rowIndex = 0;
for ib = 1:nBands
    for ig = 1:2
        values = BandSubject.RelativePowerPct_B3vsB2( ...
            BandSubject.Band == bandNames(ib) & ...
            BandSubject.Group == groupNames(ig));
        values = values(isfinite(values));
        n = numel(values);
        groupMean = mean(values,'omitnan');
        groupSD = std(values,0,'omitnan');
        groupMedian = median(values,'omitnan');
        q25 = localPercentile(values,25);
        q75 = localPercentile(values,75);
        rowIndex = rowIndex+1;
        summaryRows(rowIndex,:) = {bandNames(ib),groupNames(ig),n, ...
            groupMean,groupSD,groupMedian,q25,q75,min(values),max(values), ...
            sum(values>1000),mean(values>1000)*100,areaPct(ib), ...
            mean(values-100,'omitnan')};
    end
end

BandSummary = cell2table(summaryRows,'VariableNames',{ ...
    'Band','Group','NSubjects','MeanRelativePowerPct','SDRelativePowerPct', ...
    'MedianRelativePowerPct','P25RelativePowerPct','P75RelativePowerPct', ...
    'MinimumRelativePowerPct','MaximumRelativePowerPct','NAbove1000Pct', ...
    'PercentSubjectsAbove1000Pct','PercentOfROIArea', ...
    'MeanPercentPowerChange'});
BandSummary.Band = string(BandSummary.Band);
BandSummary.Group = string(BandSummary.Group);
writetable(BandSummary,summaryCSV);

figBands = figure('Color','w','Position',[100 100 1800 820]);
layout = tiledlayout(1,2,'TileSpacing','loose','Padding','compact');

ax1 = nexttile(layout);
bandBar = barh(ax1,1:nBands,areaPct,0.64,'FaceColor','flat', ...
    'EdgeColor','none');
bandBar.CData = [0.72 0.72 0.72; 0.28 0.28 0.28; ...
    0.50 0.50 0.50; 0.82 0.82 0.82];
hold(ax1,'on');
yticks(ax1,1:nBands); yticklabels(ax1,bandNames);
set(ax1,'YDir','reverse');
xlabel(ax1,'Share of significant ROI (%)','FontWeight','bold','FontSize',21);
title(ax1,'ROI frequency distribution','FontWeight','bold','FontSize',22);
xlim(ax1,[0 max(areaPct)+3]);
grid(ax1,'off');
ax1.FontSize=20; ax1.LineWidth=1.5; ax1.Box='off';
ax1.TickDir='out'; ax1.TickLength=[0.012 0.012];

ax2 = nexttile(layout);
hold(ax2,'on');
style.placebo = [0.85 0.60 0.15];
style.anesthesia = [0.25 0.60 0.80];
groupColors = [style.placebo;style.anesthesia];
offsets = [-0.18 0.18];
boxWidth = 0.27;
for ig = 1:2
    for ib = 1:nBands
        values = BandSubject.PercentPowerChange_B3vsB2( ...
            BandSubject.Band == bandNames(ib) & ...
            BandSubject.Group == groupNames(ig));
        values = values(isfinite(values));
        xPosition = ib+offsets(ig);
        boxObject = boxchart(ax2,repmat(xPosition,size(values)),values, ...
            'BoxWidth',boxWidth,'MarkerStyle','none', ...
            'BoxFaceColor',groupColors(ig,:), ...
            'WhiskerLineColor',groupColors(ig,:));
        boxObject.BoxFaceAlpha = 0.40;
        boxObject.LineWidth = 2.1;
    end
end
yline(ax2,0,'--','Color',[0.55 0.08 0.08], ...
    'LineWidth',2.0,'HandleVisibility','off');
xticks(ax2,1:nBands); xticklabels(ax2,bandNames); xtickangle(ax2,0);
ylabel(ax2,'Power change from B2 (%)','FontWeight','bold','FontSize',21);
title(ax2,'Power change within ROI','FontWeight','bold','FontSize',22);
legendHandles = gobjects(1,2);
legendHandles(1) = plot(ax2,nan,nan,'s','MarkerSize',11, ...
    'MarkerFaceColor',style.placebo,'MarkerEdgeColor','none');
legendHandles(2) = plot(ax2,nan,nan,'s','MarkerSize',11, ...
    'MarkerFaceColor',style.anesthesia,'MarkerEdgeColor','none');
legend(ax2,legendHandles,{'Placebo','Anesthesia'},'Location','northeast', ...
    'Box','off','FontSize',19);
ylim(ax2,[-100 850]); yticks(ax2,-100:100:800);
grid(ax2,'off'); ax2.FontSize=20;
ax2.LineWidth=1.5; ax2.Box='off';
ax2.TickDir='out'; ax2.TickLength=[0.012 0.012];

title(layout,'TA spectral modulation', ...
    'FontSize',26,'FontWeight','bold');

exportgraphics(figBands,bandPNG,'Resolution',350);
exportgraphics(figBands,bandPDF,'ContentType','image','Resolution',350);
savefig(figBands,bandFIG);

copyfile(bandPNG,fullfile(traceDir,[bandBaseName '.png']),'f');
copyfile(bandPDF,fullfile(traceDir,[bandBaseName '.pdf']),'f');
copyfile(bandFIG,fullfile(traceDir,[bandBaseName '.fig']),'f');

fid = fopen(infoTXT,'w');
assert(fid ~= -1,'No se pudo crear el registro.');
fprintf(fid,'Identificador interno: cluster %d, TA between\n',clusterNumber);
fprintf(fid,'Etiqueta visible: Permutation ROI\n');
fprintf(fid,'p bilateral FWER: %.6f\n', ...
    mainRow.pBilateralFWER);
fprintf(fid,'ROI temporal: %.0f-%.0f ms\n', ...
    roiTime_s(1)*1000,roiTime_s(2)*1000);
fprintf(fid,'ROI frecuencial: %.0f-%.0f Hz\n', ...
    roiFrequency_Hz(1),roiFrequency_Hz(2));
fprintf(fid,'Pico del cluster exacto: %.0f Hz a %.0f ms\n', ...
    peakFrequency_Hz,peakTime_ms);
fprintf(fid,'Envolvente visual rectangular: %.0f-%.0f ms x %.0f-%.0f Hz\n', ...
    roiTime_s(1)*1000,roiTime_s(2)*1000, ...
    envelopeLowerFrequency_Hz,envelopeUpperFrequency_Hz);
fprintf(fid,'Cobertura de mascara exacta por envolvente: %.3f%%\n', ...
    envelopeCoveragePct);
fprintf(fid,['La envolvente es solo descriptiva; p_FWER y extracciones ' ...
    'corresponden a la mascara exacta.\n']);
fprintf(fid,'Extraccion por bandas: mascara permutation exacta\n');
fprintf(fid,'Conversion relativa: 100*10^(Delta_dB/10)\n');
fprintf(fid,'Interpretacion: 100%%=sin cambio; 1000%%=diez veces B2\n');
fprintf(fid,'Figura por bandas: cambio porcentual = potencia relativa - 100\n');
fprintf(fid,'Interpretacion figura: 0%%=sin cambio; 94%%=B3 94%% mayor que B2\n');
fprintf(fid,'Tests inferenciales nuevos: NO\n');
fclose(fid);
copyfile(infoTXT,fullfile(traceDir, ...
    'Figura_TF_ROI_permutation_and_bands_info.txt'),'f');

fprintf('\n=== CONTROL FINAL ===\n');
fprintf('ROI permutation: %.0f-%.0f ms x %.0f-%.0f Hz\n', ...
    roiTime_s(1)*1000,roiTime_s(2)*1000, ...
    roiFrequency_Hz(1),roiFrequency_Hz(2));
fprintf('Envolvente visual: %.0f-%.0f Hz | cobertura: %.1f%%\n', ...
    envelopeLowerFrequency_Hz,envelopeUpperFrequency_Hz, ...
    envelopeCoveragePct);
fprintf('Calculos por banda: mascara significativa exacta.\n');
fprintf('Filas sujeto x banda: %d (esperado: 108)\n',height(BandSubject));
fprintf('Filas resumen: %d (esperado: 8)\n',height(BandSummary));

fprintf('\nPASO EMG TF 06 COMPLETADO.\n');
fprintf('Figura ROI resumida:\n  %s\n',roiPNG);
fprintf('Figura bandas:\n  %s\n',bandPNG);
fprintf('Tabla sujeto x banda:\n  %s\n',subjectCSV);
fprintf('Resumen grupo x banda:\n  %s\n',summaryCSV);
fprintf('Carpeta central de figuras:\n  %s\n',publicationDir);
fprintf('Copia de trazabilidad:\n  %s\n',traceDir);

function [effectMap,frex,times] = localBetweenEffectFull(tfData,res,muscle)
mapsA=[];
for isub=1:numel(res.subjectsAnesthesia)
    subject=res.subjectsAnesthesia{isub};
    contrast=double(tfData.(subject).B3.(muscle).tf_dB)- ...
        double(tfData.(subject).B2.(muscle).tf_dB);
    if isempty(mapsA); mapsA=zeros([size(contrast),numel(res.subjectsAnesthesia)]); end
    mapsA(:,:,isub)=contrast;
end
mapsP=[];
for isub=1:numel(res.subjectsPlacebo)
    subject=res.subjectsPlacebo{isub};
    contrast=double(tfData.(subject).B3.(muscle).tf_dB)- ...
        double(tfData.(subject).B2.(muscle).tf_dB);
    if isempty(mapsP); mapsP=zeros([size(contrast),numel(res.subjectsPlacebo)]); end
    mapsP(:,:,isub)=contrast;
end
effectMap=mean(mapsA,3)-mean(mapsP,3);
reference=tfData.(res.subjectsAnesthesia{1}).B1.(muscle);
frex=double(reference.frex(:)');
times=double(reference.times(:)');
end

function onsets=localCollectOnsets(tfData,muscle)
subjects = slst_tf_participant_keys(tfData, {'B2','B3'});
onsets=[];
for isub=1:numel(subjects)
    for block={'B2','B3'}
        S=tfData.(subjects{isub}).(block{1}).(muscle);
        onsets=[onsets double(S.slst_rel_times(:)')]; %#ok<AGROW>
    end
end
end

function value=localPercentile(x,pct)
x=sort(double(x(isfinite(x))));
if isempty(x); value=NaN; return; end
position=1+(numel(x)-1)*pct/100;
lo=floor(position); hi=ceil(position);
if lo==hi
    value=x(lo);
else
    value=x(lo)+(position-lo)*(x(hi)-x(lo));
end
end

function rgb=localROIColorComposite(values,roiMask,colorLimit,cmap)
values=double(values);
scaled=(values+colorLimit)/(2*colorLimit);
scaled=min(max(scaled,0),1);
scaled(~isfinite(scaled))=0.5;
indices=1+round(scaled*(size(cmap,1)-1));
colorRGB=reshape(cmap(indices(:),:),[size(values,1),size(values,2),3]);

magnitude=min(abs(values)/colorLimit,1);
grayIntensity=0.97-0.47*magnitude;
grayIntensity(~isfinite(grayIntensity))=1;
rgb=repmat(grayIntensity,1,1,3);

for channelIndex=1:3
    grayChannel=rgb(:,:,channelIndex);
    colorChannel=colorRGB(:,:,channelIndex);
    grayChannel(roiMask)=colorChannel(roiMask);
    rgb(:,:,channelIndex)=grayChannel;
end
end

function cmap=localBlueWhiteRed(n)
if nargin<1; n=256; end
half=floor(n/2);
blue=[linspace(0.10,1,half)',linspace(0.25,1,half)',ones(half,1)];
redCount=n-half;
red=[ones(redCount,1),linspace(1,0.20,redCount)', ...
    linspace(1,0.10,redCount)'];
cmap=[blue;red];
end
