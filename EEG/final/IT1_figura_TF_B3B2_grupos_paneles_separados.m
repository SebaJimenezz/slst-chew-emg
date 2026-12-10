% Paneles placebo/anestesia con máscara común (`fig:tf_roi`, c–d); exportación PDF manual.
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
outputDir = fullfile(finalRoot,'Iteracion_1','03_figuras', ...
    'TF_B3B2_grupos_paneles_separados');
assert(exist(permutationFile,'file')==2 && exist(mapFile,'file')==2, ...
    'Falta una fuente TF requerida.');

P = load(permutationFile,'results','ClusterSummary');
M = load(mapFile,'tf_emg_final');
res = P.results.TA.between;
tfData = M.tf_emg_final;
S = P.ClusterSummary;
S.Muscle = string(S.Muscle);
S.TestType = string(S.TestType);
S.GroupOrDirection = string(S.GroupOrDirection);
S.ClusterSign = string(S.ClusterSign);
row = S(S.Muscle=="TA" & S.TestType=="between" & ...
    S.GroupOrDirection=="anestesia-placebo" & ...
    S.SignificantBilateralFWER,:);
assert(height(row)==1,'Se esperaba un cluster TA entre grupos.');
row = row(1,:);
if row.ClusterSign=="positive"
    pixels = res.clustersPos{row.ClusterNumber};
else
    pixels = res.clustersNeg{row.ClusterNumber};
end
roiMask = false(size(res.tReal));
roiMask(pixels)=true;
edges_s = [double(row.MinimumTime_s) double(row.MaximumTime_s)];
assert(all(abs(edges_s-[0.948 1.734])<0.02), ...
    'La ROI no corresponde a la figura original.');

groups = ["placebo","anestesia"];
groupLabels = {'Placebo','Anesthesia'};
subjectsByGroup = {res.subjectsPlacebo,res.subjectsAnesthesia};
expectedN = [15 12];
groupMaps = cell(1,2);
for ig=1:2
    subjects=subjectsByGroup{ig};
    assert(numel(subjects)==expectedN(ig), ...
        'Cambio el numero de participantes del grupo %s.',groups(ig));
    for isub=1:numel(subjects)
        subject=subjects{isub};
        delta=double(tfData.(subject).B3.TA.tf_dB) - ...
            double(tfData.(subject).B2.TA.tf_dB);
        if isub==1
            maps=nan([size(delta),numel(subjects)]);
        end
        assert(isequal(size(delta),size(maps(:,:,1))), ...
            'Los mapas TF individuales no coinciden.');
        maps(:,:,isub)=delta;
    end
    groupMaps{ig}=mean(maps,3,'omitnan');
end
reference=tfData.(res.subjectsAnesthesia{1}).B1.TA;
frex=double(reference.frex(:)');
times=double(reference.times(:)');
assert(all(cellfun(@(m) isequal(size(m), ...
    [numel(frex),numel(times)]),groupMaps)), ...
    'Los ejes no corresponden a los mapas TF.');
zoomWindow=[-0.12 1.85];
showTime=times>=zoomWindow(1) & times<=zoomWindow(2);
showTimes=times(showTime);
showMask=localMapMask(roiMask,res.frex,res.times,frex,showTimes);
assert(sum(showMask(:))==sum(roiMask(:)), ...
    'La ventana no contiene el cluster completo.');
rectangleMask=repmat(frex(:)>=20 & frex(:)<=200,1,numel(showTimes)) & ...
    repmat(showTimes>=edges_s(1) & showTimes<=edges_s(2), ...
    numel(frex),1);
assert(all(~showMask(:) | rectangleMask(:)), ...
    'Hay pixeles del cluster fuera de su ventana temporal y de frecuencia.');
onset_s=localMedianOnset(tfData);

climDB=[-8 8];

if ~exist(outputDir,'dir'); mkdir(outputDir); end
placeboFIG=fullfile(outputDir,'Fig_TA_B3B2_placebo.fig');
anesthesiaFIG=fullfile(outputDir,'Fig_TA_B3B2_anesthesia.fig');
captionFile=fullfile(outputDir,'Fig_TA_B3B2_groups_caption_draft.txt');

figPlacebo=localPlotGroup(groupMaps{1}(:,showTime), ...
    showTimes,frex,showMask,roiMask,res,onset_s,zoomWindow, ...
    climDB,groupLabels{1},expectedN(1));
figAnesthesia=localPlotGroup(groupMaps{2}(:,showTime), ...
    showTimes,frex,showMask,roiMask,res,onset_s,zoomWindow, ...
    climDB,groupLabels{2},expectedN(2));
savefig(figPlacebo,placeboFIG);
savefig(figAnesthesia,anesthesiaFIG);

fid=fopen(captionFile,'w');
assert(fid~=-1,'No se pudo escribir el caption.');
fprintf(fid,['Descriptive maps of participant-averaged TA time-frequency ' ...
    'power change (B3-B2) in placebo and anesthesia, displayed as ' ...
    'separate figures. Both use the same time range and the fixed ' ...
    '%.0f to +%.0f dB color scale. Only pixels belonging to the ' ...
    'exact between-group-selected cluster mask are shown in color; ' ...
    'the other pixels are grayscale. The common black contour is not ' ...
    'a significant cluster from either within-group test. The cluster ' ...
    'spans %.3f-%.3f s; vertical lines mark instruction at 0 s and ' ...
    'median SLST onset.\n'],climDB,edges_s);
fclose(fid);

fprintf('\n=== IT1 TF: MAPAS POR GRUPO EN FIGURAS INDEPENDIENTES ===\n');
fprintf('Escala fija y comun: %.1f a +%.1f dB.\n',climDB);
fprintf('Placebo: %s\n',placeboFIG);
fprintf('Anestesia: %s\n',anesthesiaFIG);
fprintf('Caption: %s\n',captionFile);
fprintf('No se exporto ningun PDF: abre/exporta cada figura por separado.\n');
fprintf('Sin nuevas pruebas de significancia intragrupal.\n');

function fig=localPlotGroup(zoomEffect,showTimes,frex,showMask, ...
    roiMask,res,onset_s,zoomWindow,climDB,groupLabel,nSubjects)
fontName='Arial';
axisColor=[0.15 0.15 0.15];
onsetColor=[0 0 0];
fig=figure('Color','w','Units','pixels', ...
    'Position',[50 50 1700 1050], ...
    'Name',sprintf('TA TF: %s B3-B2',groupLabel));
axPosition=[0.11 0.14 0.72 0.76];
ax=axes(fig,'Position',axPosition);
magnitude=min(abs(zoomEffect)/max(abs(climDB)),1);
grayRGB=repmat(0.95-0.20*magnitude,1,1,3);
image(ax,'XData',[showTimes(1) showTimes(end)], ...
    'YData',[frex(1) frex(end)],'CData',grayRGB);
axis(ax,'xy'); hold(ax,'on');
colorLayer=imagesc(ax,showTimes,frex,zoomEffect);
colorLayer.AlphaData=double(showMask);
colorLayer.HitTest='off';
colormap(ax,localBlueWhiteRed(256));
clim(ax,climDB);
contour(ax,res.times,res.frex,double(roiMask),[0.5 0.5], ...
    'LineColor','k','LineWidth',1.55, ...
    'HandleVisibility','off');
xline(ax,0,'-','Color',axisColor,'LineWidth',1.55, ...
    'HandleVisibility','off');
xline(ax,onset_s,'--','Color',onsetColor,'LineWidth',1.9, ...
    'HandleVisibility','off');
xlim(ax,zoomWindow); ylim(ax,[20 200]);
text(ax,0,103,'Instr.','Rotation',90, ...
    'HorizontalAlignment','center','VerticalAlignment','bottom', ...
    'FontName',fontName,'FontSize',13,'FontWeight','bold', ...
    'Color',axisColor,'BackgroundColor','w','Margin',1);
text(ax,onset_s,130,'SLST onset', ...
    'Rotation',90,'HorizontalAlignment','center', ...
    'VerticalAlignment','bottom','FontName',fontName, ...
    'FontSize',13,'FontWeight','bold','Color',onsetColor, ...
    'BackgroundColor','w','Margin',1);
ax.FontName=fontName; ax.FontSize=16; ax.LineWidth=1.2;
ax.TickDir='out'; ax.Layer='top'; ax.Box='on';
xticks(ax,[0 0.5 0.94 1.73]);
xticklabels(ax,{'0','0.5','0.94','1.73'});
yticks(ax,[20 40 80 120 160 200]);
xlabel(ax,'Time from instruction (s)', ...
    'FontName',fontName,'FontSize',19,'FontWeight','bold');
ylabel(ax,'Frequency (Hz)', ...
    'FontName',fontName,'FontSize',19,'FontWeight','bold');
title(ax,sprintf('%s (n = %d)',groupLabel,nSubjects), ...
    'FontName',fontName,'FontSize',20,'FontWeight','bold');
cb=colorbar(ax);
cb.Units='normalized';
cb.Position=[0.86 0.14 0.025 0.76];
ax.Position=axPosition;
cb.Label.String='TA Δ power, B3–B2 (dB)';
cb.Label.Interpreter='none';
cb.Label.FontName=fontName; cb.Label.FontSize=16;
cb.FontName=fontName; cb.FontSize=18;
drawnow;
end

function displayMask=localMapMask(mask,roiFrex,roiTimes,frex,times)
displayMask=false(numel(frex),numel(times));
fTolerance=max(eps,0.51*median(diff(frex)));
tTolerance=max(eps,0.51*median(diff(times)));
for fi=1:numel(roiFrex)
    [fDistance,fTarget]=min(abs(frex-roiFrex(fi)));
    if fDistance>fTolerance; continue; end
    for ti=1:numel(roiTimes)
        if ~mask(fi,ti); continue; end
        [tDistance,tTarget]=min(abs(times-roiTimes(ti)));
        if tDistance<=tTolerance
            displayMask(fTarget,tTarget)=true;
        end
    end
end
end

function onset=localMedianOnset(tfData)
subjects = slst_tf_participant_keys(tfData, {'B2','B3'});
values=[];
for isub=1:numel(subjects)
    for block={'B2','B3'}
        Z=tfData.(subjects{isub}).(block{1}).TA;
        values=[values double(Z.slst_rel_times(:)')]; %#ok<AGROW>
    end
end
onset=median(values,'omitnan');
end

function cmap=localBlueWhiteRed(n)
half=floor(n/2);
blue=[linspace(0.10,1,half)',linspace(0.25,1,half)',ones(half,1)];
redCount=n-half;
red=[ones(redCount,1),linspace(1,0.20,redCount)', ...
    linspace(1,0.10,redCount)'];
cmap=[blue;red];
end
