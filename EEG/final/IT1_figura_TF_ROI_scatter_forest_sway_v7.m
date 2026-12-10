% Figura principal de seis paneles `fig:tf_sway`; carga modelos y predicciones de la v2.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;
fprintf('\n=== IT1 V7: TF-SWAY, FIGURA UNICA ===\n');

scriptDir = fileparts(mfilename('fullpath'));
assert(~isempty(scriptDir),'Guarde y ejecute este archivo .m desde MATLAB.');
finalRoot = slst_path('final');
v2Dir = fullfile(finalRoot,'Iteracion_1','02_resultados', ...
    'asociacion_sway_TF_B2B3','ROI_y_bandas_cambio_log_v2');
matFile = fullfile(v2Dir,'IT1_ASOC_TF_ROI_and_bands_B3B2_log_v2_models.mat');
assert(isfile(matFile), ['Falta el .mat de la v2. Ejecute primero ' ...
    'IT1_figura_TF_ROI_y_bandas_cambio_sway_log_v2.m:\n%s'],matFile);
figureDir = fullfile(finalRoot,'Iteracion_1','03_figuras', ...
    'asociacion_sway_TF_B2B3','ROI_scatter_forest_v7');
if ~isfolder(figureDir); mkdir(figureDir); end
baseMain = 'Fig_TA_TF_sway_ROI_forest_bands_v7';

S = load(matFile,'Results','PlotData','Predictions');
Results = S.Results;
PlotData = S.PlotData;
Predictions = S.Predictions;
assert(height(Results)==5 && numel(Predictions)==5 && height(PlotData)==135, ...
    'El .mat de la v2 no tiene el contenido esperado (5 regiones, 27 x 5 filas).');
fprintf('Resultados cargados de:\n%s\n',matFile);
disp(Results(:,{'Region','SD_DeltaPower_dB','PercentRatioDifference_perSD', ...
    'CI95Lower_percent','CI95Upper_percent','PValue','QValue_FDR4'}));

s = localStyle();
xAll = [PlotData.DeltaPower_dB;0];
xLimits = [min(-8,4*floor(min(xAll)/4)), max(8,4*ceil(max(xAll)/4))];

fig = figure('Color','w','Visible','off','Position',[60 40 1900 1600]);
layout = tiledlayout(fig,10,10,'TileSpacing','loose','Padding','compact');
axA = nexttile(layout,1,[4 6]);
legendHandles = localScatterPanel(axA,PlotData,Predictions{1},Results(1,:), ...
    'a',s,xLimits,true,true);
axB = nexttile(layout,7,[4 3]);
localForestPanel(axB,Results,'b',s);
bandTiles = [41 46 71 76];          % c, d (filas 5-7); e, f (filas 8-10)
axesBands = gobjects(4,1);
for k = 2:5
    axesBands(k-1) = nexttile(layout,bandTiles(k-1),[3 5]);
    localScatterPanel(axesBands(k-1),PlotData,Predictions{k},Results(k,:), ...
        char('a'+k),s,xLimits,k>=4,mod(k,2)==0);
end
linkaxes(axesBands,'xy');
for k = [1 3]
    ylabel(axesBands(k),'Sway-area change (%)', ...
        'FontName',s.Font,'FontSize',s.AxisLabelPt,'FontWeight','bold');
end
lg = legend(axA,legendHandles,{'Placebo (n = 15)','Anesthesia (n = 12)'}, ...
    'Orientation','horizontal','NumColumns',2,'Box','off', ...
    'FontName',s.Font,'FontSize',s.LegendPt,'Interpreter','none');
lg.Layout.Tile = 'north';
localExport(fig,[axA;axB;axesBands],s.ExportScale*[18.3 21],figureDir,baseMain);

fprintf('\nFiguras guardadas en:\n%s\n',figureDir);

function s = localStyle()
s.Font = 'Arial';
s.TickPt = 17;        % ticks y titulos (referencia)
s.TitlePt = 17;
s.LetterPt = 18;      % letra de panel Arial Black (referencia)
s.AxisLabelPt = 22;   % etiquetas de eje en negrita (referencia)
s.NotePt = 16;        % subtitulos y textos P/q (referencia)
s.LegendPt = 21;
s.AxisLineWidth = 1.35;
s.Colors = [0.85 0.60 0.15; 0.25 0.60 0.80];   % placebo, anestesia
s.Markers = {'o','s'};
s.MarkerArea = 110;
s.Zero = [0.68 0.68 0.68];
s.YLimits = [-50 110];   % v7: margen sobre la marca 100 (ver encabezado)
s.ExportScale = 2.6;
end

function keys = localScatterPanel(ax,D,P,R,letter,s,xLimits,showX,showY)
hold(ax,'on');
xline(ax,0,'-','Color',s.Zero,'LineWidth',1.5,'HandleVisibility','off');
yline(ax,0,'--','Color',s.Zero,'LineWidth',1.5,'HandleVisibility','off');
for gi = 1:2
    plot(ax,P(gi).X,P(gi).Mean,'-','Color',s.Colors(gi,:),'LineWidth',2.7, ...
        'HandleVisibility','off');
end
rows = D(D.Region==R.Region,:);
assert(height(rows)==27,'Se esperaban 27 participantes en %s.',R.Region);
keys = gobjects(2,1);
for gi = 1:2
    idx = rows.Group==P(gi).Group;
    scatter(ax,rows.DeltaPower_dB(idx), ...
        rows.GeometricAreaChange_percent(idx),s.MarkerArea,s.Colors(gi,:), ...
        'filled','Marker',s.Markers{gi},'MarkerEdgeColor','w','LineWidth',0.9, ...
        'HandleVisibility','off');
    keys(gi) = plot(ax,NaN,NaN,s.Markers{gi},'MarkerSize',12, ...
        'MarkerFaceColor',s.Colors(gi,:),'MarkerEdgeColor',s.Colors(gi,:));
end
xlim(ax,xLimits); ylim(ax,s.YLimits);
xticks(ax,xLimits(1):4:xLimits(2)); yticks(ax,-50:50:100);
localAxes(ax,s);
if showX
    xlabel(ax,['TA power change, Chew ' char(8211) ' No-chew (dB)'], ...
        'FontName',s.Font,'FontSize',s.AxisLabelPt,'FontWeight','bold');
else
    ax.XTickLabel = [];
end
if showY
    ylabel(ax,'Sway-area change, Chew vs No-chew (%)', ...
        'FontName',s.Font,'FontSize',s.AxisLabelPt,'FontWeight','bold');
else
    ax.YTickLabel = [];
end
localTitle(ax,letter,localDash(char(R.Region)),s);
subtitle(ax,localEffectText(R),'Interpreter','tex','FontName',s.Font, ...
    'FontSize',s.NotePt,'FontWeight','normal');
end

function localForestPanel(ax,R,letter,s)
hold(ax,'on');
y = [1 2.4 3.4 4.4 5.4];            % ROI separada de las bandas
est = R.PercentRatioDifference_perSD;
lo = R.CI95Lower_percent;
hi = R.CI95Upper_percent;
xLim = [10*floor(min(lo)/10), 5*ceil(max(hi)/5)];
xline(ax,0,'--','Color',s.Zero,'LineWidth',1.5);
yline(ax,1.7,'-','Color',[0.85 0.85 0.85],'LineWidth',1);
for k = 1:5
    plot(ax,[lo(k) hi(k)],[y(k) y(k)],'-','Color','k','LineWidth',1.7);
    if k==1
        significant = R.PValue(k)<0.05;
        marker = 'd';
    else
        significant = R.QValue_FDR4(k)<0.05;
        marker = 'o';
    end
    if significant; face = 'k'; else; face = 'w'; end
    plot(ax,est(k),y(k),marker,'MarkerSize',11,'MarkerFaceColor',face, ...
        'MarkerEdgeColor','k','LineWidth',1.5);
end
xlim(ax,xLim); ylim(ax,[0.4 6]);
set(ax,'YDir','reverse');
xticks(ax,xLim(1):10:xLim(2));
yticks(ax,y);
yticklabels(ax,{'Whole ROI',localDash('20-40 Hz'),localDash('40-80 Hz'), ...
    localDash('80-120 Hz'),localDash('120-200 Hz')});
localAxes(ax,s);
xlabel(ax,'Sway-area change per SD (%)', ...
    'FontName',s.Font,'FontSize',s.AxisLabelPt,'FontWeight','bold');
xText = xLim(2)+0.06*diff(xLim);
for k = 1:5
    if k==1
        label = ['\itP\rm ' localProbability(R.PValue(k))];
    else
        label = ['\itq\rm ' localProbability(R.QValue_FDR4(k))];
    end
    text(ax,xText,y(k),label,'Interpreter','tex','FontName',s.Font, ...
        'FontSize',s.NotePt,'HorizontalAlignment','left', ...
        'VerticalAlignment','middle','Clipping','off');
end
localTitle(ax,letter,'ROI and frequency bands',s);
subtitle(ax,'Estimate and 95% CI','FontName',s.Font, ...
    'FontSize',s.NotePt,'FontWeight','normal');
end

function localAxes(ax,s)
ax.FontName = s.Font; ax.FontSize = s.TickPt;
ax.LineWidth = s.AxisLineWidth;
ax.Box = 'off'; ax.TickDir = 'out'; ax.Layer = 'top';
grid(ax,'off');
ax.Toolbar.Visible = 'off';
end

function localTitle(ax,letter,panelTitle,s)
titleText = sprintf(['\\fontname{Arial Black}\\fontsize{%g}%s' ...
    '\\fontname{Arial}\\fontsize{%g}\\rm %s'],s.LetterPt,letter,s.TitlePt,panelTitle);
title(ax,titleText,'Interpreter','tex','FontWeight','normal');
ax.TitleHorizontalAlignment = 'left';
end

function out = localEffectText(R)
out = [localSigned(R.PercentRatioDifference_perSD) '% per SD (' ...
    sprintf('%.2f',R.SD_DeltaPower_dB) ' dB), '];
if isfinite(R.QValue_FDR4)
    out = [out '\itq\rm ' localProbability(R.QValue_FDR4)];
else
    out = [out '\itP\rm ' localProbability(R.PValue)];
end
end

function out = localSigned(v)
if v<0
    out = [char(8722) sprintf('%.1f',abs(v))];
else
    out = ['+' sprintf('%.1f',v)];
end
end

function out = localProbability(p)
if p<0.001; out = '< 0.001'; else; out = sprintf('= %.3f',p); end
end

function out = localDash(in)
out = strrep(in,'-',char(8211));
end

function localExport(fig,axesHandles,sizeCm,outDir,base)
for k = 1:numel(axesHandles); axesHandles(k).Toolbar.Visible = 'off'; end
set(fig,'Units','centimeters','Position',[2 2 sizeCm]);
drawnow;
fprintf('%s: %.1f x %.1f cm al exportar\n',base,fig.Position(3),fig.Position(4));
exportgraphics(fig,fullfile(outDir,[base '.pdf']), ...
    'ContentType','vector','BackgroundColor','white');
fig.Visible = 'on';   % mostrarla solo despues de exportar
savefig(fig,fullfile(outDir,[base '.fig']));
end
