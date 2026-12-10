% Figura principal `fig:sway_semg_associations`.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;
fprintf('\n=== IT1: ASOCIACIONES SWAY-sEMG, VERSION 6 ===\n');
scriptPath = mfilename('fullpath');
assert(~isempty(scriptPath),'Ejecute este .m guardado desde MATLAB.');
scriptDir = fileparts(scriptPath);
finalRoot = slst_path('final');
sourceDir = fullfile(finalRoot,'Iteracion_1','02_resultados', ...
    'asociacion_sway_semg_B2B3');
modelDir = fullfile(sourceDir,'pendientes_por_grupo_bloque');
joinedFile = fullfile(sourceDir,'IT1_ASOC_02_joined_trials.csv');
commonFile = fullfile(sourceDir,'IT1_ASOC_02_common_slopes.csv');
slopesFile = fullfile(modelDir,'IT1_ASOC_03_slopes_by_group_block.csv');
contrastsFile = fullfile(modelDir,'IT1_ASOC_03_B3minusB2_within_group.csv');
outDir = fullfile(finalRoot,'Iteracion_1','03_figuras', ...
    'asociacion_sway_semg_B2B3','v6');
assert(isfile(joinedFile) && isfile(commonFile) && ...
    isfile(slopesFile) && isfile(contrastsFile), ...
    'Faltan los resultados de IT1_ASOC_02 o IT1_ASOC_03.');

T = readtable(joinedFile,'TextType','string');
R = readtable(commonFile,'TextType','string');
S = readtable(slopesFile,'TextType','string');
C = readtable(contrastsFile,'TextType','string');
T.Subject = upper(strtrim(string(T.Subject)));
T.Group = lower(strtrim(string(T.Group)));
T.Block = upper(strtrim(string(T.Block)));
R.SwayMetric = string(R.SwayMetric);
R.SwayScale = string(R.SwayScale);
R.Predictor = string(R.Predictor);
S.Predictor = string(S.Predictor);
S.Group = lower(string(S.Group));
S.Block = upper(string(S.Block));
C.Predictor = string(C.Predictor);
C.Group = lower(string(C.Group));
assert(height(T)==807 && numel(unique(T.TrialKey))==807 && ...
    numel(unique(T.Subject))==27 && ...
    height(unique(T(:,{'Subject','Block'}),'rows'))==54, ...
    'Se esperaban 807 trials, 27 sujetos y 54 pares sujeto-bloque.');
assert(sum(T.Group=="placebo" & T.Block=="B2")==223 && ...
    sum(T.Group=="placebo" & T.Block=="B3")==224 && ...
    sum(T.Group=="anestesia" & T.Block=="B2")==180 && ...
    sum(T.Group=="anestesia" & T.Block=="B3")==180, ...
    'Los recuentos de trials no coinciden.');
assert(height(S)==12 && height(C)==6, ...
    'Faltan pendientes o contrastes.');

predictors = ["TA_RMS_dlogB1";"GM_RMS_dlogB1"; ...
    "RudolphCCI_deltaB1"];
names = ["TA RMS";"GM RMS";"Rudolph CCI"];
groups = ["placebo","anestesia"];
blocks = ["B2","B3"];
colors = [0.85 0.60 0.15;0.25 0.60 0.80];
zeroColor = [0.68 0.68 0.68];
font = 'Arial';
Y = double(T.area95_exc_cm2_dlogB1);
assert(all(isfinite(Y)),'Area de sway no finita.');

individualRows = cell(162,8);
modelRows = cell(12,10);
overallQ = nan(numel(predictors),1);
overallPct = nan(numel(predictors),1);
ii = 0;
mi = 0;
subjects = unique(T.Subject,'stable');
for k = 1:3
    predictor = predictors(k);
    x = double(T.(char(predictor)));
    assert(all(isfinite(x)),'Predictor no finito: %s.',predictor);
    [sbID,~,~] = findgroups(T.Subject,T.Block);
    sbMean = splitapply(@mean,x,sbID);
    centered = x-sbMean(sbID);
    pooledSD = std(centered,0);
    assert(isfinite(pooledSD) && pooledSD>0 && ...
        max(abs(splitapply(@mean,centered,sbID)))<1e-10, ...
        'El centrado por sujeto-bloque fallo.');
    r = R(R.SwayMetric=="area95_exc_cm2" & ...
        R.SwayScale=="LogRatioB1" & R.Predictor==predictor,:);
    assert(height(r)==1 && r.NTrials==807 && r.NSubjects==27 && ...
        abs(r.WithinBlockSD-pooledSD)<1e-8 && ...
        r.qValueWithinFamily<0.001, ...
        'El modelo global no coincide con los resultados guardados.');
    overallQ(k) = double(r.qValueWithinFamily);
    overallPct(k) = double(r.PercentSway_per1SD);
    xz = centered/pooledSD;
    assert(abs(100*expm1(r.Beta_per1SD)-r.PercentSway_per1SD)<1e-8, ...
        'La conversion a porcentaje no coincide con el LMM global.');
    for sub = 1:numel(subjects)
        who = T.Subject==subjects(sub);
        group = unique(T.Group(who));
        assert(numel(group)==1,'Grupo ambiguo para %s.',subjects(sub));
        for bi = 1:2
            block = blocks(bi);
            idx = who & T.Block==block;
            n = sum(idx);
            assert(n>=4 && std(xz(idx),0)>0, ...
                'No hay trials suficientes o variacion para %s/%s.', ...
                subjects(sub),block);
            design = [ones(n,1),xz(idx)];
            coefficients = design\Y(idx);
            beta = coefficients(2);
            effectPercent = 100*expm1(beta);
            ii = ii+1;
            individualRows(ii,:) = {predictor,subjects(sub),group, ...
                block,n,pooledSD,beta,effectPercent};
        end
    end
    for gi = 1:2
        for bi = 1:2
            block = blocks(bi);
            s = S(S.Predictor==predictor & ...
                S.Group==groups(gi) & S.Block==block,:);
            assert(height(s)==1 && ...
                abs(s.PredictorWithinBlockSD-pooledSD)<1e-8, ...
                'La pendiente LMM guardada no coincide.');
            modelEffect = 100*expm1(s.BetaLogAreaPer1SD);
            modelLow = 100*expm1(s.CI95LowerUnadjusted);
            modelHigh = 100*expm1(s.CI95UpperUnadjusted);
            assert(all(isfinite([modelEffect modelLow modelHigh])) && ...
                modelLow<=modelEffect && modelEffect<=modelHigh, ...
                'Estimacion o IC95 del LMM invalido.');
            assert(max(abs([modelEffect modelLow modelHigh]- ...
                [s.PercentSwayPer1SD s.CI95LowerPercentUnadjusted ...
                 s.CI95UpperPercentUnadjusted]))<1e-8, ...
                'La transformacion de la pendiente o su IC no coincide.');
            mi = mi+1;
            modelRows(mi,:) = {predictor,groups(gi),block, ...
                s.NTrials,s.NSubjects,pooledSD, ...
                s.BetaLogAreaPer1SD,modelEffect,modelLow,modelHigh};
        end
    end
end
assert(ii==162 && mi==12,'Numero de resultados inesperado.');
Individual = cell2table(individualRows,'VariableNames',{ ...
    'Predictor','Subject','Group','Block','NTrials','PooledWithinSD', ...
    'BetaLogSwayPer1SD','SwayPercentPer1SD'});
ModelEffects = cell2table(modelRows,'VariableNames',{ ...
    'Predictor','Group','Block','NTrials','NSubjects', ...
    'PooledWithinSD','BetaLogSwayPer1SD', ...
    'ModelSwayPercentPer1SD','CI95LowerPercent', ...
    'CI95UpperPercent'});

style.font = font;
style.tickFontSize = 17;
style.titleFontSize = 17;
style.yLabelFontSize = 22;
style.pFontSize = 16;
style.groupFontSize = 17;
style.legendFontSize = 21;
style.panelFontSize = 18;   % v6: tu referencia (\fontsize{18} para la letra)
style.colors = colors;
style.blockMix = [0.22 0.56];
style.positions = [0.82 1.18;1.82 2.18];
style.boxWidth = 0.29*0.75;
style.pointSize = 6;
style.modelOffset = 0.15;
style.jitterWidth = 0.09;
style.pairLineColor = [0.82 0.82 0.82];
style.pairLineWidth = 0.5;
style.zeroColor = zeroColor;
exportScale = 2.6;
figSizeCm = exportScale*[18.3 7];

[sharedLimits,annotations] = localPlotLimits( ...
    Individual,ModelEffects,C,predictors);
fig = figure('Color','w','Position',[60 70 1900 860]);
layout = tiledlayout(fig,1,3,'TileSpacing','loose','Padding','compact');
layout.OuterPosition = [0.035 0.14 0.93 0.82];
axesByPanel = gobjects(3,1);
annotationText = gobjects(0,1);
legendHandles = gobjects(2,1);
for k = 1:3
    ax = nexttile(layout,k);
    axesByPanel(k) = ax;
    rows = Individual(Individual.Predictor==predictors(k),:);
    modelRowsThisPanel = ModelEffects( ...
        ModelEffects.Predictor==predictors(k),:);
    contrasts = C(C.Predictor==predictors(k),:);
    [handles,pText] = localPlotPanel(ax,rows,modelRowsThisPanel, ...
        contrasts,char('a'+k-1),char(names(k)), ...
        sharedLimits,annotations(k,:),overallQ(k),overallPct(k),style,k==1);
    annotationText = [annotationText;pText]; %#ok<AGROW>
    if k==1; legendHandles=handles; end
end
linkaxes(axesByPanel,'y');
lg = legend(axesByPanel(1),legendHandles, ...
    {'Placebo (n = 15)','Anesthesia (n = 12)'}, ...
    'Orientation','horizontal','NumColumns',2,'Box','off', ...
    'Interpreter','none','FontName',style.font, ...
    'FontSize',style.legendFontSize);
lg.Layout.Tile = 'north';

set(fig,'Units','centimeters','Position',[2 2 figSizeCm]);
drawnow;
for k = 1:3
    ylim(axesByPanel(k),sharedLimits);
end
drawnow;
commonTicks = 50*ceil(sharedLimits(1)/50):50:50*floor(sharedLimits(2)/50);
for k = 1:3
    set(axesByPanel(k),'YTick',commonTicks);
end

if ~isfolder(outDir); mkdir(outDir); end
base = 'Fig_sway_sEMG_associations_v6';
outPDF = fullfile(outDir,[base '.pdf']);
outFIG = fullfile(outDir,[base '.fig']);
outIndividual = fullfile(outDir,[base '_participant_slopes.csv']);
outModel = fullfile(outDir,[base '_model_effects_CI95.csv']);
set(fig,'Units','centimeters','Position',[2 2 figSizeCm]);
drawnow;
fprintf('Tamaño al exportar: %.1f x %.1f cm\n', ...
    fig.Position(3),fig.Position(4));
exportgraphics(fig,outPDF,'ContentType','vector','BackgroundColor','white');
savefig(fig,outFIG);
writetable(Individual,outIndividual);
writetable(ModelEffects,outModel);

fprintf('\n=== CONTROL DE LA FIGURA v6 ===\n');
fprintf('807 trials; 27 participantes; 54 pendientes por panel.\n');
fprintf('Cajas/puntos: pendientes individuales descriptivas.\n');
fprintf('Negro: pendientes LMM con interaccion e IC95 nominales.\n');
fprintf('La inferencia procede del LMM, no de las medianas de las cajas.\n');
fprintf('Overall q: asociacion comun No-chew + Chew; FDR entre 3 predictores.\n');
for k = 1:3
    fprintf('  %s: q = %.6g\n',char(names(k)),overallQ(k));
end
fprintf('P del corchete: cambio Chew - No-chew de pendiente; Holm sobre seis pruebas.\n');
fprintf('Eje Y compartido, incluidos todos los extremos e IC95.\n');
fprintf('Tamano final: 18.3 x 7 cm; sin transparencias.\n');
fprintf('PDF: %s\n',outPDF);
fprintf('FIG editable: %s\n',outFIG);

function [limits,annotations] = localPlotLimits(I,M,C,predictors)
values = [0;double(I.SwayPercentPer1SD(:)); ...
    double(M.CI95LowerPercent(:));double(M.CI95UpperPercent(:))];
assert(all(isfinite(values)),'Hay puntos o IC no finitos.');
lower = min(values);
upper = max(values);
span = max(upper-lower,1);
template = struct('Visible',false,'BracketY',NaN, ...
    'BracketHeight',NaN,'TextY',NaN);
annotations = repmat(template,3,2);
groups = ["placebo","anestesia"];
requiredTop = upper+0.025*span;
for k = 1:3
    for gi = 1:2
        contrast = C(C.Predictor==predictors(k) & C.Group==groups(gi),:);
        assert(height(contrast)==1 && ...
            isfinite(contrast.pHolmAcrossSix) && ...
            contrast.pHolmAcrossSix>=0 && contrast.pHolmAcrossSix<=1, ...
            'Falta un contraste unico con P de Holm valido.');
        if contrast.pHolmAcrossSix>=0.05; continue; end
        pairPoints = I.SwayPercentPer1SD( ...
            I.Predictor==predictors(k) & I.Group==groups(gi));
        pairCI = M.CI95UpperPercent( ...
            M.Predictor==predictors(k) & M.Group==groups(gi));
        pairMax = max([pairPoints;pairCI]);
        annotations(k,gi).Visible = true;
        annotations(k,gi).BracketHeight = 0.018*span;
        annotations(k,gi).BracketY = pairMax+0.025*span+ ...
            annotations(k,gi).BracketHeight;
        annotations(k,gi).TextY = ...
            annotations(k,gi).BracketY+0.012*span;
        requiredTop = max(requiredTop, ...
            annotations(k,gi).TextY+0.14*span);
    end
end
limits = [lower-0.035*span,requiredTop];
end

function [hLegend,pText] = localPlotPanel(ax,I,M,C,letter,panelTitle, ...
        limits,annotations,qOverall,pctOverall,style,showYLabel)
hold(ax,'on');
groups = ["placebo","anestesia"];
blocks = ["B2","B3"];
groupLabels = {'Placebo','Anesthesia'};
markers = {'o','s'};
expectedN = [15 12];
positions = style.positions;
hLegend = gobjects(2,1);
pText = gobjects(0,1);
pairedX = cell(2,1);
pairedY = cell(2,1);
jitterStream = RandStream('mt19937ar','Seed',17);

for gi = 1:2
    subjects = sort(unique(I.Subject(I.Group==groups(gi))));
    assert(numel(subjects)==expectedN(gi), ...
        'Numero inesperado de sujetos en %s.',groups(gi));
    offsets = (rand(jitterStream,numel(subjects),1)-0.5)* ...
        style.jitterWidth;
    pairedX{gi} = zeros(numel(subjects),2);
    pairedY{gi} = zeros(numel(subjects),2);
    for si = 1:numel(subjects)
        for bi = 1:2
            idx = I.Subject==subjects(si) & ...
                I.Group==groups(gi) & I.Block==blocks(bi);
            assert(sum(idx)==1,'Pendiente individual ausente o duplicada.');
            pairedX{gi}(si,bi) = positions(gi,bi)+offsets(si);
            pairedY{gi}(si,bi) = I.SwayPercentPer1SD(idx);
        end
        plot(ax,pairedX{gi}(si,:),pairedY{gi}(si,:),'-', ...
            'Color',style.pairLineColor, ...
            'LineWidth',style.pairLineWidth,'HandleVisibility','off');
    end
end
yline(ax,0,'--','Color',style.zeroColor,'LineWidth',1.5, ...
    'HandleVisibility','off');

for gi = 1:2
    for bi = 1:2
        idx = I.Group==groups(gi) & I.Block==blocks(bi);
        values = I.SwayPercentPer1SD(idx);
        assert(numel(values)==expectedN(gi) && all(isfinite(values)), ...
            'Datos incompletos o no finitos en una caja.');
        fillColor = (1-style.blockMix(bi))*[1 1 1] + ...
            style.blockMix(bi)*style.colors(gi,:);
        localSolidBox(ax,positions(gi,bi),values, ...
            style.boxWidth,fillColor,style.colors(gi,:));
    end
end

for gi = 1:2
    for bi = 1:2
        plot(ax,pairedX{gi}(:,bi),pairedY{gi}(:,bi),markers{gi}, ...
            'LineStyle','none','MarkerSize',style.pointSize, ...
            'MarkerFaceColor',style.colors(gi,:), ...
            'MarkerEdgeColor',style.colors(gi,:), ...
            'LineWidth',0.7,'HandleVisibility','off');
        localModelEstimate(ax,M,groups(gi),blocks(bi), ...
            positions(gi,bi)+style.modelOffset);
    end
    hLegend(gi) = plot(ax,nan,nan,markers{gi}, ...
        'LineStyle','none','MarkerSize',12, ...
        'MarkerFaceColor',style.colors(gi,:), ...
        'MarkerEdgeColor',style.colors(gi,:),'LineWidth',1.5);
    if annotations(gi).Visible
        c = C(C.Group==groups(gi),:);
        a = annotations(gi);
        x = positions(gi,:);
        plot(ax,[x(1) x(1) x(2) x(2)], ...
            [a.BracketY-a.BracketHeight a.BracketY ...
             a.BracketY a.BracketY-a.BracketHeight],'-', ...
            'Color',[0.12 0.12 0.12],'LineWidth',1.7, ...
            'HandleVisibility','off');
        pText(end+1,1) = text(ax,mean(x),a.TextY, ... %#ok<AGROW>
            sprintf('\\itP\\rm = %.3f',c.pHolmAcrossSix), ...
            'HorizontalAlignment','center','VerticalAlignment','bottom', ...
            'FontName',style.font,'FontSize',style.pFontSize, ...
            'FontWeight','normal','Interpreter','tex');
    end
end

xlim(ax,[0.52 2.48]);
ylim(ax,limits);
xticks(ax,reshape(positions',1,[]));
xticklabels(ax,{'No-chew','Chew','No-chew','Chew'});
xtickangle(ax,0);
ax.FontName = style.font;
ax.FontSize = style.tickFontSize;
ax.LineWidth = 1.35;
ax.TickDir = 'out';
ax.TickLength = [0.012 0.012];
ax.Box = 'off';
ax.Layer = 'top';
grid(ax,'off');
if showYLabel
    ylabel(ax,'Sway-area association (% per SD)', ...
        'Interpreter','none','FontName',style.font, ...
        'FontSize',style.yLabelFontSize,'FontWeight','bold');
else
    ylabel(ax,'');
end
ax.TitleFontSizeMultiplier = 1;
titleText = sprintf( ...
    '\\fontname{Arial Black}\\fontsize{%g}%s\\fontname{Arial}\\fontsize{%g}\\rm %s', ...
    style.panelFontSize,letter,style.titleFontSize,panelTitle);
title(ax,titleText,'Interpreter','tex','FontName',style.font, ...
    'FontSize',style.titleFontSize,'FontWeight','normal');
ax.TitleHorizontalAlignment = 'left';

assert(isscalar(qOverall) && isfinite(qOverall) && ...
    qOverall>=0 && qOverall<=1,'El q global no es valido.');
if qOverall<0.001
    qText = '\itq\rm < 0.001';
else
    qText = sprintf('\\itq\\rm = %.3f',qOverall);
end
overallLabel = sprintf('Overall: %+.1f%% per SD, %s',pctOverall,qText);
subtitle(ax,overallLabel,'Interpreter','tex','FontName',style.font, ...
    'FontSize',style.pFontSize,'FontWeight','normal');
ax.TitleHorizontalAlignment = 'left';

for gi = 1:2
    xn = (mean(positions(gi,:))-0.52)/(2.48-0.52);
    text(ax,xn,-0.11,groupLabels{gi},'Units','normalized', ...
        'FontName',style.font,'FontSize',style.groupFontSize, ...
        'FontWeight','normal','Interpreter','none', ...
        'HorizontalAlignment','center','VerticalAlignment','top', ...
        'Clipping','off');
end
try
    ax.Toolbar.Visible = 'off';
catch
end
end

function stats = localBoxStats(values)
values = double(values(:));
assert(~isempty(values) && all(isfinite(values)), ...
    'Los valores de la caja deben ser finitos.');
q = prctile(values,[25 50 75]);
spread = q(3)-q(1);
tol = 10*eps(max(1,max(abs(values))));
inside = values(values>=q(1)-1.5*spread-tol & ...
    values<=q(3)+1.5*spread+tol);
assert(~isempty(inside),'Bigotes indefinidos.');
stats = struct('Q1',q(1),'Median',q(2),'Q3',q(3), ...
    'WhiskerLow',min(inside),'WhiskerHigh',max(inside));
end

function localSolidBox(ax,x,values,width,fillColor,edgeColor)
s = localBoxStats(values);
half = width/2;
cap = width*0.48;
plot(ax,[x x],[s.WhiskerLow s.Q1],'-', ...
    'Color',edgeColor,'LineWidth',1.7,'HandleVisibility','off');
plot(ax,[x x],[s.Q3 s.WhiskerHigh],'-', ...
    'Color',edgeColor,'LineWidth',1.7,'HandleVisibility','off');
plot(ax,[x-cap/2 x+cap/2],[s.WhiskerLow s.WhiskerLow],'-', ...
    'Color',edgeColor,'LineWidth',1.7,'HandleVisibility','off');
plot(ax,[x-cap/2 x+cap/2],[s.WhiskerHigh s.WhiskerHigh],'-', ...
    'Color',edgeColor,'LineWidth',1.7,'HandleVisibility','off');
patch(ax,x+[-1 1 1 -1]*half,[s.Q1 s.Q1 s.Q3 s.Q3],fillColor, ...
    'EdgeColor',edgeColor,'LineWidth',1.7,'HandleVisibility','off');
plot(ax,[x-half x+half],[s.Median s.Median],'-', ...
    'Color',[0.18 0.18 0.18],'LineWidth',2,'HandleVisibility','off');
end

function localModelEstimate(ax,M,group,block,x)
row = M(M.Group==group & M.Block==block,:);
assert(height(row)==1,'Falta una pendiente LMM unica para %s %s.',group,block);
mu = row.ModelSwayPercentPer1SD;
lo = row.CI95LowerPercent;
hi = row.CI95UpperPercent;
assert(all(isfinite([mu lo hi])) && lo<=mu && mu<=hi, ...
    'Pendiente LMM o IC95 invalido.');
errorbar(ax,x,mu,mu-lo,hi-mu,'o','LineStyle','none', ...
    'Color',[0 0 0],'MarkerFaceColor',[0 0 0], ...
    'MarkerEdgeColor',[0 0 0],'MarkerSize',6, ...
    'LineWidth',1.35,'CapSize',8,'HandleVisibility','off');
end

function localFitAnnotationLimits(axesHandles,labels,initialLimits)
if isempty(labels); return; end
for pass = 1:4
    drawnow;
    currentLimits = get(axesHandles(1),'YLim');
    required = initialLimits(2);
    for j = 1:numel(labels)
        extent = labels(j).Extent;
        required = max(required,extent(2)+extent(4)+ ...
            0.010*diff(currentLimits));
    end
    if required<=currentLimits(2)+1e-8*max(1,diff(currentLimits))
        break;
    end
    for k = 1:numel(axesHandles)
        ylim(axesHandles(k),[initialLimits(1) required]);
    end
end
end
