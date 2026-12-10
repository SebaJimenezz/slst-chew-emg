% Figura principal `fig:semg_experimental`, con rótulos Baseline/No-chew/Chew.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;
fprintf('\n=== FIGURA PRINCIPAL DE sEMG: VERSION 4 ===\n');

thisFile = mfilename('fullpath');
assert(~isempty(thisFile), ...
    'Guarde y ejecute este archivo directamente desde MATLAB.');
scriptDir = fileparts(thisFile);

finalRoot = slst_path('final');
assert(isfolder(finalRoot),'No se encontro la carpeta final:\n%s',finalRoot);

ampFile = fullfile(finalRoot,'03_resultados','semg','amplitud', ...
    'normalizacion_B1', ...
    'semg_amplitude_canonical_normB1_per_trial_3s.csv');
coactFile = fullfile(finalRoot,'03_resultados','semg', ...
    'coactivacion_rms_020_320','normalizacion_B1', ...
    'semg_coactivation_RMS50_canonical_normB1_per_trial_020_320.csv');
ampPostFile = fullfile(finalRoot,'03_resultados','semg', ...
    'LMM_REML_tipoIII_final','PostHoc_amplitude_normB1_REML_all.csv');
coactPostFile = fullfile(finalRoot,'03_resultados','semg', ...
    'LMM_REML_tipoIII_final','PostHoc_coactivation_normB1_REML_all.csv');

for f = {ampFile,coactFile,ampPostFile,coactPostFile}
    assert(isfile(f{1}),'Falta el archivo de entrada:\n%s',f{1});
end

displayRun = ['labels_Chew_NoChew_' char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'))];
publicationDir = fullfile(finalRoot,'07_figuras_publicacion','semg', ...
    'amplitud_coactivacion','v4',displayRun);
traceDir = fullfile(finalRoot,'03_resultados','semg', ...
    'figura_principal_amplitud_coactivacion','v4',displayRun);
if ~isfolder(publicationDir); mkdir(publicationDir); end
if ~isfolder(traceDir); mkdir(traceDir); end

figureBase = 'Fig_EMG_amplitude_coact_v4';
figurePNG = fullfile(publicationDir,[figureBase '.png']);
figurePDF = fullfile(publicationDir,[figureBase '.pdf']);
figureFIG = fullfile(publicationDir,[figureBase '.fig']);
qcFile = fullfile(traceDir,[figureBase '_plot_QC.csv']);
modelFile = fullfile(traceDir,[figureBase '_plot_models.mat']);
captionFile = fullfile(publicationDir,[figureBase '_caption_info.txt']);

A = readtable(ampFile,'TextType','string');
C = readtable(coactFile,'TextType','string');
PA = readtable(ampPostFile,'TextType','string');
PC = readtable(coactPostFile,'TextType','string');

requiredA = {'TrialKey','Subject','Group','Block','Muscle', ...
    'AnalysisWindow_s','RMS_dlog'};
requiredC = {'TrialKey','Subject','Group','Block', ...
    'RMSWindowRequested_ms','AnalysisStart_s','AnalysisEnd_s', ...
    'CCI_Rudolph_Mean_dB1'};
localAssertVariables(A,requiredA,'amplitud');
localAssertVariables(C,requiredC,'coactivacion');

A.Subject = upper(string(A.Subject));
A.Group = lower(string(A.Group));
A.Block = upper(string(A.Block));
A.Muscle = upper(string(A.Muscle));
A = A(A.AnalysisWindow_s==3 & ismember(A.Block,["B2","B3"]),:);

C.Subject = upper(string(C.Subject));
C.Group = lower(string(C.Group));
C.Block = upper(string(C.Block));
C = C(C.RMSWindowRequested_ms==50 & ...
    abs(C.AnalysisEnd_s-C.AnalysisStart_s-3)<1e-12 & ...
    ismember(C.Block,["B2","B3"]),:);

assert(height(A)==1614, ...
    'Amplitud: se esperaban 1.614 filas (807 trials x 2 musculos).');
assert(numel(unique(A.TrialKey))==807, ...
    'Amplitud: se esperaban 807 trials B2/B3 unicos.');
assert(height(C)==807 && numel(unique(C.TrialKey))==807, ...
    'Coactivacion: se esperaban 807 trials B2/B3 unicos.');
assert(numel(unique(A.Subject))==27 && numel(unique(C.Subject))==27, ...
    'Se esperaban 27 participantes en ambas fuentes.');
assert(all(abs(C.AnalysisStart_s-0.2)<1e-12 & ...
           abs(C.AnalysisEnd_s-3.2)<1e-12), ...
    'La fuente final de coactivacion debe corresponder a 0.2-3.2 s.');
assert(all(ismember(unique(A.Group),["placebo","anestesia"])) && ...
       all(ismember(unique(C.Group),["placebo","anestesia"])), ...
    'Existen etiquetas de grupo no reconocidas.');

PA.Muscle = upper(string(PA.Muscle));
PA.Metric = string(PA.Metric);
PA.Within = lower(string(PA.Within));
PA.Comparison = string(PA.Comparison);
PC.Muscle = upper(string(PC.Muscle));
PC.Metric = string(PC.Metric);
PC.Within = lower(string(PC.Within));
PC.Comparison = string(PC.Comparison);

style.placebo = [0.85 0.60 0.15];
style.anesthesia = [0.25 0.60 0.80];
style.blockMix = [0.22 0.56];
style.boxWidth = 0.28*0.75;
style.pointSize = 6;
style.pairLineWidth = 0.5;
style.pairLineColor = [0.82 0.82 0.82];
style.modelOffset = 0.15;
style.jitterWidth = 0.09;
style.positions = [0.82 1.18;1.82 2.18];
style.zero = [0.68 0.68 0.68];
style.font = 'Arial';
style.panelLetterFontSize = 18;

Dta = A(A.Muscle=="TA",:);
Dgm = A(A.Muscle=="GM",:);
assert(height(Dta)==807 && height(Dgm)==807, ...
    'Cada musculo debe contener los mismos 807 trials B2/B3.');

[Sta,Eta,lmeTA,maxDiffTA] = localPreparePanel( ...
    Dta,'RMS_dlog',"TA RMS","logratio",PA,"TA",style);
[Sgm,Egm,lmeGM,maxDiffGM] = localPreparePanel( ...
    Dgm,'RMS_dlog',"GM RMS","logratio",PA,"GM",style);
[Scci,Ecci,lmeCCI,maxDiffCCI] = localPreparePanel( ...
    C,'CCI_Rudolph_Mean_dB1',"TA--GM coactivation","difference", ...
    PC,"TA_GM",style);

assert(height(Sta)==54 && height(Sgm)==54 && height(Scci)==54, ...
    'Cada panel debe contener 27 participantes x 2 bloques.');
maxPosthocDifference = max([maxDiffTA,maxDiffGM,maxDiffCCI]);
assert(maxPosthocDifference<1e-9, ...
    'Las estimaciones del grafico no reproducen el post hoc final.');
sigTA = localPosthocRow(PA,"TA","RMS_dlog","placebo");
sigGM = localPosthocRow(PA,"GM","RMS_dlog","placebo");
sigCCI = localPosthocRow(PC,"TA_GM", ...
    "CCI_Rudolph_Mean_dB1","anestesia");
nonsigTA = localPosthocRow(PA,"TA","RMS_dlog","anestesia");
nonsigGM = localPosthocRow(PA,"GM","RMS_dlog","anestesia");
nonsigCCI = localPosthocRow(PC,"TA_GM", ...
    "CCI_Rudolph_Mean_dB1","placebo");
assert(sigTA.pValue_HolmAll4<0.05 && ...
    sigGM.pValue_HolmAll4<0.05 && ...
    sigCCI.pValue_HolmAll4<0.05 && ...
    nonsigTA.pValue_HolmAll4>=0.05 && ...
    nonsigGM.pValue_HolmAll4>=0.05 && ...
    nonsigCCI.pValue_HolmAll4>=0.05, ...
    'La seleccion de corchetes ya no coincide con los P de Holm.');

[amplitudeLimits,amplitudeAnnotations] = localPlotLimits( ...
    {Sta,Sgm},{Eta,Egm},["placebo","placebo"]);
[cciLimits,cciAnnotation] = localPlotLimits( ...
    {Scci},{Ecci},"anestesia");

percentTicks = [-75 -50 -25 0 50 100 200 300];
candidateTicks = log1p(percentTicks/100);
insideLimits = candidateTicks>=amplitudeLimits(1) & ...
    candidateTicks<=amplitudeLimits(2);
amplitudeTicks = candidateTicks(insideLimits);
amplitudeTickLabels = localPercentLabels(percentTicks(insideLimits));
cciLimits(1) = 4*floor(cciLimits(1)/4);
cciTicks = 4*(ceil(cciLimits(1)/4):floor(cciLimits(2)/4));

fig = figure('Color','w','Position',[60 70 1900 860]);
layout = tiledlayout(fig,1,3,'TileSpacing','loose','Padding','compact');
layout.OuterPosition = [0.035 0.11 0.93 0.85];

ax1 = nexttile(layout);
hLegend = localPlotPanel(ax1,Sta,Eta,'a','TA RMS', ...
    'Change relative to Baseline (%)',amplitudeLimits,amplitudeTicks, ...
    amplitudeTickLabels,"placebo",sigTA.pValue_HolmAll4, ...
    amplitudeAnnotations(1),style);

ax2 = nexttile(layout);
localPlotPanel(ax2,Sgm,Egm,'b','GM RMS', ...
    '',amplitudeLimits,amplitudeTicks, ...
    amplitudeTickLabels,"placebo",sigGM.pValue_HolmAll4, ...
    amplitudeAnnotations(2),style);

ax3 = nexttile(layout);
localPlotPanel(ax3,Scci,Ecci,'c','TA–GM coactivation', ...
    'Change in CCI from Baseline (a.u.)',cciLimits,cciTicks,[], ...
    "anestesia",sigCCI.pValue_HolmAll4,cciAnnotation,style);

linkaxes([ax1 ax2],'y');
lg = legend(ax1,hLegend,{'Placebo (n = 15)','Anesthesia (n = 12)'}, ...
    'Orientation','horizontal','NumColumns',2,'Box','off', ...
    'FontName',style.font,'FontSize',21);
lg.Layout.Tile = 'north';

set(fig,'Units','centimeters','Position',[2 2 18.3 7]);
drawnow;
exportgraphics(fig,figurePNG,'Resolution',350,'BackgroundColor','white');
exportgraphics(fig,figurePDF,'ContentType','vector','BackgroundColor','white');
savefig(fig,figureFIG);

copyfile(figurePNG,fullfile(traceDir,[figureBase '.png']),'f');
copyfile(figurePDF,fullfile(traceDir,[figureBase '.pdf']),'f');
copyfile(figureFIG,fullfile(traceDir,[figureBase '.fig']),'f');

PlotQC = [Eta;Egm;Ecci];
writetable(PlotQC,qcFile);
save(modelFile,'lmeTA','lmeGM','lmeCCI','Sta','Sgm','Scci', ...
    'Eta','Egm','Ecci','maxPosthocDifference','-v7.3');

taRow = localPosthocRow(PA,"TA","RMS_dlog","placebo");
gmRow = localPosthocRow(PA,"GM","RMS_dlog","placebo");
cciRow = localPosthocRow(PC,"TA_GM", ...
    "CCI_Rudolph_Mean_dB1","anestesia");

taEstimate = 100*(exp(taRow.Estimate)-1);
taLow = 100*(exp(taRow.CI95_Lower)-1);
taHigh = 100*(exp(taRow.CI95_Upper)-1);
gmEstimate = 100*(exp(gmRow.Estimate)-1);
gmLow = 100*(exp(gmRow.CI95_Lower)-1);
gmHigh = 100*(exp(gmRow.CI95_Upper)-1);

fid = fopen(captionFile,'w');
assert(fid>0,'No se pudo crear el archivo de caption.');
cleanupCaption = onCleanup(@() fclose(fid));
fprintf(fid,'LOWER-LIMB sEMG CHANGES RELATIVE TO BASELINE\n');
fprintf(fid,['Participant-level No-chew and Chew distributions are shown for (a) tibialis ' ...
    'anterior RMS, (b) medial gastrocnemius RMS, and (c) mean Rudolph TA-GM ' ...
    'co-contraction index. Lighter solid boxes denote No-chew and darker solid ' ...
    'boxes Chew. Circles denote placebo and squares anesthesia. Each point ' ...
    'is one participant-by-block mean of the available trials in the model ' ...
    'scale; thin gray lines join the same participant across No-chew and Chew. ' ...
    'Box center lines denote medians, boxes the interquartile range, and ' ...
    'whiskers values within 1.5 times the interquartile range. All participant ' ...
    'values, including values outside the whiskers, are shown. Panels a-b ' ...
    'use log-ratio coordinates with ticks labelled as percentage changes ' ...
    'from Baseline; the mean log-ratio is plotted rather than the arithmetic mean ' ...
    'of trial-level percentages. Black points next to boxes denote fixed-' ...
    'effects cell means from the trial-level REML LMM, with nominal 95%% ' ...
    'confidence intervals for the means. Models used all 807 No-chew/Chew trials, ' ...
    'Group, Block, their interaction, and a participant random intercept. ' ...
    'Coactivation values are absolute changes from Baseline, calculated from ' ...
    'RMS50 envelopes over 0.2-3.2 s after SLST_onset. In placebo, TA RMS ' ...
    'increased by %.1f%% (95%% CI, %.1f to %.1f%%; Holm-adjusted P=%.3f) ' ...
    'and GM RMS increased by %.1f%% (95%% CI, %.1f to %.1f%%; Holm-adjusted ' ...
    'P=%.3f). In anesthesia, mean Rudolph CCI increased by %.3f units ' ...
    '(95%% CI, %.3f to %.3f; Holm-adjusted P=%.3f). Brackets show the ' ...
    'significant within-group Chew - No-chew contrasts, adjusted by Holm across ' ...
    'the four simple contrasts within each muscle-metric analysis. Printed ' ...
    'P values use three decimals. The dashed line denotes no change from Baseline. ' ...
    'CCI, co-contraction index; GM, medial gastrocnemius; RMS, root mean ' ...
    'square; TA, tibialis anterior.\n'], ...
    taEstimate,taLow,taHigh,taRow.pValue_HolmAll4, ...
    gmEstimate,gmLow,gmHigh,gmRow.pValue_HolmAll4, ...
    cciRow.Estimate,cciRow.CI95_Lower,cciRow.CI95_Upper, ...
    cciRow.pValue_HolmAll4);
clear cleanupCaption;
copyfile(captionFile,fullfile(traceDir, ...
    [figureBase '_caption_info.txt']),'f');

fprintf('\n=== CONTROL PRINCIPAL ===\n');
fprintf('Participantes: 27 (12 anestesia, 15 placebo)\n');
fprintf('Trials por LMM: 807 (No-chew y Chew como filas separadas)\n');
fprintf('Medias participante x bloque por panel: 54\n');
fprintf('Paneles: TA RMS, GM RMS y CCI Rudolph medio\n');
fprintf('Eje X: placebo No-chew, placebo Chew, anestesia No-chew, anestesia Chew\n');
fprintf('Maxima diferencia frente al post hoc final: %.12g\n', ...
    maxPosthocDifference);
fprintf('Paneles a-b: escala log-ratio; ticks en porcentaje.\n');
fprintf('Puntos negros: medias de celda LMM e IC95 nominales.\n');
fprintf('P anotados: Holm, tres decimales, sin asteriscos.\n');
fprintf('Coactivacion: RMS50, 0.2-3.2 s desde SLST_onset.\n');

fprintf('\nPASO EMG 13 COMPLETADO.\n');
fprintf('PDF vectorial:\n  %s\n',figurePDF);
fprintf('PNG 350 dpi:\n  %s\n',figurePNG);
fprintf('Archivo MATLAB:\n  %s\n',figureFIG);
fprintf('Caption:\n  %s\n',captionFile);
fprintf('Control del plot:\n  %s\n',qcFile);

function localAssertVariables(T,required,label)
missing = setdiff(required,T.Properties.VariableNames);
if ~isempty(missing)
    error('%s no contiene: %s',label,strjoin(missing,', '));
end
end

function [S,E,lme,maxPosthocDifference] = localPreparePanel( ...
        D,metric,panelName,displayKind,posthoc,muscle,style)
metric = char(metric);
assert(all(isfinite(D.(metric))), ...
    '%s contiene valores no finitos.',metric);

M = table(double(D.(metric)),categorical(D.Subject), ...
    categorical(D.Group,{'placebo','anestesia'}), ...
    categorical(D.Block,{'B2','B3'}), ...
    'VariableNames',{'Y','Subject','Group','Block'});
lme = fitlme(M,'Y ~ Group*Block + (1|Subject)', ...
    'FitMethod','REML','DummyVarCoding','reference');

[G,subject,group,block] = findgroups( ...
    string(D.Subject),string(D.Group),string(D.Block));
meanAnalysis = splitapply(@mean,double(D.(metric)),G);
nTrials = splitapply(@numel,double(D.(metric)),G);
if displayKind=="logratio"
    displayValue = meanAnalysis;
    unit = repmat("log ratio to B1; percent-labelled axis",numel(meanAnalysis),1);
else
    displayValue = meanAnalysis;
    unit = repmat("difference from B1",numel(meanAnalysis),1);
end
S = table(subject,group,block,nTrials,meanAnalysis,displayValue,unit, ...
    'VariableNames',{'Subject','Group','Block','NTrials', ...
    'MeanAnalysisScale','DisplayValue','DisplayUnit'});

groups = ["placebo","anestesia"];
blocks = ["B2","B3"];
rows = cell(4,12);
displayCI = nan(4,2);
ir = 0;
beta = fixedEffects(lme);
V = lme.CoefficientCovariance;
names = string(lme.CoefficientNames);
for ig = 1:2
    for ib = 1:2
        c = localCellContrast(names,groups(ig),blocks(ib));
        estimate = c*beta;
        se = sqrt(c*V*c');
        [~,~,~,df2] = coefTest(lme,c);
        critical = tinv(0.975,df2);
        lower = estimate-critical*se;
        upper = estimate+critical*se;
        if displayKind=="logratio"
            displayEstimate = estimate;
            displayLower = lower;
            displayUpper = upper;
            unit = "log ratio to B1; percent-labelled axis";
        else
            displayEstimate = estimate;
            displayLower = lower;
            displayUpper = upper;
            unit = "difference from B1";
        end
        idx = S.Group==groups(ig) & S.Block==blocks(ib);
        ir = ir+1;
        rows(ir,:) = {string(panelName),string(muscle),string(metric), ...
            groups(ig),blocks(ib),sum(S.NTrials(idx)),sum(idx), ...
            estimate,lower,upper,displayEstimate,unit};
        displayCI(ir,:) = [displayLower,displayUpper];
    end
end
E = cell2table(rows,'VariableNames',{'Panel','Muscle','Metric','Group', ...
    'Block','NTrials','NSubjects','EstimateAnalysisScale', ...
    'CI95_LowerAnalysisScale','CI95_UpperAnalysisScale', ...
    'DisplayEstimate','DisplayUnit'});
E.DisplayCI95_Lower = displayCI(:,1);
E.DisplayCI95_Upper = displayCI(:,2);

maxPosthocDifference = 0;
for ig = 1:2
    cB2 = localCellContrast(names,groups(ig),"B2");
    cB3 = localCellContrast(names,groups(ig),"B3");
    estimate = (cB3-cB2)*beta;
    row = localPosthocRow(posthoc,muscle,string(metric),groups(ig));
    maxPosthocDifference = max(maxPosthocDifference, ...
        abs(estimate-row.Estimate));
end

assert(~isempty(style.font),'La fuente del grafico no puede estar vacia.');
end

function c = localCellContrast(names,group,block)
c = zeros(1,numel(names));
idxIntercept = find(names=="(Intercept)",1);
assert(~isempty(idxIntercept),'No se encontro el intercepto del LMM.');
c(idxIntercept) = 1;

if group=="anestesia"
    idxGroup = find(names=="Group_anestesia",1);
    assert(~isempty(idxGroup),'No se encontro Group_anestesia.');
    c(idxGroup) = 1;
end
if block=="B3"
    idxBlock = find(names=="Block_B3",1);
    assert(~isempty(idxBlock),'No se encontro Block_B3.');
    c(idxBlock) = 1;
end
if group=="anestesia" && block=="B3"
    candidates = ["Group_anestesia:Block_B3", ...
        "Block_B3:Group_anestesia"];
    idxInteraction = find(ismember(names,candidates),1);
    assert(~isempty(idxInteraction),'No se encontro la interaccion B3.');
    c(idxInteraction) = 1;
end
end

function row = localPosthocRow(P,muscle,metric,group)
idx = string(P.Muscle)==string(muscle) & ...
    string(P.Metric)==string(metric) & ...
    lower(string(P.Within))==lower(string(group)) & ...
    string(P.Comparison)=="B3-B2";
row = P(idx,:);
assert(height(row)==1, ...
    'No se encontro un unico post hoc para %s, %s, %s.', ...
    muscle,metric,group);
end

function hLegend = localPlotPanel(ax,S,E,panelLetter,panelTitle, ...
        yLabel,yLimits,yTickValues,yTickLabels,significantGroup,pHolm, ...
        bracketLayout,style)
hold(ax,'on');
assert(isscalar(pHolm) && isfinite(pHolm) && pHolm<0.05, ...
    'El P de Holm debe corresponder al contraste significativo.');

groups = ["placebo","anestesia"];
blocks = ["B2","B3"];
colors = [style.placebo;style.anesthesia];
markers = {'o','s'};
positions = style.positions;
hLegend = gobjects(2,1);
expectedN = [15 12];
jitterStream = RandStream('mt19937ar','Seed',17);

pairedX = cell(2,1);
pairedY = cell(2,1);
for ig = 1:2
    subjects = sort(unique(S.Subject(S.Group==groups(ig))));
    assert(numel(subjects)==expectedN(ig), ...
        'Numero inesperado de participantes en %s.',groups(ig));
    offsets = (rand(jitterStream,numel(subjects),1)-0.5)*style.jitterWidth;
    pairedX{ig} = zeros(numel(subjects),2);
    pairedY{ig} = zeros(numel(subjects),2);
    for isub = 1:numel(subjects)
        for ib = 1:2
            idx = S.Subject==subjects(isub) & ...
                S.Group==groups(ig) & S.Block==blocks(ib);
            assert(sum(idx)==1, ...
                'Falta una media unica de %s, %s.',subjects(isub),blocks(ib));
            pairedX{ig}(isub,ib) = positions(ig,ib)+offsets(isub);
            pairedY{ig}(isub,ib) = S.MeanAnalysisScale(idx);
        end
        plot(ax,pairedX{ig}(isub,:),pairedY{ig}(isub,:),'-', ...
            'Color',style.pairLineColor,'LineWidth',style.pairLineWidth, ...
            'HandleVisibility','off');
    end
end

yline(ax,0,'--','Color',style.zero,'LineWidth',1.5, ...
    'HandleVisibility','off');

for ig = 1:2
    for ib = 1:2
        idx = S.Group==groups(ig) & S.Block==blocks(ib);
        values = S.MeanAnalysisScale(idx);
        assert(all(isfinite(values)) && numel(values)==expectedN(ig), ...
            'Faltan valores para una caja de %s %s.',groups(ig),blocks(ib));
        fillColor = (1-style.blockMix(ib))*[1 1 1] + ...
            style.blockMix(ib)*colors(ig,:);
        localSolidBox(ax,positions(ig,ib),values,style.boxWidth, ...
            fillColor,colors(ig,:));
    end
end

for ig = 1:2
    for ib = 1:2
        plot(ax,pairedX{ig}(:,ib),pairedY{ig}(:,ib),markers{ig}, ...
            'LineStyle','none','MarkerSize',style.pointSize, ...
            'MarkerFaceColor',colors(ig,:),'MarkerEdgeColor',colors(ig,:), ...
            'LineWidth',0.7,'HandleVisibility','off');
        localPlotModelMean(ax,E,groups(ig),blocks(ib), ...
            positions(ig,ib)+style.modelOffset);
    end
    hLegend(ig) = plot(ax,nan,nan,markers{ig},'MarkerSize',12, ...
        'MarkerFaceColor',colors(ig,:), ...
        'MarkerEdgeColor',colors(ig,:),'LineWidth',1.5);
end

igSig = find(groups==significantGroup,1);
assert(~isempty(igSig),'Grupo significativo no reconocido.');
yBracket = bracketLayout.BracketY;
hBracket = bracketLayout.BracketHeight;
xBracket = positions(igSig,:);
plot(ax,[xBracket(1),xBracket(1),xBracket(2),xBracket(2)], ...
    [yBracket-hBracket,yBracket,yBracket,yBracket-hBracket], ...
    '-','Color',[0.12 0.12 0.12],'LineWidth',1.7, ...
    'HandleVisibility','off');
text(ax,mean(xBracket),bracketLayout.TextY, ...
    sprintf('\\itP\\rm = %.3f',pHolm), ...
    'HorizontalAlignment','center','VerticalAlignment','bottom', ...
    'FontName',style.font,'FontSize',16,'FontWeight','normal', ...
    'Interpreter','tex');

xlim(ax,[0.52 2.48]);
xticks(ax,reshape(positions',1,[]));
xticklabels(ax,{'No-chew','Chew','No-chew','Chew'});
xtickangle(ax,0);
ylim(ax,yLimits);
yticks(ax,yTickValues);
if ~isempty(yTickLabels)
    yticklabels(ax,yTickLabels);
end
ylabel(ax,yLabel,'FontName',style.font, ...
    'FontSize',22,'FontWeight','bold');
ax.FontName = style.font;
ax.FontSize = 17;
ax.TitleFontSizeMultiplier = 1;
titleText = sprintf( ...
    '\\fontname{Arial Black}\\fontsize{%g}%s\\fontname{Arial}\\fontsize{%g}\\rm %s', ...
    style.panelLetterFontSize,panelLetter,ax.FontSize,panelTitle);
title(ax,titleText,'Interpreter','tex','FontName',style.font, ...
    'FontSize',ax.FontSize,'FontWeight','normal');
ax.TitleHorizontalAlignment = 'left';

groupLabels = {'Placebo','Anesthesia'};
for ig = 1:2
    xNormalized = (mean(positions(ig,:))-0.52)/(2.48-0.52);
    text(ax,xNormalized,-0.075,groupLabels{ig},'Units','normalized', ...
        'HorizontalAlignment','center','VerticalAlignment','top', ...
        'FontName',style.font,'FontSize',17,'FontWeight','normal', ...
        'Interpreter','none','Clipping','off');
end
ax.FontName = style.font;
ax.FontSize = 17;
ax.LineWidth = 1.35;
ax.TickDir = 'out';
ax.TickLength = [0.012 0.012];
ax.Box = 'off';
ax.Layer = 'top';
grid(ax,'off');
end

function localSolidBox(ax,x,values,width,fillColor,edgeColor)
quartiles = prctile(values,[25 75]);
iqrValue = quartiles(2)-quartiles(1);
lowerFence = quartiles(1)-1.5*iqrValue;
upperFence = quartiles(2)+1.5*iqrValue;
tolerance = 10*eps(max(1,max(abs(values))));
inside = values(values>=lowerFence-tolerance & values<=upperFence+tolerance);
assert(~isempty(inside),'No existen valores dentro de los whiskers.');
lowWhisker = min(inside);
highWhisker = max(inside);
halfWidth = width/2;
capWidth = width/4;

plot(ax,[x x],[lowWhisker quartiles(1)],'-', ...
    'Color',edgeColor,'LineWidth',1.7,'HandleVisibility','off');
plot(ax,[x x],[quartiles(2) highWhisker],'-', ...
    'Color',edgeColor,'LineWidth',1.7,'HandleVisibility','off');
plot(ax,[x-capWidth x+capWidth],[lowWhisker lowWhisker],'-', ...
    'Color',edgeColor,'LineWidth',1.7,'HandleVisibility','off');
plot(ax,[x-capWidth x+capWidth],[highWhisker highWhisker],'-', ...
    'Color',edgeColor,'LineWidth',1.7,'HandleVisibility','off');
patch(ax,[x-halfWidth x+halfWidth x+halfWidth x-halfWidth], ...
    [quartiles(1) quartiles(1) quartiles(2) quartiles(2)], ...
    fillColor,'EdgeColor',edgeColor,'LineWidth',1.7, ...
    'HandleVisibility','off');
medianHalfWidth = 0.115*0.75;
plot(ax,[x-medianHalfWidth x+medianHalfWidth], ...
    [median(values) median(values)],'-','Color',[0.12 0.12 0.12], ...
    'LineWidth',2.0,'HandleVisibility','off');
end

function localPlotModelMean(ax,E,group,block,x)
idx = E.Group==group & E.Block==block;
assert(sum(idx)==1,'No existe una media LMM unica para %s %s.',group,block);
mu = E.EstimateAnalysisScale(idx);
lo = E.CI95_LowerAnalysisScale(idx);
hi = E.CI95_UpperAnalysisScale(idx);
assert(all(isfinite([mu lo hi])) && lo<=mu && mu<=hi, ...
    'Media o IC95 del LMM invalidos.');
errorbar(ax,x,mu,mu-lo,hi-mu,'o','LineStyle','none', ...
    'Color',[0 0 0],'MarkerFaceColor',[0 0 0], ...
    'MarkerEdgeColor',[0 0 0],'MarkerSize',6,'LineWidth',1.35, ...
    'CapSize',8,'HandleVisibility','off');
end

function [limits,annotations] = localPlotLimits( ...
        summaryTables,estimateTables,significantGroups)
values = 0;
for k = 1:numel(summaryTables)
    S = summaryTables{k};
    E = estimateTables{k};
    values = [values; S.MeanAnalysisScale(:); ...
        E.CI95_LowerAnalysisScale(:); E.CI95_UpperAnalysisScale(:)]; %#ok<AGROW>
end
assert(all(isfinite(values)) && ~isempty(values),'Limites del plot invalidos.');
lower = min(values);
upper = max(values);
span = upper-lower;
if span<=0
    span = max(1,abs(upper));
end

annotations = repmat(struct('BracketY',NaN,'BracketHeight',NaN, ...
    'TextY',NaN),numel(summaryTables),1);
requiredTop = upper+0.025*span;
for k = 1:numel(summaryTables)
    S = summaryTables{k};
    E = estimateTables{k};
    pairValues = [S.MeanAnalysisScale(S.Group==significantGroups(k)); ...
        E.CI95_UpperAnalysisScale(E.Group==significantGroups(k))];
    assert(~isempty(pairValues) && all(isfinite(pairValues)), ...
        'Faltan datos para situar el corchete.');
    pairMax = max(pairValues);
    annotations(k).BracketHeight = 0.018*span;
    annotations(k).BracketY = pairMax+0.025*span+ ...
        annotations(k).BracketHeight;
    annotations(k).TextY = annotations(k).BracketY+0.012*span;
    requiredTop = max(requiredTop,annotations(k).TextY+0.055*span);
end
limits = [lower-0.035*span,requiredTop];
end

function labels = localPercentLabels(percentValues)
labels = cell(size(percentValues));
for k = 1:numel(percentValues)
    p = percentValues(k);
    if p<0
        labels{k} = sprintf('−%g%%',abs(p));
    elseif p>0
        labels{k} = sprintf('+%g%%',p);
    else
        labels{k} = '0%';
    end
end
end
