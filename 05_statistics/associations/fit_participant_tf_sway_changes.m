% Modelos proporcionales por participante: ROI completa + cuatro bandas, con sensibilidad robusta.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;
fprintf('\n=== IT1: ROI Y CUATRO BANDAS, SWAY EN ESCALA PROPORCIONAL ===\n');

scriptDir=fileparts(mfilename('fullpath'));
assert(~isempty(scriptDir),'Guarde y ejecute este archivo .m desde MATLAB.');
finalRoot = slst_path('final');
sourceRoot=fullfile(finalRoot,'Iteracion_1','02_resultados', ...
    'asociacion_sway_TF_B2B3');
areaFile=fullfile(sourceRoot,'ROI_cambio_por_sujeto', ...
    'IT1_ASOC_TF_03_matched_trials.csv');
bandFile=fullfile(sourceRoot,'bandas','IT1_ASOC_TF_02_matched_trials.csv');
roiRefFile=fullfile(sourceRoot,'ROI_cambio_por_sujeto', ...
    'IT1_ASOC_TF_03_associations.csv');
legacyRoot=fullfile(finalRoot,'03_resultados','integracion_posturo_semg', ...
    'TF_sway_por_bandas');
bandRefFile=fullfile(legacyRoot,'LM_TF_band_B3B2_subject_change_associations.csv');
changeRefFile=fullfile(legacyRoot,'TF_sway_B3B2_subject_change_data.csv');
for file={areaFile,bandFile,roiRefFile,bandRefFile,changeRefFile}
    assert(isfile(file{1}),'Falta la fuente:\n%s',file{1});
end
resultDir=fullfile(sourceRoot,'ROI_y_bandas_cambio_log_v2');
figureDir=fullfile(finalRoot,'Iteracion_1','03_figuras', ...
    'asociacion_sway_TF_B2B3','ROI_y_bandas_cambio_log_v2');
base='Fig_TA_TF_sway_ROI_and_bands_B3B2_log_v2';
prefix='IT1_ASOC_TF_ROI_and_bands_B3B2_log_v2';
names=["Whole ROI (20-200 Hz)";"20-40 Hz";"40-80 Hz"; ...
    "80-120 Hz";"120-200 Hz"];
powerNames={'ROI_Mean_dB','TFMean_20_40_dB','TFMean_40_80_dB', ...
    'TFMean_80_120_dB','TFMean_120_200_dB'};
A=localKeys(readtable(areaFile,'TextType','string'));
B=localKeys(readtable(bandFile,'TextType','string'));
localRequire(A,{'Area95_cm2','ROI_Mean_dB'});
localRequire(B,[powerNames(2:5),{'area95_exc_cm2_dlogB1'}]);
A=sortrows(A,'TrialKey'); B=sortrows(B,'TrialKey');
assert(height(A)==781 && height(B)==781 && ...
    numel(unique(A.TrialKey))==781 && numel(unique(B.TrialKey))==781, ...
    'Se esperaban 781 trials unicos por fuente.');
for field=["TrialKey","Subject","Group","Block"]
    assert(isequal(A.(char(field)),B.(char(field))), ...
        'Las fuentes no coinciden por %s.',field);
end
assert(all(ismember(A.Group,["placebo","anestesia"])) && ...
    all(ismember(A.Block,["B2","B3"])) && ...
    all(isfinite(A.Area95_cm2) & A.Area95_cm2>0), ...
    'Grupos, bloques o areas invalidos.');
for k=2:5
    A.(powerNames{k})=double(B.(powerNames{k}));
end
for k=1:5
    assert(all(isfinite(A.(powerNames{k}))),'Potencia no finita: %s.',names(k));
end
assert(all(isfinite(B.area95_exc_cm2_dlogB1)), ...
    'Hay valores no finitos en el control logaritmico por trial.');
A.LogArea=log(double(A.Area95_cm2));
A.LogAreaB1Check=double(B.area95_exc_cm2_dlogB1);
[SubjectBlock,Changes]=localChanges(A,powerNames);
assert(sum(Changes.Group=="placebo")==15 && ...
    sum(Changes.Group=="anestesia")==12,'Se esperaban 15 placebo y 12 anestesia.');
b1CancellationError=max(abs(Changes.DeltaLogArea-Changes.DeltaLogAreaB1Check));
assert(b1CancellationError<1e-8, ...
    'La referencia B1 no cancela como se esperaba. Revise los trials.');

formula='DeltaLogArea ~ DeltaPower_z + Group';
Models=cell(5,1); RobustModels=cell(5,1); Predictions=cell(5,1);
Results=table(); Diagnostics=table(); PlotData=table();
for k=1:5
    x=Changes.(sprintf('DeltaPower_%d_dB',k));
    xMean=mean(x); xSD=std(x,0);
    assert(all(isfinite(x)) && isfinite(xSD) && xSD>0,'Predictor invalido.');
    D=table(Changes.DeltaLogArea,(x-xMean)/xSD, ...
        categorical(Changes.Group,{'placebo','anestesia'}), ...
        'VariableNames',{'DeltaLogArea','DeltaPower_z','Group'});
    Models{k}=fitlm(D,formula);
    RobustModels{k}=fitlm(D,formula,'RobustOpts','on');
    lm=Models{k};
    assert(lm.NumObservations==27 && lm.DFE==24,'N o df del modelo inesperados.');
    [beta,lo,hi,se,t,p]=localCoefficient(lm,'DeltaPower_z');
    row=table(names(k),27,xMean,xSD,beta,lo,hi,se,t,lm.DFE,p, ...
        100*expm1(beta),100*expm1(lo),100*expm1(hi), ...
        beta/xSD,lo/xSD,hi/xSD,lm.Rsquared.Adjusted,string(formula), ...
        'VariableNames',{'Region','NSubjects','Mean_DeltaPower_dB', ...
        'SD_DeltaPower_dB','Beta_log_perSD','CI95Lower_log_perSD', ...
        'CI95Upper_log_perSD','SE','TStatistic','DF','PValue', ...
        'PercentRatioDifference_perSD','CI95Lower_percent','CI95Upper_percent', ...
        'Beta_log_perdB','CI95Lower_log_perdB','CI95Upper_log_perdB', ...
        'AdjustedR2','Formula'});
    Results=[Results;row]; %#ok<AGROW>
    [rb,~,~,~,~,rp]=localCoefficient(RobustModels{k},'DeltaPower_z');
    cooks=double(lm.Diagnostics.CooksDistance);
    Diagnostics=[Diagnostics;table(names(k),max(cooks),sum(cooks>4/27), ...
        rb,100*expm1(rb),rp,'VariableNames',{'Region','MaxCooksDistance', ...
        'NCooksAbove4overN','RobustBeta_log_perSD','RobustPercent_perSD', ...
        'RobustP_approximate_unadjusted'})]; %#ok<AGROW>
    rows=table(Changes.Subject,Changes.Group,repmat(names(k),27,1), ...
        Changes.N_B2,Changes.N_B3,x,(x-xMean)/xSD, ...
        Changes.DeltaLogArea,100*expm1(Changes.DeltaLogArea), ...
        'VariableNames',{'Subject','Group','Region','N_B2','N_B3', ...
        'DeltaPower_dB','DeltaPower_z','DeltaLogArea','GeometricAreaChange_percent'});
    PlotData=[PlotData;rows]; %#ok<AGROW>
    Predictions{k}=localPredictions(lm,x,xMean,xSD);
end
Results.QValue_FDR4=[NaN;localBH(Results.PValue(2:5))];
Results.Significant_FDR4=[false;Results.QValue_FDR4(2:5)<0.05];
Results.InferenceFamily=["Whole ROI: nominal P, existing log-scale analysis"; ...
    repmat("BH-FDR across four band tests only",4,1)];

BandRef=readtable(bandRefFile,'TextType','string');
ChangeRef=readtable(changeRefFile,'TextType','string');
ROIRef=readtable(roiRefFile,'TextType','string');
localRequire(BandRef,{'Band','Beta','pValue','qValue_FDR4','SD_DeltaPower_dB'});
localRequire(ChangeRef,{'Subject','Group','Band','DeltaLogArea_B3minusB2', ...
    'DeltaPower_dB_B3minusB2','NTrials_B2','NTrials_B3'});
localRequire(ROIRef,{'Analysis','Beta_per1dB','PValue'});
BandRef.Band=localBandNames(BandRef.Band);
ChangeRef.Band=localBandNames(ChangeRef.Band);
ChangeRef.Subject=upper(strtrim(string(ChangeRef.Subject)));
ChangeRef.Group=lower(strtrim(string(ChangeRef.Group)));
assert(height(BandRef)==4 && height(ChangeRef)==108, ...
    'El control debe contener cuatro modelos y 108 cambios.');
maxChangeError=0; maxResultError=0;
for k=2:5
    old=sortrows(ChangeRef(ChangeRef.Band==names(k),:),'Subject');
    assert(height(old)==27 && isequal(old.Subject,Changes.Subject) && ...
        isequal(old.Group,Changes.Group) && ...
        isequal(double(old.NTrials_B2),Changes.N_B2) && ...
        isequal(double(old.NTrials_B3),Changes.N_B3), ...
        'No se reproducen los participantes/trials historicos de %s.',names(k));
    errors=[abs(double(old.DeltaLogArea_B3minusB2)-Changes.DeltaLogArea); ...
        abs(double(old.DeltaPower_dB_B3minusB2)- ...
        Changes.(sprintf('DeltaPower_%d_dB',k)))];
    maxChangeError=max(maxChangeError,max(errors));
    oldR=BandRef(BandRef.Band==names(k),:);
    assert(height(oldR)==1,'Control de banda duplicado o ausente.');
    maxResultError=max(maxResultError,max(abs([ ...
        Results.Beta_log_perSD(k)-double(oldR.Beta), ...
        Results.PValue(k)-double(oldR.pValue), ...
        Results.QValue_FDR4(k)-double(oldR.qValue_FDR4), ...
        Results.SD_DeltaPower_dB(k)-double(oldR.SD_DeltaPower_dB)])));
end
oldROI=ROIRef(string(ROIRef.Analysis)=="Sensitivity_log_area",:);
assert(height(oldROI)==1,'No se encontro el ajuste logaritmico de ROI completa.');
roiResultError=max(abs([Results.Beta_log_perdB(1)-double(oldROI.Beta_per1dB), ...
    Results.PValue(1)-double(oldROI.PValue)]));
assert(maxChangeError<1e-8 && maxResultError<1e-8 && roiResultError<1e-8, ...
    'Los nuevos ajustes no reproducen los resultados logaritmicos existentes.');
QC=table(781,27,54,b1CancellationError,maxChangeError,maxResultError,roiResultError, ...
    'VariableNames',{'NMatchedTrials','NParticipants','NParticipantBlocks', ...
    'B1CancellationMaxError','BandChangesMaxError','BandResultsMaxError', ...
    'WholeROIResultsMaxError'});

s=localStyle();
xAll=[PlotData.DeltaPower_dB;0];
xLimits=[min(-8,4*floor(min(xAll)/4)),max(8,4*ceil(max(xAll)/4))];
yAll=[100*expm1(Changes.DeltaLogArea);0];
for k=1:5
    for gi=1:2
        yAll=[yAll;Predictions{k}(gi).Lower;Predictions{k}(gi).Upper]; %#ok<AGROW>
    end
end
assert(all(isfinite(yAll)) && min(yAll)>-100,'Predicciones porcentuales invalidas.');
yLimits=[-50 100];
observedY=100*expm1(Changes.DeltaLogArea);
assert(all(observedY>=yLimits(1) & observedY<=yLimits(2)), ...
    'El rango Y solicitado ocultaria puntos: amplie yLimits.');
if any(yAll<yLimits(1) | yAll>yLimits(2))
    warning('IT1:ConfidenceIntervalOutsideDisplay', ...
        ['Parte de las bandas de IC excede el rango visible [-50, 100]%%. ' ...
        'No se excluyen datos ni se modifican modelos o intervalos.']);
end
fig=figure('Color','w','Units','centimeters','Position',[2 2 s.WidthCm s.HeightCm], ...
    'PaperPositionMode','auto');
layout=tiledlayout(fig,3,6,'TileSpacing','loose','Padding','loose');
panelStartTile=[2 7 10 13 16];
panelColumnSpan=[4 3 3 3 3];
axesHandles=gobjects(5,1); legendHandles=gobjects(2,1);
for k=1:5
    ax=nexttile(layout,panelStartTile(k),[1 panelColumnSpan(k)]);
    axesHandles(k)=ax;
    rows=PlotData(PlotData.Region==names(k),:);
    keys=localPanel(ax,rows,Predictions{k},Results(k,:),s, ...
        xLimits,yLimits,char('a'+k-1),k==1 || k>=4,k==1 || mod(k,2)==0);
    if k==1; legendHandles=keys; end
end
linkaxes(axesHandles,'xy');
title(layout,'TA power changes and proportional sway-area changes from B2 to B3', ...
    'FontName',s.FontName,'FontSize',s.TitlePt,'FontWeight','bold','Interpreter','none');
lg=legend(axesHandles(1),legendHandles,{'Placebo (n = 15)','Anesthesia (n = 12)'}, ...
    'Orientation','horizontal','NumColumns',2,'Box','off', ...
    'FontName',s.FontName,'FontSize',s.LegendPt,'Interpreter','none');
lg.Layout.Tile='south';

if ~isfolder(resultDir); mkdir(resultDir); end
if ~isfolder(figureDir); mkdir(figureDir); end
writetable(Results,fullfile(resultDir,[prefix '_associations.csv']));
writetable(Diagnostics,fullfile(resultDir,[prefix '_diagnostics.csv']));
writetable(Changes,fullfile(resultDir,[prefix '_participant_changes.csv']));
writetable(SubjectBlock,fullfile(resultDir,[prefix '_subject_block_means.csv']));
writetable(PlotData,fullfile(resultDir,[prefix '_plot_data.csv']));
writetable(QC,fullfile(resultDir,[prefix '_source_QC.csv']));
save(fullfile(resultDir,[prefix '_models.mat']),'Models','RobustModels', ...
    'Results','Diagnostics','Changes','SubjectBlock','PlotData', ...
    'Predictions','QC','areaFile','bandFile','formula','-v7.3');
pdfFile=fullfile(figureDir,[base '.pdf']);
pngFile=fullfile(figureDir,[base '.png']);
for k=1:5; axesHandles(k).Toolbar.Visible='off'; end
set(fig,'Units','centimeters','Position',[2 2 s.WidthCm s.HeightCm]); drawnow;
fprintf('Tamano al exportar: %.1f x %.1f cm\n',fig.Position(3),fig.Position(4));
exportgraphics(fig,pdfFile,'ContentType','vector','BackgroundColor','white');
exportgraphics(fig,pngFile,'Resolution',350,'BackgroundColor','white');
savefig(fig,fullfile(figureDir,[base '.fig']));
localCaption(fullfile(figureDir,[base '_caption.txt']),Results);
fid=fopen(fullfile(resultDir,[prefix '_analysis_notes.txt']),'w');
assert(fid~=-1,'No se pudo guardar la nota de analisis.');
cleanup=onCleanup(@() fclose(fid));
fprintf(fid,['This figure reorganizes existing participant-level log-scale analyses. ' ...
    'It does not retroactively designate a prospectively specified primary model. ' ...
    'The presentation scale was chosen after review of alternative model scales; ' ...
    'significance in this scale does not establish scale-independent robustness. ' ...
    'The whole-ROI P is nominal. BH-FDR covers four band tests only, not the ' ...
    'whole-ROI test, scale selection, or selection of the cluster ROI.\n']);
clear cleanup;
fprintf('\n=== RESULTADOS LOGARITMICOS REPRODUCIDOS ===\n');
disp(Results(:,{'Region','SD_DeltaPower_dB','PercentRatioDifference_perSD', ...
    'CI95Lower_percent','CI95Upper_percent','PValue','QValue_FDR4'}));
fprintf('ROI completa: P nominal. Bandas: BH-FDR entre cuatro pruebas.\n');
fprintf('IC95 nominales; efecto por SD especifica de cada predictor.\n');
fprintf('Y: cambio de media geometrica; no cambio de media aritmetica.\n');
fprintf('Fuentes reproducidas dentro de tolerancia 1e-8.\n');
fprintf('Resultados: %s\nPDF: %s\nPNG: %s\n',resultDir,pdfFile,pngFile);

function T=localKeys(T)
localRequire(T,{'TrialKey','Subject','Group','Block'});
T.TrialKey=strtrim(string(T.TrialKey));
T.Subject=upper(strtrim(string(T.Subject)));
T.Group=lower(strtrim(string(T.Group)));
T.Block=upper(strtrim(string(T.Block)));
assert(all(~ismissing(T.TrialKey) & strlength(T.TrialKey)>0),'Llaves vacias.');
end

function localRequire(T,names)
missing=setdiff(names,T.Properties.VariableNames);
assert(isempty(missing),'Faltan columnas: %s',strjoin(missing,', '));
end

function out=localBandNames(in)
out=strtrim(string(in));
out=replace(out,string(char(8211)),"-");
out=replace(out,string(char(8212)),"-");
end

function [SB,C]=localChanges(A,powerNames)
subjects=unique(A.Subject,'sorted');
assert(numel(subjects)==27,'Se esperaban 27 participantes.');
subject=strings(54,1); group=subject; block=subject;
N=zeros(54,1); meanLog=N; meanCheck=N; meanPower=zeros(54,5);
blocks=["B2","B3"];
for si=1:27
    gi=unique(A.Group(A.Subject==subjects(si)));
    assert(numel(gi)==1,'Grupo ambiguo.');
    for bi=1:2
        row=2*(si-1)+bi; idx=A.Subject==subjects(si) & A.Block==blocks(bi);
        assert(sum(idx)>=2,'Menos de dos trials validos en un bloque.');
        subject(row)=subjects(si); group(row)=gi; block(row)=blocks(bi);
        N(row)=sum(idx); meanLog(row)=mean(A.LogArea(idx));
        meanCheck(row)=mean(A.LogAreaB1Check(idx));
        for k=1:5; meanPower(row,k)=mean(A.(powerNames{k})(idx)); end
    end
end
assert(sum(N)==781,'No se conservan los 781 trials.');
SB=table(subject,group,block,N,meanLog,'VariableNames', ...
    {'Subject','Group','Block','NTrials','MeanLogArea'});
i2=(1:2:54)'; i3=(2:2:54)';
C=table(subjects,group(i2),N(i2),N(i3),meanLog(i2),meanLog(i3), ...
    meanLog(i3)-meanLog(i2),meanCheck(i3)-meanCheck(i2), ...
    'VariableNames',{'Subject','Group','N_B2','N_B3','MeanLogArea_B2', ...
    'MeanLogArea_B3','DeltaLogArea','DeltaLogAreaB1Check'});
C.GeometricAreaChange_percent=100*expm1(C.DeltaLogArea);
for k=1:5
    SB.(powerNames{k})=meanPower(:,k);
    C.(sprintf('DeltaPower_%d_dB',k))=meanPower(i3,k)-meanPower(i2,k);
end
end

function [beta,lo,hi,se,t,p]=localCoefficient(lm,name)
idx=find(string(lm.CoefficientNames)==string(name));
assert(isscalar(idx),'Coeficiente no encontrado.');
ci=coefCI(lm,0.05);
beta=double(lm.Coefficients.Estimate(idx)); lo=ci(idx,1); hi=ci(idx,2);
se=double(lm.Coefficients.SE(idx)); t=double(lm.Coefficients.tStat(idx));
p=double(lm.Coefficients.pValue(idx));
assert(all(isfinite([beta lo hi se t p])),'Inferencia no finita.');
end

function q=localBH(p)
p=double(p(:));
assert(numel(p)==4 && all(isfinite(p) & p>=0 & p<=1),'Familia FDR invalida.');
[sorted,order]=sort(p); adjusted=sorted.*4./(1:4)';
for k=3:-1:1; adjusted(k)=min(adjusted(k),adjusted(k+1)); end
q=zeros(4,1); q(order)=min(adjusted,1);
end

function P=localPredictions(lm,x,xMean,xSD)
gridX=linspace(min(x),max(x),250)';
groups=["placebo","anestesia"];
P=repmat(struct('Group',"",'X',[],'Mean',[],'Lower',[],'Upper',[]),2,1);
for gi=1:2
    G=categorical(repmat(groups(gi),numel(gridX),1),{'placebo','anestesia'});
    D=table((gridX-xMean)/xSD,G,'VariableNames',{'DeltaPower_z','Group'});
    [pred,ci]=predict(lm,D,'Alpha',0.05,'Prediction','curve');
    P(gi)=struct('Group',groups(gi),'X',gridX,'Mean',100*expm1(pred), ...
        'Lower',100*expm1(ci(:,1)),'Upper',100*expm1(ci(:,2)));
end
end

function s=localStyle()
s.FontName='Arial'; s.WidthCm=20; s.HeightCm=23;
s.TitlePt=17; s.PanelPt=17; s.AxisPt=14; s.TickPt=12;
s.LegendPt=11; s.NotePt=11.5; s.LetterPt=9;
s.Placebo=[0.85 0.60 0.15]; s.Anesthesia=[0.25 0.60 0.80];
s.Zero=[0.72 0.72 0.72]; s.Highlight=[0.10 0.43 0.65];
end

function keys=localPanel(ax,D,P,R,s,xLimits,yLimits,letter,showX,showY)
hold(ax,'on'); colors=[s.Placebo;s.Anesthesia]; markers={'o','s'};
keys=gobjects(2,1);
for gi=1:2
    pale=0.90*[1 1 1]+0.10*colors(gi,:);
    fill(ax,[P(gi).X;flipud(P(gi).X)],[P(gi).Lower;flipud(P(gi).Upper)], ...
        pale,'EdgeColor','none','HandleVisibility','off');
end
xline(ax,0,'-','Color',s.Zero,'LineWidth',1,'HandleVisibility','off');
yline(ax,0,'--','Color',s.Zero,'LineWidth',1.1,'HandleVisibility','off');
for gi=1:2
    plot(ax,P(gi).X,P(gi).Mean,'Color',colors(gi,:),'LineWidth',2.7, ...
        'HandleVisibility','off');
    idx=D.Group==P(gi).Group;
    keys(gi)=scatter(ax,D.DeltaPower_dB(idx),D.GeometricAreaChange_percent(idx), ...
        68,colors(gi,:),'filled','Marker',markers{gi},'MarkerEdgeColor','w', ...
        'LineWidth',0.9);
end
xlim(ax,xLimits); ylim(ax,yLimits); xticks(ax,xLimits(1):4:xLimits(2));
step=25; if diff(yLimits)>250; step=50; end
yticks(ax,ceil(yLimits(1)/step)*step:step:floor(yLimits(2)/step)*step);
ax.FontName=s.FontName; ax.FontSize=s.TickPt; ax.LineWidth=1.2;
ax.Box='off'; ax.TickDir='out'; ax.Layer='top'; grid(ax,'off');
if showX
    xlabel(ax,'TA power change, B3-B2 (dB)','FontSize',s.AxisPt,'FontWeight','bold');
else
    ax.XTickLabel=[];
end
if showY
    ylabel(ax,{'Geometric-mean CoP sway-area','change, B3 vs B2 (%)'}, ...
        'FontSize',s.AxisPt,'FontWeight','bold','Interpreter','none');
else
    ax.YTickLabel=[];
end
title(ax,char(R.Region),'FontName',s.FontName,'FontSize',s.PanelPt, ...
    'FontWeight','bold','Interpreter','none');
text(ax,0,1.04,letter,'Units','normalized','FontName','Arial Black', ...
    'FontSize',s.LetterPt,'VerticalAlignment','bottom','Clipping','off');
label=sprintf(['%+.1f%% per 1 SD (%.2f dB)\n95%% CI [%+.1f, %+.1f]%%\n' ...
    '\\itP\\rm %s'],R.PercentRatioDifference_perSD,R.SD_DeltaPower_dB, ...
    R.CI95Lower_percent,R.CI95Upper_percent,localProbability(R.PValue));
if isfinite(R.QValue_FDR4)
    label=[label sprintf('; \\itq\\rm %s',localProbability(R.QValue_FDR4))];
else
    label=[label ' (nominal)'];
end
color=[0.18 0.18 0.18]; weight='normal';
if R.Significant_FDR4; color=s.Highlight; weight='bold'; end
text(ax,0.045,0.97,label,'Units','normalized','VerticalAlignment','top', ...
    'FontName',s.FontName,'FontSize',s.NotePt,'Color',color,'FontWeight',weight, ...
    'Interpreter','tex','BackgroundColor','white','Margin',2);
ax.Toolbar.Visible='off';
end

function out=localProbability(p)
if p<0.001; out='< 0.001'; else; out=sprintf('= %.3f',p); end
end

function localCaption(path,R)
fid=fopen(path,'w'); assert(fid~=-1,'No se pudo guardar el caption.');
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,['TA power changes and proportional changes in CoP sway area ' ...
    'between B2 and B3. Panel a shows the complete permutation-defined ROI; ' ...
    'panels b-e show its 20-40, 40-80, 80-120 and 120-200 Hz portions. ' ...
    'Each point represents one participant (placebo, n=15, circles; ' ...
    'anesthesia, n=12, squares), using the same 781 TF-valid matched trials. ' ...
    'Within each participant and block, trial log area and trial TF power ' ...
    'in dB were averaged before subtracting B2 from B3. B1 was not used ' ...
    'as a reference in these changes. The displayed area change is ' ...
    '100[exp(mean(log area B3)-mean(log area B2))-1], the percentage ' ...
    'change in geometric-mean area, not in arithmetic-mean area. ' ...
    'Colored curves and shaded regions show back-transformed group-specific ' ...
    'mean predictions and nominal pointwise 95%% confidence intervals from ' ...
    'OLS models of log-area change on standardized power change and Group. ' ...
    'Each model has a common slope on the log scale and group-specific ' ...
    'intercepts, not independently fitted group slopes. The displayed ' ...
    'predictions describe geometric-mean area ratios, not bias-corrected ' ...
    'arithmetic expectations. Curves extend over the pooled observed power ' ...
    'range and extrapolate a group prediction outside that group''s support. ' ...
    'Annotations give the percentage difference in the B3/B2 geometric-mean ' ...
    'area ratio per one SD higher power change; each predictor has its own ' ...
    'between-participant SD. Coefficients and confidence limits were ' ...
    'transformed as 100[exp(beta)-1]. The whole-ROI P value is nominal; ' ...
    'band q values apply BH-FDR across four bands only. The correction ' ...
    'does not cover the whole-ROI test, selection of scale, or prior ROI ' ...
    'selection. Dashed horizontal and solid vertical lines mark zero area ' ...
    'change and zero power change. Follow-up associations are conditional ' ...
    'on the ROI selected in the same participants and do not establish ' ...
    'causal improvement or differences between band slopes.\n\n']);
for k=1:height(R)
    fprintf(fid,['%s: %.6f%% per SD (%.6f dB); nominal 95%% CI ' ...
        '[%.6f, %.6f]%%; P=%.9g'],char(R.Region(k)), ...
        R.PercentRatioDifference_perSD(k),R.SD_DeltaPower_dB(k), ...
        R.CI95Lower_percent(k),R.CI95Upper_percent(k),R.PValue(k));
    if isfinite(R.QValue_FDR4(k)); fprintf(fid,'; q_FDR4=%.9g',R.QValue_FDR4(k)); end
    fprintf(fid,'.\n');
end
end
