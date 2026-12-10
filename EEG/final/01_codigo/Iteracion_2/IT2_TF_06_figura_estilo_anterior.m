function Run = IT2_TF_06_figura_estilo_anterior(resultFile,finalRoot)
% Fuente de `SUP_TF.pdf`: clústeres observados no significativos; verificar entrada exacta del export final.
% Study inputs and generated outputs are not distributed with this code.

if nargin < 2 || isempty(finalRoot)
    finalRoot = slst_path('final');
end
finalRoot = char(finalRoot);
assert(nargin >= 1 && ~isempty(resultFile), 'Pass the approved full-run file explicitly.');
resultFile = char(resultFile);
assert(isfile(resultFile),'Missing completed permutation results: %s',resultFile);
L = load(resultFile,'results','ClusterSummary','Parameters','Metadata');
assert(strcmp(L.Metadata.Status,'COMPLETED') && L.Metadata.TestsCompleted == 6, ...
    'Only the completed six-test result is accepted.');
assert(L.Parameters.nPerm == 5000 && L.Parameters.alpha == 0.05 && ...
    isequal(L.Parameters.searchTime_s,[0 3]),'Unexpected statistical specification.');
D = L.results.TA.between;
P = L.results.TA.placebo.within;
A = L.results.TA.anestesia.within;
assert(P.nSubjects == 15 && A.nSubjects == 12 && ...
    isequal(P.subjects,D.subjectsPlacebo) && isequal(A.subjects,D.subjectsAnesthesia), ...
    'Between/within descriptive groups do not match.');
assert(isequal(D.times,P.times,A.times) && isequal(D.frex,P.frex,A.frex), ...
    'The three maps must have identical axes.');
maps = {double(D.meanEffect_dB),double(P.meanEffect_dB),double(A.meanEffect_dB)};
for j = 1:3
    assert(isequal(size(maps{j}),[181 3073]) && all(isfinite(maps{j}(:))), ...
        'Unexpected finite map dimensions.');
end
assert(isequal(double(D.frex(:)'),20:200) && ...
    max(abs(double(D.times(:)')-(0:3072)/1024)) < 1e-10,'Unexpected TF grid.');
decompositionError = max(abs(maps{1}(:)-(maps{3}(:)-maps{2}(:))));
assert(decompositionError <= 5e-5,'Main map is not the difference of group changes.');

S = L.ClusterSummary;
for name = {'Muscle','TestType','GroupOrDirection','ClusterSign'}
    S.(name{1}) = string(S.(name{1}));
end
S = S(S.Muscle == "TA" & S.TestType == "between" & ...
    S.GroupOrDirection == "anestesia-placebo",:);
assert(height(S) >= 2,'At least two observed clusters are required.');
[~,order] = sort(S.ClusterMass,'descend');
Ranked = S(order(1:2),:);
Ranked.MassRank = (1:2)';
assert(all(Ranked.pBilateralFWER >= 0.05) && ~any(Ranked.SignificantBilateralFWER), ...
    'This explicitly nonsignificant descriptive figure requires nonsignificant masks.');
Masks = cell(2,1);
for j = 1:2
    Masks{j} = localSavedMask(D,Ranked(j,:));
end

Style = struct();
Style.ColorRange_dB = [-8 8];
Style.GrayRange = [0.60 0.98];
Style.FontName = 'Arial';
Style.AxisFontSize = 17;
Style.LabelFontSize = 20;
Style.TitleFontSize = 21;
Style.ColorbarFontSize = 15;
Style.ColorbarLabelFontSize = 17;
Style.ClusterFontSize = 15;
Style.PanelLetterFontSize = 18;
Style.FooterFontSize = 15;
Style.FontUnits = 'points';
Style.FigureSize_cm = [26 25];
Labels = struct('Baseline','Baseline','NoChew','No-chew','Chew','Chew', ...
    'Change','Chew − No-chew','Ratio','Chew / No-chew', ...
    'Referenced','Baseline-referenced','Block','Block');
Style.Labels = Labels;
Style.Palette = 'original IT1 blue-white-red';
Style.ReferencePDF = 'Main time-frequency figure';
Style.GroupScriptReference = 'IT1_figura_TF_B3B2_grupos_paneles_separados.m';
Style.InteractionScriptReference = 'IT1_figura_TF_interaccion_paneles_separados.m';
Style.TypographyReference = 'IT1_figura_TF_interaccion_v5.m';
Style.MaskPolicy = 'same union of exact saved between-group observed masks in all three panels';
Style.ContourPolicy = 'dashed black observed-mask boundary; neither cluster passed bilateral FWER correction';
Style.Selection = 'two largest cluster masses; no P-based filter; C1/C2 chronological display aliases only';
Style.NoBandAnalysis = true;
Style.TimeWindow_s = [0 3];
Style.GeneralTitle = false; % Figure title belongs in the external caption.
Style.ColorbarLabelInterpreter = 'none';
Style.ChangeInColorbarOnly = true;

stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
outDir = fullfile(finalRoot,'Iteracion_2','03_figuras','TF_SLST_onset', ...
    ['two_clusters_Chew_NoChew_' stamp]);
assert(~isfolder(outDir),'Refusing to overwrite previous plots.');
mkdir(outDir);
qcRows = cell(0,7);
pdfFiles = strings(1,1);
pngFiles = strings(1,1);
fprintf('\n=== IT2: TWO OBSERVED CLUSTERS, CHEW - NO-CHEW ===\n');
fprintf('Fixed color scale in ALL panels/versions: -8 to +8 dB.\n');
fprintf('Time: 0-3 s from trial-specific SLST_onset; baseline remains pre-instruction.\n');
fprintf('No statistical recalculation; all displayed clusters are observed, nonsignificant.\n');

for nClusters = 2
    Selected = Ranked(1:nClusters,:);
    [~,chronological] = sort(Selected.MinimumTimeFromSLST_s,'ascend');
    Selected = Selected(chronological,:);
    Selected.OriginalClusterNumber = Selected.ClusterNumber;
    Selected.DisplayLabel = ["C1";"C2"];
    unionMask = false(size(maps{1}));
    for j = 1:nClusters
        unionMask = unionMask | Masks{Selected.MassRank(j)};
    end
    assert(nnz(unionMask) == sum(Selected.NPixels),'Masks overlap or pixel membership changed.');

    fig = figure('Color','white','Name','IT2 TF: C1 and C2, Chew − No-chew', ...
        'NumberTitle','off','Visible','off','WindowStyle','normal','Units','centimeters', ...
        'Position',[2 2 Style.FigureSize_cm]);
    positions = {[0.27 0.635 0.42 0.255],[0.09 0.20 0.30 0.26],[0.59 0.20 0.30 0.26]};
    cbPositions = {[0.707 0.635 0.012 0.255],[0.407 0.20 0.012 0.26],[0.907 0.20 0.012 0.26]};
    titles = {'Anesthesia − Placebo','Placebo (n = 15)','Anesthesia (n = 12)'};
    cbLabels = {{'TA ΔΔ power,',[Labels.Change ' (dB)']}, ...
                {'TA Δ power,',[Labels.Change ' (dB)']}, ...
                {'TA Δ power,',[Labels.Change ' (dB)']}};
    for panel = 1:3
        ax = axes(fig,'Units','normalized','Position',positions{panel});
        c = localPanel(ax,maps{panel},D,unionMask,Selected,Masks,Style,cbPositions{panel});
        t = title(ax,titles{panel},'Interpreter','none','FontName',Style.FontName, ...
            'FontWeight','normal');
        localPoints(t,Style.TitleFontSize);
        ax.TitleHorizontalAlignment = 'center';
        t = text(ax,-0.11,1.13,char('a'+panel-1),'Units','normalized', ...
            'FontName','Arial Black','Clipping','off','Interpreter','none');
        localPoints(t,Style.PanelLetterFontSize);
        c.Position = cbPositions{panel};
        c.Label.String = cbLabels{panel}; c.Label.Interpreter = Style.ColorbarLabelInterpreter;
        c.FontName = Style.FontName;
        localPoints(c,Style.ColorbarFontSize);
        localPoints(c.Label,Style.ColorbarLabelFontSize);
        c.Ticks = -8:4:8;
        ax.Position = positions{panel};
        if panel == 1, localClusterLabels(ax,D,Selected,Masks,Style); end
        data = maps{panel};
        qcRows(end+1,:) = {nClusters,string(char('a'+panel-1)), ...
            -8,8,100*sum(abs(data(:)) > 8)/numel(data), ...
            100*sum(abs(data(unionMask)) > 8)/nnz(unionMask),nnz(unionMask)}; %#ok<AGROW>
    end
    legendLines = cell(nClusters+1,1);
    legendLines{1} = 'Observed clusters; neither passed bilateral FWER correction.';
    for j = 1:nClusters
        legendLines{j+1} = sprintf('%s: %.3f-%.3f s from SLST onset; P_FWER = %.4f', ...
            char(Selected.DisplayLabel(j)),Selected.MinimumTimeFromSLST_s(j), ...
            Selected.MaximumTimeFromSLST_s(j),Selected.pBilateralFWER(j));
    end
    t = annotation(fig,'textbox',[0.09 0.020 0.83 0.082], ...
        'String',legendLines,'EdgeColor','none','Margin',0,'FontName',Style.FontName, ...
        'HorizontalAlignment','left','VerticalAlignment','top','Interpreter','none');
    localPoints(t,Style.FooterFontSize);
    base = fullfile(outDir,'IT2_TA_TF_two_clusters_C1_C2_Chew_NoChew_8dB');
    set(fig,'Units','centimeters','Position',[2 2 Style.FigureSize_cm]);
    drawnow;
    fprintf('Export: %.1f x %.1f cm | top %d\n',fig.Position(3),fig.Position(4),nClusters);
    exportgraphics(fig,[base '.pdf'],'ContentType','vector','BackgroundColor','white');
    exportgraphics(fig,[base '.png'],'Resolution',350,'BackgroundColor','white');
    savefig(fig,[base '.fig']);
    set(fig,'Visible','on');
    pdfFiles(nClusters-1) = string([base '.pdf']);
    pngFiles(nClusters-1) = string([base '.png']);
    writetable(Selected,fullfile(outDir,'IT2_C1_C2_display_to_original_cluster_mapping.csv'));
    localCaption(outDir,nClusters,Selected);
end
PlotQC = cell2table(qcRows,'VariableNames',{'NClusters','Panel','ColorMin_dB','ColorMax_dB', ...
    'PercentAllPixelsColorClipped','PercentColoredMaskPixelsClipped','NSharedMaskPixels'});
writetable(PlotQC,fullfile(outDir,'IT2_original_style_plot_QC.csv'));
SourceToken = ["B1";"B2";"B3";"B3-B2";"B3/B2";"B1-referenced";"Block"];
DisplayText = [string(Labels.Baseline);string(Labels.NoChew);string(Labels.Chew); ...
    string(Labels.Change);string(Labels.Ratio);string(Labels.Referenced);string(Labels.Block)];
writetable(table(SourceToken,DisplayText),fullfile(outDir,'IT2_figure_condition_label_mapping.csv'));
PlotMetadata = struct('SourceResult',resultFile,'Style',Style,'Created',char(datetime('now')), ...
    'NoNewStatistics',true,'NoBandAnalysis',true,'DecompositionMaxError_dB',decompositionError, ...
    'ConditionDisplayLabels',Labels,'DisplayClusterMapping',Selected(:,{'DisplayLabel','OriginalClusterNumber'}), ...
    'Baseline','original -1.0 to -0.4 s relative to INSTRUCTION, unchanged');
save(fullfile(outDir,'IT2_original_style_plot_data.mat'),'Masks','Ranked','Selected','Style','PlotMetadata','PlotQC','-v7');
Run = struct('OutputDirectory',outDir,'PDFFiles',pdfFiles,'PNGFiles',pngFiles, ...
    'ColorRange_dB',[-8 8],'NewStatisticalTests',false);
fprintf('One TWO-cluster figure saved: C1/C2; dashed outlines; Chew − No-chew in colorbars only.\n%s\n',outDir);
disp(Selected(:,{'DisplayLabel','OriginalClusterNumber','pBilateralFWER'}));
end

function mask = localSavedMask(R,row)
if row.ClusterSign == "positive"
    pixels = R.clustersPos{row.ClusterNumber};
    p = R.pPosBilateralFWER(row.ClusterNumber);
else
    pixels = R.clustersNeg{row.ClusterNumber};
    p = R.pNegBilateralFWER(row.ClusterNumber);
end
assert(abs(p-row.pBilateralFWER) < 1e-12 && numel(pixels) == row.NPixels, ...
    'Saved mask or P differs from cluster summary.');
assert(numel(unique(pixels)) == row.NPixels && all(pixels >= 1 & pixels <= numel(R.tReal)), ...
    'Invalid saved cluster pixels.');
mask = false(size(R.tReal)); mask(pixels) = true;
[fi,ti] = ind2sub(size(mask),pixels);
assert(abs(min(R.times(ti))-row.MinimumTimeFromSLST_s) < 1e-12 && ...
    abs(max(R.times(ti))-row.MaximumTimeFromSLST_s) < 1e-12 && ...
    min(R.frex(fi)) == row.MinimumFrequency_Hz && max(R.frex(fi)) == row.MaximumFrequency_Hz, ...
    'Saved mask bounds differ.');
end

function c = localPanel(ax,data,R,mask,Selected,Masks,Style,cbPosition)
originalPosition = ax.Position;
magnitude = min(abs(data)/8,1);
grayRGB = repmat(0.98-0.38*magnitude,1,1,3);
image(ax,'XData',[R.times(1) R.times(end)],'YData',[R.frex(1) R.frex(end)],'CData',grayRGB);
axis(ax,'xy'); hold(ax,'on');
layer = imagesc(ax,R.times,R.frex,data);
layer.AlphaData = double(mask); layer.HitTest = 'off';
clim(ax,[-8 8]); colormap(ax,localBlueWhiteRed(256));
for j = 1:height(Selected)
    exactMask = Masks{Selected.MassRank(j)};
    dt = R.times(2)-R.times(1); df = R.frex(2)-R.frex(1);
    padded = false(size(exactMask)+2); padded(2:end-1,2:end-1) = exactMask;
    contour(ax,[R.times(1)-dt R.times R.times(end)+dt], ...
        [R.frex(1)-df R.frex R.frex(end)+df],double(padded),[0.5 0.5], ...
        'LineColor',[0.10 0.10 0.10],'LineWidth',1.0,'LineStyle','--', ...
        'HandleVisibility','off');
end
xline(ax,0,':','Color',[0.2 0.2 0.2],'LineWidth',0.8,'HandleVisibility','off');
ax.FontName = Style.FontName; ax.FontUnits = 'points'; ax.FontSize = Style.AxisFontSize;
ax.TickDir = 'out'; ax.Layer = 'top'; ax.Box = 'on'; ax.LineWidth = 0.8;
xlim(ax,[0 3]); ylim(ax,[20 200]); xticks(ax,0:0.5:3); yticks(ax,[20 40 80 120 160 200]);
t = xlabel(ax,'Time from SLST onset (s)','FontName',Style.FontName,'FontWeight','normal','Interpreter','none');
localPoints(t,Style.LabelFontSize);
t = ylabel(ax,'Frequency (Hz)','FontName',Style.FontName,'FontWeight','normal','Interpreter','none');
localPoints(t,Style.LabelFontSize);
c = colorbar(ax); c.Position = cbPosition;
c.FontName = Style.FontName; localPoints(c,Style.ColorbarFontSize); c.Ticks = -8:4:8;
ax.Position = originalPosition;
try, ax.Toolbar.Visible = 'off'; catch, end
disableDefaultInteractivity(ax);
end

function localClusterLabels(ax,R,Selected,Masks,Style)
for j = 1:height(Selected)
    mask = Masks{Selected.MassRank(j)};
    pixels = find(mask);
    [fi,ti] = ind2sub(size(mask),pixels);
    weights = abs(double(R.tReal(pixels)));
    targetF = sum(double(fi).*weights)/sum(weights);
    targetT = sum(double(ti).*weights)/sum(weights);
    distance = ((double(fi)-targetF)/size(mask,1)).^2+ ...
        ((double(ti)-targetT)/size(mask,2)).^2;
    [~,nearest] = min(distance);
    t = text(ax,R.times(ti(nearest)),R.frex(fi(nearest)),char(Selected.DisplayLabel(j)), ...
        'FontName','Arial','FontWeight','bold','Color',[0.1 0.1 0.1], ...
        'BackgroundColor','white','Margin',1,'Interpreter','none', ...
        'HorizontalAlignment','center','VerticalAlignment','middle','Clipping','on');
    localPoints(t,Style.ClusterFontSize);
end
end

function localPoints(object,sizePoints)
if isprop(object,'FontUnits'), object.FontUnits = 'points'; end
object.FontSize = sizePoints;
end

function cmap = localBlueWhiteRed(n)
half = floor(n/2);
blue = [linspace(0.10,1,half)',linspace(0.25,1,half)',ones(half,1)];
redCount = n-half;
red = [ones(redCount,1),linspace(1,0.20,redCount)',linspace(1,0.10,redCount)'];
cmap = [blue;red];
end

function localCaption(outDir,n,Selected)
fid = fopen(fullfile(outDir,'IT2_two_clusters_Chew_NoChew_caption_draft.txt'),'w');
assert(fid ~= -1,'Cannot write figure caption.');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,['TA time-frequency power changes from No-chew to Chew, aligned to trial-specific SLST onset. ' ...
    'a, Difference between mean participant-level Chew − No-chew changes in anesthesia and placebo (double delta). ' ...
    'b,c, Descriptive Chew − No-chew changes (single delta) in placebo (n=15) and anesthesia (n=12), respectively. ' ...
    'All panels use the same fixed -8 to +8 dB scale and the same union of %d observed ' ...
    'between-group cluster masks selected by greatest mass. These are not FWER-significant ROIs. ' ...
    'Color is retained only inside the exact saved masks; other pixels are grayscale. ' ...
    'Dashed contours delineate nonsignificant observed masks, not within-group significance. '],n);
for j = 1:height(Selected)
    fprintf(fid,'%s: %.3f-%.3f s, bilateral FWER P=%.4f. ', ...
        char(Selected.DisplayLabel(j)),Selected.MinimumTimeFromSLST_s(j), ...
        Selected.MaximumTimeFromSLST_s(j),Selected.pBilateralFWER(j));
end
fprintf(fid,['The original -1.0 to -0.4 s pre-instruction power reference was retained. ' ...
    'No new normalization or statistical tests were performed. ' ...
    'The 3 s boundary is the end of the analyzed window, not an estimated effect endpoint.\n']);
end
