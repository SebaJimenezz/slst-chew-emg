function [PosturoTrials, ReproductionCheck] = recompute_posturo_metrics_canonical()
% Cálculo de métricas y comparación con originales. La rutina también reincorpora valores originales de elipse: no tratar esta copia como una reconstrucción autosuficiente.
% Study inputs and generated outputs are not distributed with this code.

scriptDir = fileparts(mfilename('fullpath'));
projectDir = slst_path('final');
identityDir = fullfile(projectDir, '04_tablas_identidad');
originalMetricsDir = fullfile(projectDir, '05_metricas_posturo', 'originales');
canonicalMetricsDir = fullfile(projectDir, '05_metricas_posturo', 'canonicas');
qualityDir = fullfile(projectDir, '06_control_calidad');
segmentFile = fullfile(projectDir, '02_datos_base_posturo', ...
    'segmentos', 'segmentos_todos.mat');

Smap = load(fullfile(identityDir, 'canonical_trial_map.mat'), 'TrialMap');
map = Smap.TrialMap;
map = map(map.CoPIncluded, :);
map = sortrows(map, {'Subject','Block','ExperimentalTrial'});

fprintf('Loading segmentos_todos.mat...\n');
Sseg = load(segmentFile, 'segmentos_todos');
segmentos_todos = Sseg.segmentos_todos;

fs = 1000;
windowSeconds = 3;
nWindow = round(fs * windowSeconds);
nReference = round(fs * 0.100);
c95 = chi2inv(0.95, 2);
rows = {};

for k = 1:height(map)
    subject = char(map.Subject(k));
    block = char(map.Block(k));
    storedIndex = map.CoPStoredIndex(k);
    segment = segmentos_todos.(subject).(block)(storedIndex);
    T = segment.Data;
    if height(T) < nWindow
        error('%s %s stored trial %d has fewer than %d samples.', ...
            subject, block, storedIndex, nWindow);
    end

    X = [double(T.COPx(1:nWindow))*100, ...
         double(T.COPy(1:nWindow))*100];
    reference = mean(X(1:nReference, :), 1);
    Xstart = X - reference;

    centroid = mean(X, 1, 'omitnan');
    Xcentroid = X - centroid;
    rmsCOPx = sqrt(mean(Xcentroid(:,1).^2, 'omitnan'));
    rmsCOPy = sqrt(mean(Xcentroid(:,2).^2, 'omitnan'));
    rangeCOPx = max(X(:,1), [], 'omitnan') - min(X(:,1), [], 'omitnan');
    rangeCOPy = max(X(:,2), [], 'omitnan') - min(X(:,2), [], 'omitnan');

    increments = diff(Xstart, 1, 1);
    pathLength = sum(sqrt(sum(increments.^2, 2)));
    meanVelocity = pathLength / windowSeconds;
    netDisplacement = norm(Xstart(end, :));
    netDisplacementX = Xstart(end, 1);
    netDisplacementY = Xstart(end, 2);
    netDisplacementAngle = rad2deg(atan2(netDisplacementY, ...
        netDisplacementX));
    radius = sqrt(sum(Xstart.^2, 2));
    meanRadius = mean(radius);
    maxRadius = max(radius);

    [sigmaExc, ~] = robustcov(Xstart, 'Method','fmcd');
    [areaExc, dmajExc, dminExc, thetaExc, ratioExc, eccExc] = ...
        ellipse_metrics(sigmaExc, c95);

    [sigmaSway, ~] = robustcov(X, 'Method','fmcd');
    [areaSway, dmajSway, dminSway, thetaSway, ratioSway, eccSway] = ...
        ellipse_metrics(sigmaSway, c95);

    rows(end+1, :) = { ... %#ok<AGROW>
        map.Subject(k), map.Group(k), map.Block(k), ...
        map.ExperimentalTrial(k), map.AnalysisTrial(k), storedIndex, ...
        map.ChronologicalRank(k), map.Manual(k), map.MappingConfidence(k), ...
        map.CoPStart_s(k), nWindow, windowSeconds, ...
        reference(1), reference(2), ...
        areaSway, dmajSway, dminSway, thetaSway, ratioSway, eccSway, ...
        areaExc, dmajExc, dminExc, thetaExc, ratioExc, eccExc, ...
        rmsCOPx, rmsCOPy, rangeCOPx, rangeCOPy, ...
        pathLength, meanVelocity, netDisplacement, ...
        netDisplacementX, netDisplacementY, netDisplacementAngle, ...
        meanRadius, maxRadius};
end

RerunPosturoTrials = cell2table(rows, 'VariableNames', { ...
    'Subject','Group','Block','ExperimentalTrial','AnalysisTrial', ...
    'CoPStoredIndex','ChronologicalRank','Manual','MappingConfidence', ...
    'CoPStart_s','NPoints','WindowSeconds','StartReferenceX_cm', ...
    'StartReferenceY_cm', ...
    'area95_sway_cm2','Dmaj_sway_cm','Dmin_sway_cm','theta_sway_deg', ...
    'ratio_a_b_sway','ecc_sway', ...
    'area95_exc_cm2','Dmaj_exc_cm','Dmin_exc_cm','theta_exc_deg', ...
    'ratio_a_b_exc','ecc_exc', ...
    'RMS_ML_COPx_cm','RMS_AP_COPy_cm', ...
    'range_ML_COPx_cm','range_AP_COPy_cm', ...
    'pathLength_cm','meanVelocity_cm_s','netDisplacement_cm', ...
    'netDisplacementML_COPx_cm','netDisplacementAP_COPy_cm', ...
    'netDisplacementAngle_deg', ...
    'meanRadius_cm','maxRadius_cm'});

PosturoTrials = replace_ellipse_metrics_with_original( ...
    RerunPosturoTrials, originalMetricsDir);

validate_canonical_output(PosturoTrials, map);

writetable(PosturoTrials, fullfile(canonicalMetricsDir, ...
    'posturography_metrics_canonical_per_trial_complete.csv'));
save(fullfile(canonicalMetricsDir, ...
    'posturography_metrics_canonical_per_trial_complete.mat'), ...
    'PosturoTrials');

ReproductionCheck = verify_against_original(PosturoTrials, originalMetricsDir);
writetable(ReproductionCheck, fullfile(qualityDir, ...
    'posturography_metric_reproduction_check_complete.csv'));

FMCDRerunCheck = verify_against_original(RerunPosturoTrials, originalMetricsDir);
FMCDRerunCheck = FMCDRerunCheck(contains(FMCDRerunCheck.Metric, ...
    ["sway","_exc"]), :);
writetable(FMCDRerunCheck, fullfile(qualityDir, ...
    'fmcd_rerun_variability_check_complete.csv'));

fprintf('Canonical posturography metrics written: %d trials.\n', ...
    height(PosturoTrials));
disp(ReproductionCheck);
end

function validate_canonical_output(T, map)
if height(T) ~= height(map)
    error('Expected %d canonical trials, but created %d.', ...
        height(map), height(T));
end

key = T.Subject + "|" + T.Block + "|" + string(T.ExperimentalTrial);
if numel(unique(key)) ~= height(T)
    error('Duplicate Subject + Block + ExperimentalTrial keys detected.');
end

if height(T) ~= 1209
    error('The validated canonical inventory has 1209 trials; found %d.', ...
        height(T));
end

requiredFinite = {'area95_exc_cm2','pathLength_cm','meanVelocity_cm_s', ...
    'netDisplacement_cm','meanRadius_cm','maxRadius_cm', ...
    'RMS_ML_COPx_cm','RMS_AP_COPy_cm', ...
    'range_ML_COPx_cm','range_AP_COPy_cm'};
for k = 1:numel(requiredFinite)
    name = requiredFinite{k};
    if any(~isfinite(T.(name)))
        error('Non-finite values detected in %s.', name);
    end
end

if any(T.area95_exc_cm2 <= 0) || any(T.pathLength_cm <= 0)
    error('Area95 and path length must be positive in every canonical trial.');
end
end

function T = replace_ellipse_metrics_with_original(T, analysisDir)
oldExc = readtable(fullfile(analysisDir, ...
    'cop_excursion_startCentered_results_3s_porTrial.csv'), ...
    'TextType','string');
oldSway = readtable(fullfile(analysisDir, ...
    'sway_swayCentered_results_3s_porTrial.csv'), ...
    'TextType','string');

swayNames = {'area95_sway_cm2','Dmaj_sway_cm','Dmin_sway_cm', ...
    'theta_sway_deg','ratio_a_b_sway','ecc_sway'};
excNames = {'area95_exc_cm2','Dmaj_exc_cm','Dmin_exc_cm', ...
    'theta_exc_deg','ratio_a_b_exc','ecc_exc'};

for k = 1:height(T)
    idxSway = oldSway.sujeto == T.Subject(k) & ...
        oldSway.condicion == T.Block(k) & ...
        oldSway.trial == T.CoPStoredIndex(k);
    idxExc = oldExc.sujeto == T.Subject(k) & ...
        oldExc.condicion == T.Block(k) & ...
        oldExc.trial == T.CoPStoredIndex(k);
    if sum(idxSway) ~= 1 || sum(idxExc) ~= 1
        error('Original ellipse key mismatch for %s %s stored %d.', ...
            T.Subject(k), T.Block(k), T.CoPStoredIndex(k));
    end
    for m = 1:numel(swayNames)
        name = swayNames{m};
        T.(name)(k) = oldSway.(name)(idxSway);
    end
    for m = 1:numel(excNames)
        name = excNames{m};
        T.(name)(k) = oldExc.(name)(idxExc);
    end
end
end

function [area, dmaj, dmin, theta, ratio, ecc] = ellipse_metrics(sigma, c95)
area = pi * c95 * sqrt(det(sigma));
[V,D] = eig(sigma);
[lambda, order] = sort(diag(D), 'descend');
V = V(:, order);
a = sqrt(c95 * lambda(1));
b = sqrt(c95 * lambda(2));
dmaj = 2*a;
dmin = 2*b;
theta = rad2deg(atan2(V(2,1), V(1,1)));
ratio = a/b;
ecc = sqrt(1 - (b^2/a^2));
end

function Check = verify_against_original(newTable, analysisDir)
oldDyn = readtable(fullfile(analysisDir, ...
    'cop_excursion_dynamic_metrics_3s.csv'), 'TextType','string');
oldExc = readtable(fullfile(analysisDir, ...
    'cop_excursion_startCentered_results_3s_porTrial.csv'), 'TextType','string');
oldSway = readtable(fullfile(analysisDir, ...
    'sway_swayCentered_results_3s_porTrial.csv'), 'TextType','string');

metricPairs = { ...
    oldSway, 'area95_sway_cm2', 'area95_sway_cm2';
    oldSway, 'Dmaj_sway_cm', 'Dmaj_sway_cm';
    oldSway, 'Dmin_sway_cm', 'Dmin_sway_cm';
    oldSway, 'theta_sway_deg', 'theta_sway_deg';
    oldSway, 'ratio_a_b_sway', 'ratio_a_b_sway';
    oldSway, 'ecc_sway', 'ecc_sway';
    oldExc, 'area95_exc_cm2', 'area95_exc_cm2';
    oldExc, 'Dmaj_exc_cm', 'Dmaj_exc_cm';
    oldExc, 'Dmin_exc_cm', 'Dmin_exc_cm';
    oldExc, 'theta_exc_deg', 'theta_exc_deg';
    oldExc, 'ratio_a_b_exc', 'ratio_a_b_exc';
    oldExc, 'ecc_exc', 'ecc_exc';
    oldDyn, 'pathLength_cm', 'pathLength_cm';
    oldDyn, 'meanVelocity_cm_s', 'meanVelocity_cm_s';
    oldDyn, 'netDisplacement_cm', 'netDisplacement_cm';
    oldDyn, 'meanRadius_cm', 'meanRadius_cm';
    oldDyn, 'maxRadius_cm', 'maxRadius_cm'};

rows = {};
for m = 1:size(metricPairs, 1)
    old = metricPairs{m, 1};
    oldName = metricPairs{m, 2};
    newName = metricPairs{m, 3};
    differences = nan(height(newTable), 1);

    for k = 1:height(newTable)
        idx = old.sujeto == newTable.Subject(k) & ...
            old.condicion == newTable.Block(k) & ...
            old.trial == newTable.CoPStoredIndex(k);
        if sum(idx) ~= 1
            error('Original metric key mismatch for %s %s stored %d.', ...
                newTable.Subject(k), newTable.Block(k), ...
                newTable.CoPStoredIndex(k));
        end
        oldValue = old.(oldName)(idx);
        newValue = newTable.(newName)(k);
        if contains(oldName, 'theta')
            differences(k) = abs(mod(newValue-oldValue+90, 180)-90);
        else
            differences(k) = abs(newValue-oldValue);
        end
    end

    rows(end+1, :) = {string(newName), max(differences), ... %#ok<AGROW>
        mean(differences), sum(differences > 1e-8)};
end

Check = cell2table(rows, 'VariableNames', { ...
    'Metric','MaximumAbsoluteDifference','MeanAbsoluteDifference', ...
    'NAboveTolerance_1e_8'});
end
