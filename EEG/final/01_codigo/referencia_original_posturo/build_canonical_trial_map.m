function [TrialMap, MappingSummary] = build_canonical_trial_map()
% Mapa canónico ensayo ↔ segmento CoP; parte de las tablas de auditoría.
% Study inputs and generated outputs are not distributed with this code.

scriptDir = fileparts(mfilename('fullpath'));
projectDir = slst_path('final');
identityDir = fullfile(projectDir, '04_tablas_identidad');
segments = readtable(fullfile(identityDir, 'cop_segment_inventory.csv'), ...
    'TextType', 'string');
blocks = readtable(fullfile(identityDir, 'trial_block_inventory.csv'), ...
    'TextType', 'string');
markers = readtable(fullfile(identityDir, 'emg_block_condition_markers.csv'), ...
    'TextType', 'string');
continuousMarkers = readtable(fullfile(identityDir, 'emg_condition_markers_all.csv'), ...
    'TextType', 'string');

decisions = slst_cop_decisions();
trialRows = {};
summaryRows = {};

for ib = 1:height(blocks)
    subject = blocks.Subject(ib);
    group = blocks.Group(ib);
    block = blocks.Block(ib);
    nSegments = blocks.NCoPSegments(ib);

    decisionBlock = decisions(decisions.Subject == subject & decisions.Block == block, :);
    decisionBlock = sortrows(decisionBlock, 'ExperimentalTrial');
    nProtocol = height(decisionBlock);
    assert(nProtocol > 0 && isequal(decisionBlock.ExperimentalTrial, (1:nProtocol)'), ...
        'Each block needs one CoP decision per trial in original order.');
    method = unique(decisionBlock.MappingMethod);
    confidence = unique(decisionBlock.MappingConfidence);
    assert(isscalar(method) && isscalar(confidence), ...
        'Each block needs one mapping method and one confidence label.');
    selectedTrials = decisionBlock.ExperimentalTrial(decisionBlock.CoPIncluded)';
    if numel(selectedTrials) ~= nSegments
        error('%s %s: mapping has %d trials but inventory has %d segments.', ...
            subject, block, numel(selectedTrials), nSegments);
    end

    segBlock = segments(segments.Subject == subject & segments.Block == block, :);
    segBlock = sortrows(segBlock, 'ChronologicalRank');
    markerBlock = markers(markers.Subject == subject & markers.Block == block, :);
    markerBlock = sortrows(markerBlock, 'ExperimentalTrial');
    markerTimes = nan(nProtocol, 1);
    onsetTimes = nan(nProtocol, 1);
    for k = 1:height(markerBlock)
        tr = markerBlock.ExperimentalTrial(k);
        markerTimes(tr) = markerBlock.BlockMarkerTime_s(k);
        onsetTimes(tr) = markerBlock.BlockSLSTOnsetTime_s(k);
    end

    if any(~isfinite(markerTimes))
        continuousBlock = continuousMarkers( ...
            continuousMarkers.Subject == subject & ...
            continuousMarkers.Block == block, :);
        continuousBlock = sortrows(continuousBlock, 'ExperimentalTrial');
        if height(continuousBlock) ~= nProtocol || ~isfinite(markerTimes(1))
            error('%s %s: cannot complete %d marker times.', ...
                subject, block, nProtocol);
        end
        blockAnchor = markerTimes(1) - continuousBlock.MarkerTime_s(1);
        missing = find(~isfinite(markerTimes));
        markerTimes(missing) = continuousBlock.MarkerTime_s(missing) + blockAnchor;
        onsetTimes(missing) = markerTimes(missing) + ...
            continuousBlock.SLSTOnsetDelay_s(missing);
    end

    timingDelta = nan(nSegments, 1);
    for analysisTrial = 1:nSegments
        expTrial = selectedTrials(analysisTrial);
        timingDelta(analysisTrial) = segBlock.Start_s(analysisTrial) - ...
            onsetTimes(expTrial);
    end
    timingOffset = median(timingDelta, 'omitnan');
    timingResidual = timingDelta - timingOffset;
    timingRMSE = sqrt(mean(timingResidual.^2, 'omitnan'));
    timingMaxAbs = max(abs(timingResidual), [], 'omitnan');

    excludedTrials = setdiff(1:nProtocol, selectedTrials, 'stable');
    for expTrial = 1:nProtocol
        included = ismember(expTrial, selectedTrials);
        analysisTrial = NaN;
        storedIndex = NaN;
        chronologicalRank = NaN;
        manual = false;
        copStart = NaN;
        copEnd = NaN;
        deltaOnset = NaN;
        exclusionReason = "";

        if included
            analysisTrial = find(selectedTrials == expTrial, 1, 'first');
            storedIndex = segBlock.StoredIndex(analysisTrial);
            chronologicalRank = segBlock.ChronologicalRank(analysisTrial);
            manual = logical(segBlock.Manual(analysisTrial));
            copStart = segBlock.Start_s(analysisTrial);
            copEnd = segBlock.End_s(analysisTrial);
            deltaOnset = timingDelta(analysisTrial);
        else
            exclusionReason = decisionBlock.ExclusionReason(expTrial);
        end

        trialRows(end+1, :) = { ... %#ok<AGROW>
            subject, group, block, nProtocol, expTrial, included, ...
            analysisTrial, storedIndex, chronologicalRank, manual, ...
            copStart, copEnd, markerTimes(expTrial), ...
            onsetTimes(expTrial), deltaOnset, ...
            method, confidence, exclusionReason};
    end

    summaryRows(end+1, :) = { ... %#ok<AGROW>
        subject, group, block, nProtocol, nSegments, ...
        join(string(selectedTrials), ','), join(string(excludedTrials), ','), ...
        timingOffset, timingRMSE, timingMaxAbs, method, confidence};
end

TrialMap = cell2table(trialRows, 'VariableNames', { ...
    'Subject','Group','Block','NProtocolTrials','ExperimentalTrial', ...
    'CoPIncluded','AnalysisTrial','CoPStoredIndex','ChronologicalRank', ...
    'Manual','CoPStart_s','CoPEnd_s','EMGBlockMarkerTime_s', ...
    'EMGBlockSLSTOnsetTime_s','CoPStartMinusEMGOnset_s', ...
    'MappingMethod','MappingConfidence','ExclusionReason'});

MappingSummary = cell2table(summaryRows, 'VariableNames', { ...
    'Subject','Group','Block','NProtocolTrials','NCoPIncluded', ...
    'SelectedExperimentalTrials','ExcludedExperimentalTrials', ...
    'BlockTimingOffset_s','TimingResidualRMSE_s','TimingResidualMaxAbs_s', ...
    'MappingMethod','MappingConfidence'});

writetable(TrialMap, fullfile(identityDir, 'canonical_trial_map.csv'));
writetable(MappingSummary, fullfile(identityDir, 'canonical_mapping_summary.csv'));
save(fullfile(identityDir, 'canonical_trial_map.mat'), 'TrialMap', 'MappingSummary');

fprintf('Canonical map: %d protocol rows, %d included CoP trials.\n', ...
    height(TrialMap), sum(TrialMap.CoPIncluded));
disp(MappingSummary(MappingSummary.MappingMethod ~= ...
    "standard_trials_2_to_16", :));
end
