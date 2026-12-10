function [TrialMask, MaskSummary] = build_analysis_trial_mask_3s()
% Máscara canónica de ensayos para las métricas de 3 s.
% Study inputs and generated outputs are not distributed with this code.

scriptDir = fileparts(mfilename('fullpath'));
projectDir = slst_path('final');
integrationDir = fullfile(projectDir, '08_integracion');
qualityDir = fullfile(projectDir, '06_control_calidad');

Sinv = load(fullfile(integrationDir, ...
    'semg_3s_cop_trial_inventory.mat'), 'Inventory');
inventory = Sinv.Inventory;

keep = inventory.CoPIncluded & inventory.TrialEMG3s_Complete;
T = inventory(keep, :);
T = sortrows(T, {'Subject','Block','ExperimentalTrial'});

n = height(T);
maskRow = (1:n)';
trialKey = compose('%s_%s_T%02d', T.Subject, T.Block, ...
    T.ExperimentalTrial);
emgTrial = T.ExperimentalTrial;
analysisWindow_s = repmat(3, n, 1);
includePosturography = true(n,1);
includeAmplitudeTA = true(n,1);
includeAmplitudeGM = true(n,1);
includeCoactivation = true(n,1);
includeSynergy = true(n,1);
maskVersion = repmat("v1_2026-08-06", n, 1);
inclusionRule = repmat( ...
    "CoPIncluded AND TrialEMG3s_Complete", n, 1);

TrialMask = table(maskRow, trialKey, T.Subject, T.Group, T.Block, ...
    T.ExperimentalTrial, T.CoPStoredIndex, T.CoPAnalysisTrial, ...
    T.CoPChronologicalRank, T.CoPManual, emgTrial, analysisWindow_s, ...
    includePosturography, includeAmplitudeTA, includeAmplitudeGM, ...
    includeCoactivation, includeSynergy, T.CoPMappingConfidence, ...
    maskVersion, inclusionRule, ...
    'VariableNames', {'MaskRow','TrialKey','Subject','Group','Block', ...
    'ExperimentalTrial','CoPStoredIndex','CoPAnalysisTrial', ...
    'CoPChronologicalRank','CoPManual','EMGTrial','AnalysisWindow_s', ...
    'IncludePosturography','IncludeAmplitudeTA','IncludeAmplitudeGM', ...
    'IncludeCoactivation','IncludeSynergy','MappingConfidence', ...
    'MaskVersion','InclusionRule'});

subjects = unique(TrialMask.Subject, 'stable');
blocks = ["B1","B2","B3"];
rows = cell(numel(subjects)*numel(blocks), 6);
row = 0;
for s = 1:numel(subjects)
    for b = 1:numel(blocks)
        row = row + 1;
        idx = TrialMask.Subject == subjects(s) & TrialMask.Block == blocks(b);
        trials = TrialMask.ExperimentalTrial(idx);
        rows(row,:) = {subjects(s), TrialMask.Group(find(idx,1)), ...
            blocks(b), sum(idx), join(string(trials), ','), ...
            all(diff(trials) > 0)};
    end
end
MaskSummary = cell2table(rows, 'VariableNames', { ...
    'Subject','Group','Block','NIncludedTrials', ...
    'IncludedExperimentalTrials','StrictlyIncreasing'});

validate_mask(TrialMask, MaskSummary, integrationDir);

writetable(TrialMask, fullfile(integrationDir, ...
    'analysis_trial_mask_3s.csv'));
save(fullfile(integrationDir, 'analysis_trial_mask_3s.mat'), ...
    'TrialMask','MaskSummary');
writetable(MaskSummary, fullfile(qualityDir, ...
    'analysis_trial_mask_3s_summary.csv'));

fprintf('Definitive 3-s analysis mask written: %d trials in %d blocks.\n', ...
    height(TrialMask), height(MaskSummary));
end

function validate_mask(M, S, integrationDir)
if height(M) ~= 1209
    error('Expected 1209 trials, found %d.', height(M));
end
if height(S) ~= 81
    error('Expected 81 subject-blocks, found %d.', height(S));
end
if height(unique(M(:,{'Subject','Block','ExperimentalTrial'}),'rows')) ~= height(M)
    error('Duplicate Subject-Block-Trial keys in mask.');
end
if height(unique(M(:,{'TrialKey'}),'rows')) ~= height(M)
    error('Duplicate TrialKey values in mask.');
end
if any(M.ExperimentalTrial ~= M.EMGTrial)
    error('ExperimentalTrial and EMGTrial must match exactly.');
end
if any(~isfinite(M.CoPStoredIndex)) || any(~isfinite(M.CoPAnalysisTrial))
    error('Every included trial must have valid CoP indices.');
end
if ~all(S.StrictlyIncreasing)
    error('At least one subject-block is not strictly ordered.');
end

P = readtable(fullfile(integrationDir, '..', '05_metricas_posturo', ...
    'canonicas', 'posturography_metrics_canonical_per_trial.csv'), ...
    'TextType','string');
maskKeys = sortrows(M(:,{'Subject','Block','ExperimentalTrial'}), ...
    {'Subject','Block','ExperimentalTrial'});
posturoKeys = sortrows(P(:,{'Subject','Block','ExperimentalTrial'}), ...
    {'Subject','Block','ExperimentalTrial'});
if ~isequal(maskKeys, posturoKeys)
    error('Mask keys differ from canonical posturography metric keys.');
end

if ~isempty(getenv('SLST_COP_DECISIONS_FILE'))
    decisions = slst_cop_decisions();
    keyNames = {'Subject','Block','ExperimentalTrial'};
    rejected = decisions(~decisions.CoPIncluded,keyNames);
    assert(~any(ismember(maskKeys,rejected,'rows')), ...
        'The archived mask contains a rejected CoP trial.');
end
end
