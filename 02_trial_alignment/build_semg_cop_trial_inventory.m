function [Inventory, Summary] = build_semg_cop_trial_inventory()
% Inventario conjunto CoP–sEMG; cotejar con la ejecución operativa.
% Study inputs and generated outputs are not distributed with this code.

scriptDir = fileparts(mfilename('fullpath'));
projectDir = slst_path('final');
identityDir = fullfile(projectDir, '04_tablas_identidad');
emgSourceDir = fullfile(projectDir, '07_emg_fuentes', 'tablas_trial');
integrationDir = fullfile(projectDir, '08_integracion');
qualityDir = fullfile(projectDir, '06_control_calidad');
if ~isfolder(emgSourceDir), mkdir(emgSourceDir); end
if ~isfolder(integrationDir), mkdir(integrationDir); end

driveRoot = slst_path('eeg');
emgRoot = fullfile(driveRoot, 'Files', 'EMG_bipolar');

amplitudeFile = fullfile(emgRoot, 'EMG Amplitud123', ...
    'emg_amplitude_metrics_TA_GM_3s.mat');
coactivationFile = fullfile(emgRoot, 'EMG Coactivacion123', ...
    'emg_coactivation_TA_GM_3s.mat');
synergyFile = fullfile(emgRoot, 'EMG Sinergia123', ...
    'emg_sinergia_TA_GM_3s.mat');
psdFile = fullfile(emgRoot, 'EMG PSD123', ...
    'emg_psd_TA_GM_blocks_3s.mat');
peakPsdFile = fullfile(emgRoot, 'EMG PSD123', ...
    'emg_psd_TA_GM_peakfreq_123.mat');

Smap = load(fullfile(identityDir, 'canonical_trial_map.mat'), 'TrialMap');
map = sortrows(Smap.TrialMap, {'Subject','Block','ExperimentalTrial'});

A = load(amplitudeFile, 'AmplitudeTrials');
C = load(coactivationFile, 'CoactTrials');
S = load(synergyFile, 'SinergiaTrials');
P = load(psdFile, 'PSD_Blocks');
K = load(peakPsdFile, 'PeakPSD_123');

amp = normalize_keys(A.AmplitudeTrials);
coact = normalize_keys(C.CoactTrials);
synergy = normalize_keys(S.SinergiaTrials);
psd = normalize_keys(P.PSD_Blocks);
peakPsd = normalize_keys(K.PeakPSD_123);
peakPsd = peakPsd(peakPsd.AnalysisWin_sec == 3, :);

writetable(amp, fullfile(emgSourceDir, 'amplitude_trials_3s.csv'));
writetable(coact, fullfile(emgSourceDir, 'coactivation_trials_3s.csv'));
writetable(synergy, fullfile(emgSourceDir, 'synergy_trials_3s.csv'));
writetable(psd, fullfile(emgSourceDir, 'psd_blocks_3s.csv'));
writetable(peakPsd, fullfile(emgSourceDir, 'peak_psd_blocks_3s.csv'));

n = height(map);
ampTA = false(n,1);
ampGM = false(n,1);
coactPresent = false(n,1);
synergyPresent = false(n,1);
psdBlockTA = false(n,1);
psdBlockGM = false(n,1);
peakPsdBlockTA = false(n,1);
peakPsdBlockGM = false(n,1);

for k = 1:n
    subject = map.Subject(k);
    block = map.Block(k);
    trial = map.ExperimentalTrial(k);

    ampTA(k) = any(amp.Subject == subject & amp.Block == block & ...
        amp.Trial == trial & amp.Muscle == "TA");
    ampGM(k) = any(amp.Subject == subject & amp.Block == block & ...
        amp.Trial == trial & amp.Muscle == "GM");
    coactPresent(k) = any(coact.Subject == subject & ...
        coact.Block == block & coact.Trial == trial);
    synergyPresent(k) = any(synergy.Subject == subject & ...
        synergy.Block == block & synergy.Trial == trial);

    psdBlockTA(k) = any(psd.Subject == subject & psd.Block == block & ...
        psd.Muscle == "TA");
    psdBlockGM(k) = any(psd.Subject == subject & psd.Block == block & ...
        psd.Muscle == "GM");
    peakPsdBlockTA(k) = any(peakPsd.Subject == subject & ...
        peakPsd.Block == block & peakPsd.Muscle == "TA");
    peakPsdBlockGM(k) = any(peakPsd.Subject == subject & ...
        peakPsd.Block == block & peakPsd.Muscle == "GM");
end

trialEMGComplete = ampTA & ampGM & coactPresent & synergyPresent;
eligibleTrialEMG = logical(map.CoPIncluded) & trialEMGComplete;
psdTrialLevelPresent = false(n,1);

note = strings(n,1);
for k = 1:n
    parts = strings(0,1);
    if ~map.CoPIncluded(k)
        parts(end+1) = "CoP: " + map.ExclusionReason(k); %#ok<AGROW>
    end
    if ~trialEMGComplete(k)
        parts(end+1) = "trial-level 3-s sEMG unavailable"; %#ok<AGROW>
    end
    if psdBlockTA(k) || psdBlockGM(k)
        parts(end+1) = "PSD 3 s available only at block level"; %#ok<AGROW>
    end
    note(k) = join(parts, "; ");
end

Inventory = table(map.Subject, map.Group, map.Block, ...
    map.NProtocolTrials, map.ExperimentalTrial, logical(map.CoPIncluded), ...
    map.AnalysisTrial, map.CoPStoredIndex, map.ChronologicalRank, ...
    logical(map.Manual), map.MappingConfidence, map.ExclusionReason, ...
    ampTA, ampGM, coactPresent, synergyPresent, trialEMGComplete, ...
    psdBlockTA, psdBlockGM, peakPsdBlockTA, peakPsdBlockGM, ...
    psdTrialLevelPresent, eligibleTrialEMG, note, ...
    'VariableNames', {'Subject','Group','Block','NProtocolTrials', ...
    'ExperimentalTrial','CoPIncluded','CoPAnalysisTrial','CoPStoredIndex', ...
    'CoPChronologicalRank','CoPManual','CoPMappingConfidence', ...
    'CoPExclusionReason','AmplitudeTA_Trial3s_Present', ...
    'AmplitudeGM_Trial3s_Present','Coactivation_Trial3s_Present', ...
    'Synergy_Trial3s_Present','TrialEMG3s_Complete', ...
    'PSD_TA_Block3s_Present','PSD_GM_Block3s_Present', ...
    'PeakPSD_TA_Block3s_Present','PeakPSD_GM_Block3s_Present', ...
    'PSD_Trial3s_Present','Eligible_TrialEMG3s_CoP','InventoryNote'});

validate_inventory(Inventory, amp, coact, synergy, psd, peakPsd);

subjects = unique(Inventory.Subject, 'stable');
blocks = ["B1","B2","B3"];
summaryRows = cell(numel(subjects)*numel(blocks), 11);
row = 0;
for s = 1:numel(subjects)
    for b = 1:numel(blocks)
        row = row + 1;
        idx = Inventory.Subject == subjects(s) & Inventory.Block == blocks(b);
        T = Inventory(idx,:);
        summaryRows(row,:) = {subjects(s), T.Group(1), blocks(b), ...
            height(T), sum(T.CoPIncluded), sum(T.TrialEMG3s_Complete), ...
            sum(T.Eligible_TrialEMG3s_CoP), any(T.PSD_TA_Block3s_Present), ...
            any(T.PSD_GM_Block3s_Present), ...
            any(T.PeakPSD_TA_Block3s_Present), ...
            any(T.PeakPSD_GM_Block3s_Present)};
    end
end
Summary = cell2table(summaryRows, 'VariableNames', { ...
    'Subject','Group','Block','NProtocolTrials','NCoPIncluded', ...
    'NTrialEMG3sComplete','NEligibleTrialEMG3s_CoP', ...
    'PSD_TA_Block3sAvailable','PSD_GM_Block3sAvailable', ...
    'PeakPSD_TA_Block3sAvailable','PeakPSD_GM_Block3sAvailable'});

writetable(Inventory, fullfile(integrationDir, ...
    'semg_3s_cop_trial_inventory.csv'));
writetable(Summary, fullfile(qualityDir, ...
    'semg_3s_cop_trial_inventory_summary.csv'));
save(fullfile(integrationDir, 'semg_3s_cop_trial_inventory.mat'), ...
    'Inventory','Summary');

fprintf('3-s sEMG-CoP inventory: %d protocol trials, %d CoP trials.\n', ...
    height(Inventory), sum(Inventory.CoPIncluded));
fprintf('Eligible trial-level 3-s sEMG-CoP pairs: %d.\n', ...
    sum(Inventory.Eligible_TrialEMG3s_CoP));
fprintf('TF intentionally deferred. PSD is documented as block-level only.\n');
end

function T = normalize_keys(T)
T.Subject = string(T.Subject);
T.Group = string(T.Group);
T.Block = string(T.Block);
if ismember('Muscle', T.Properties.VariableNames)
    T.Muscle = string(T.Muscle);
end
end

function validate_inventory(I, amp, coact, synergy, psd, peakPsd)
if height(unique(I(:,{'Subject','Block','ExperimentalTrial'}),'rows')) ~= height(I)
    error('Inventory contains duplicate Subject-Block-Trial keys.');
end
if height(amp) ~= 2592 || height(coact) ~= 1296 || height(synergy) ~= 1296
    error('Unexpected row count in a trial-level 3-s sEMG source.');
end
if height(psd) ~= 69822 || height(peakPsd) ~= 162
    error('Unexpected row count in a block-level 3-s PSD source.');
end
if ~all(I.TrialEMG3s_Complete(I.ExperimentalTrial <= 16))
    error('Trial-level 3-s sEMG is incomplete within trials 1-16.');
end
if any(I.PSD_Trial3s_Present)
    error('Final Resultados 123 PSD must not be labeled trial-level.');
end
if ~all(I.PSD_TA_Block3s_Present & I.PSD_GM_Block3s_Present & ...
        I.PeakPSD_TA_Block3s_Present & I.PeakPSD_GM_Block3s_Present)
    error('One or more subject-blocks lack a final 3-s PSD source.');
end
end
