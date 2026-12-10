function Audit = IT2_TF_01_auditar_onsets(eegRoot, outputParent)
% Auditoría de marcas de los ensayos, insumo de la reconstrucción.
% Study inputs and generated outputs are not distributed with this code.

if nargin < 1 || isempty(eegRoot)
    eegRoot = slst_path('eeg');
end
if nargin < 2 || isempty(outputParent)
    outputParent = fullfile(eegRoot, 'final', 'Iteracion_2', ...
        '02_resultados', 'TF_SLST_onset', 'auditoria');
end
eegRoot = char(eegRoot);
finalRoot = fullfile(eegRoot, 'final');
inventoryFile = fullfile(finalRoot, '03_resultados', 'semg', ...
    'tiempo_frecuencia', 'auditoria', 'TF_canonical_trial_inventory_long.csv');
qcFile = fullfile(finalRoot, '03_resultados', 'semg', ...
    'tiempo_frecuencia', 'auditoria', 'TF_source_combination_QC.csv');
assert(isfile(inventoryFile), 'Missing inventory: %s', inventoryFile);
assert(isfile(qcFile), 'Missing source QC: %s', qcFile);

params = struct('BaselineInstruction_s', [-1.0 -0.4], ...
    'TargetFromOnset_s', [0 3], 'ComputationEpochInstruction_s', [-3 7], ...
    'WaveletHalfSupport_s', 1, 'SampleRate_Hz', 1024, ...
    'Frequency_Hz', 20:200, 'Cycles', 6);
I = readtable(inventoryFile, 'TextType', 'string');
Q = readtable(qcFile, 'TextType', 'string');
required = ["Subject","Group","Block","Muscle","TrialKey", ...
    "ExperimentalTrial","TFValid","SLSTRel_s","JoinKey"];
assert(all(ismember(required, string(I.Properties.VariableNames))), ...
    'Required inventory columns are missing.');
assert(height(I) == 2418 && numel(unique(I.Subject)) == 27, ...
    'Expected 1209 canonical trials x two muscles, and 27 participants.');
assert(numel(unique(I.JoinKey)) == height(I), 'Duplicate trial/muscle keys.');
valid = localLogical(I.TFValid);
T = I(valid & ismember(I.Block, ["B2","B3"]), :);
assert(sum(T.Muscle == "TA") == 781 && sum(T.Muscle == "GM") == 788, ...
    'B2/B3 TF-valid counts differ from audited inventory (TA=781, GM=788).');
assert(all(isfinite(T.SLSTRel_s)), 'Missing onset among selected trials.');
assert(all(Q.Status == "OK"), 'The original source QC is not entirely OK.');
assert(numel(unique(T.Subject)) == 27, 'Participant lost from B2/B3.');

if exist('pop_loadset', 'file') ~= 2
    eeglabDir = fullfile(eegRoot, 'Files', 'EMG_bipolar', 'eeglab2026.0.0');
    assert(isfolder(eeglabDir), 'Missing EEGLAB folder: %s', eeglabDir);
    addpath(eeglabDir);
    eeglab('nogui');
end
assert(exist('pop_loadset', 'file') == 2, 'EEGLAB pop_loadset not available.');

n = height(T);
T.SourceSet = strings(n,1);
T.EventOnset_s = nan(n,1);
T.InventoryEventDifference_s = nan(n,1);
T.EpochAnchorRounding_s = nan(n,1);
T.OnsetGridRounding_s = nan(n,1);
T.BaselineStartFromOnset_s = nan(n,1);
T.BaselineEndFromOnset_s = nan(n,1);
T.WindowEndFromInstruction_s = nan(n,1);
T.PostConvolutionMargin_s = nan(n,1);
T.BaselineAndWindowCovered = false(n,1);
T.FullWaveletSupportCovered = false(n,1);
T.OnsetWithinInstructionTrial = false(n,1);
T.OriginClassification = repmat("not_recorded", n,1);
fileRows = cell(0,7);
subjects = unique(T.Subject, 'stable');

fprintf('\n=== TF SLST: STEP 1, HEADER/EVENT AUDIT ===\n');
fprintf('Baseline: -1.0 to -0.4 s from instruction (UNCHANGED).\n');
fprintf('Target: 0 to 3 s from each existing trial onset.\n');
fprintf('TA: 781 trials | GM: 788 trials | 27 participants.\n');

for isub = 1:numel(subjects)
    subj = subjects(isub);
    for blk = ["B2","B3"]
        mark = 11 + double(blk == "B3");
        setDir = fullfile(eegRoot, 'Files', char(subj), 'EMG', ...
            'EMG_bipolar', 'Epoched_extended', char(blk));
        setName = sprintf('%s_%s_block.set', subj, blk);
        setFile = fullfile(setDir, setName);
        assert(isfile(setFile), 'Missing input: %s', setFile);
        EEG = localReadHeader(setDir, setName);
        fs = double(EEG.srate);
        assert(fs == params.SampleRate_Hz, '%s: sample rate differs.', setFile);
        assert(double(EEG.trials) == 1, '%s: expected continuous block.', setFile);
        labels = string({EEG.chanlocs.labels});
        assert(all(ismember(["TA","GM"], labels)), ...
            '%s: TA or GM channel missing.', setFile);
        localCheckSignalDependency(EEG, setDir, setFile);
        assert(~isempty(EEG.event), '%s: missing events.', setFile);
        events = EEG.event;
        lat = double([events.latency]);
        typ = strings(1,numel(events));
        codes = nan(size(lat));
        for ie = 1:numel(events)
            typ(ie) = string(events(ie).type);
            if isnumeric(events(ie).type)
                codes(ie) = double(events(ie).type);
            else
                token = regexp(char(typ(ie)), '\d+', 'match', 'once');
                if ~isempty(token), codes(ie) = str2double(token); end
            end
        end
        assert(all(isfinite(lat)), '%s: nonfinite event latency.', setFile);
        idxMark = find(codes == mark);
        idxOnset = find(contains(typ, 'SLST_onset', 'IgnoreCase', true));
        assert(~isempty(idxMark) && ~isempty(idxOnset), ...
            '%s: instruction/onset events missing.', setFile);

        originalOnset = []; markLat = []; onsetIndex = []; onsetInside = [];
        for k = 1:numel(idxMark)
            ml = lat(idxMark(k));
            ini = round(ml - 3*fs);
            fin = round(ml + 7*fs);
            if ini < 1 || fin > double(EEG.pnts), continue; end
            later = idxOnset(lat(idxOnset) > ml);
            if isempty(later), continue; end
            [~, order] = min(lat(later));
            oi = later(order);
            nextMark = inf;
            subsequent = lat(idxMark(lat(idxMark) > ml));
            if ~isempty(subsequent), nextMark = min(subsequent); end
            inTrial = lat(oi) < nextMark;
            nInTrial = sum(lat(idxOnset) > ml & lat(idxOnset) < nextMark);
            originalOnset(end+1) = (lat(oi)-ml)/fs; %#ok<AGROW>
            markLat(end+1) = ml; %#ok<AGROW>
            onsetIndex(end+1) = oi; %#ok<AGROW>
            onsetInside(end+1) = inTrial && nInTrial == 1; %#ok<AGROW>
        end
        q = Q(Q.Subject == subj & Q.Block == blk, :);
        expected = unique(q.NTrialsOriginal);
        assert(numel(expected) == 1 && numel(originalOnset) == expected, ...
            '%s: reconstructed epoch count differs from source inventory.', setFile);
        rows = find(T.Subject == subj & T.Block == blk);
        tr = double(T.ExperimentalTrial(rows));
        assert(all(tr >= 1 & tr <= numel(originalOnset) & tr == round(tr)), ...
            '%s: invalid canonical original-trial index.', setFile);
        ons = originalOnset(tr)';
        T.SourceSet(rows) = string(setFile);
        T.EventOnset_s(rows) = ons;
        T.InventoryEventDifference_s(rows) = ons - T.SLSTRel_s(rows);
        T.EpochAnchorRounding_s(rows) = (round(markLat(tr))-markLat(tr))'/fs;
        T.OnsetGridRounding_s(rows) = round(ons*fs)/fs - ons;
        T.BaselineStartFromOnset_s(rows) = -1.0 - ons;
        T.BaselineEndFromOnset_s(rows) = -0.4 - ons;
        T.WindowEndFromInstruction_s(rows) = ons + 3;
        T.PostConvolutionMargin_s(rows) = 7 - (ons+3);
        T.BaselineAndWindowCovered(rows) = ons >= -3 & ons+3 <= 7;
        T.FullWaveletSupportCovered(rows) = ons-1 >= -3 & ons+4 <= 7;
        T.OnsetWithinInstructionTrial(rows) = logical(onsetInside(tr))';
        for j = 1:numel(rows)
            ev = events(onsetIndex(tr(j)));
            T.OriginClassification(rows(j)) = localOrigin(ev);
        end
        maxDiff = max(abs(T.InventoryEventDifference_s(rows)));
        fileRows(end+1,:) = {subj, blk, string(setFile), ...
            numel(originalOnset), fs, maxDiff, string(strjoin(fieldnames(events), ','))}; %#ok<AGROW>
        fprintf('%s %s | trials=%d | max onset mismatch=%.6f s\n', ...
            subj, blk, numel(originalOnset), maxDiff);
        clear EEG events;
    end
end

Files = cell2table(fileRows, 'VariableNames', {'Subject','Block', ...
    'SourceSet','OriginalEpochs','SampleRate_Hz','MaxOnsetMismatch_s','EventFields'});
Summary = localSummary(T);
checks = [all(abs(T.InventoryEventDifference_s) < 2/params.SampleRate_Hz), ...
    all(T.BaselineAndWindowCovered), all(T.FullWaveletSupportCovered), ...
    all(T.OnsetWithinInstructionTrial)];
Audit = struct('Parameters', params, 'Trials', T, 'Files', Files, ...
    'Summary', Summary, 'PassedTechnicalChecks', all(checks), ...
    'CheckNames', {{'onset_identity','window_coverage','wavelet_support','unique_trial_onset'}}, ...
    'Checks', checks, 'InventoryFile', inventoryFile, ...
    'OnsetOriginNote', ['not_recorded means unknown provenance, not missing onset. ' ...
    'No trial was excluded and no marker was redetected.']);

stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
outDir = fullfile(outputParent, stamp);
assert(~isfolder(outDir), 'Output folder already exists; refusing overwrite.');
mkdir(outDir);
writetable(T, fullfile(outDir, 'TF_SLST_01_trial_event_audit.csv'));
writetable(Summary, fullfile(outDir, 'TF_SLST_01_group_block_summary.csv'));
writetable(Files, fullfile(outDir, 'TF_SLST_01_source_headers.csv'));
save(fullfile(outDir, 'TF_SLST_01_audit.mat'), 'Audit', '-v7');
disp(Summary);
fprintf('\nUnclassified onset origins: %d/%d trial-muscle rows.\n', ...
    sum(T.OriginClassification == "not_recorded"), height(T));
fprintf('Output: %s\n', outDir);
if ~all(checks)
    error('Technical audit failed. Inspect saved outputs before calculating TF.');
end
fprintf('PASS: technical inputs ready for the next step.\n');
fprintf('No TF maps or permutation tests were calculated.\n');
end

function result = localLogical(values)
if islogical(values)
    result = values;
elseif isnumeric(values)
    assert(all(ismember(values, [0 1])), 'Invalid boolean column.');
    result = logical(values);
else
    s = lower(strtrim(string(values)));
    assert(all(ismember(s, ["0","1","true","false"])), 'Invalid boolean column.');
    result = ismember(s, ["1","true"]);
end
end

function localCheckSignalDependency(EEG, setDir, setFile)
names = strings(0,1);
if isfield(EEG,'datfile') && ~isempty(EEG.datfile)
    names(end+1,1) = localPathText(EEG.datfile,'EEG.datfile');
end
if ischar(EEG.data) || isstring(EEG.data)
    dataName = localPathText(EEG.data,'EEG.data');
    if strlength(dataName) > 0, names(end+1,1) = dataName; end
elseif isnumeric(EEG.data) && ~isempty(EEG.data)
    expected = double(EEG.nbchan)*double(EEG.pnts)*double(EEG.trials);
    assert(numel(EEG.data) == expected, '%s: embedded signal size mismatch.',setFile);
    return;
end
names = unique(names(:),'stable');
candidates = strings(0,1);
for k = 1:numel(names)
    name = names(k); % One scalar filename, never a column of multiple names.
    if strlength(name) == 0 || any(strcmpi(name,["in set file","EEGDATA"]))
        continue; % EEGLAB storage markers are not filesystem paths.
    end
    candidates(end+1,1) = name;
    candidates(end+1,1) = string(fullfile(setDir,char(name)));
    normalized = strrep(char(name),char(92),'/');
    [~,base,ext] = fileparts(normalized);
    candidates(end+1,1) = string(fullfile(setDir,[base ext]));
    if isfield(EEG,'filepath') && ~isempty(EEG.filepath)
        folder = localPathText(EEG.filepath,'EEG.filepath');
        candidates(end+1,1) = string(fullfile(char(folder),char(name)));
    end
end
candidates = unique(candidates(:),'stable');
if any(isfile(candidates)), return; end

vars = whos('-file',setFile);
numericClasses = {'single','double','int8','uint8','int16','uint16', ...
    'int32','uint32','int64','uint64'};
expected = double(EEG.nbchan)*double(EEG.pnts)*double(EEG.trials);
for k = 1:numel(vars)
    if any(strcmp(vars(k).name,{'data','EEGDATA'})) && ...
            any(strcmp(vars(k).class,numericClasses)) && prod(vars(k).size) == expected
        return;
    end
end
error('IT2:SignalDependencyMissing', ...
    '%s: no external signal file or verified embedded signal was found. Checked: %s', ...
    setFile,char(strjoin(candidates,' | ')));
end

function text = localPathText(value,label)
if ischar(value) && (isvector(value) || isempty(value))
    text = string(reshape(value,1,[]));
elseif isstring(value) && isscalar(value) && ~ismissing(value)
    text = value;
elseif iscell(value) && isscalar(value)
    text = localPathText(value{1},label);
else
    error('IT2:InvalidPathMetadata','%s must contain one text path.',label);
end
text = strtrim(text);
end

function EEG = localReadHeader(setDir,setName)
previousFolder = pwd;
cleanup = onCleanup(@() cd(previousFolder)); %#ok<NASGU>
cd(setDir);
EEG = pop_loadset('filename',setName,'filepath',setDir,'loadmode','info');
end

function origin = localOrigin(ev)
origin = "not_recorded";
fields = {'onset_method','detection_method','onset_source','onset_origin'};
for k = 1:numel(fields)
    f = fields{k};
    if isfield(ev,f) && ~isempty(ev.(f))
        origin = string(ev.(f));
        return;
    end
end
end

function S = localSummary(T)
rows = cell(0,11);
for muscle = ["TA","GM"]
    for group = ["placebo","anestesia"]
        for block = ["B2","B3"]
            C = T(T.Muscle == muscle & T.Group == group & T.Block == block,:);
            assert(~isempty(C), 'Missing group/block/muscle combination.');
            v = C.EventOnset_s;
            rows(end+1,:) = {muscle,group,block,numel(unique(C.Subject)), ...
                height(C),min(v),median(v),max(v), ...
                sum(~C.BaselineAndWindowCovered), ...
                sum(~C.FullWaveletSupportCovered), ...
                sum(C.OriginClassification == "not_recorded")}; %#ok<AGROW>
        end
    end
end
S = cell2table(rows,'VariableNames',{'Muscle','Group','Block','Participants', ...
    'Trials','MinOnset_s','MedianOnset_s','MaxOnset_s','IncompleteWindow', ...
    'InsufficientWaveletSupport','OriginNotRecorded'});
end
