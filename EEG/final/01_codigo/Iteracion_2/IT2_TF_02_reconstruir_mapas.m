function Run = IT2_TF_02_reconstruir_mapas(mode, eegRoot, outputParent)
% Reconstrucción por inicio de ensayo sin cambiar la referencia de potencia preinstrucción.
% Study inputs and generated outputs are not distributed with this code.

if nargin < 1 || isempty(mode), mode = 'full'; end
mode = lower(char(mode));
assert(strcmp(mode, 'full'), 'This script reconstructs the full analysis cohort.');
if nargin < 2 || isempty(eegRoot)
    eegRoot = slst_path('eeg');
end
eegRoot = char(eegRoot);
finalRoot = fullfile(eegRoot, 'final');
if nargin < 3 || isempty(outputParent)
    outputParent = fullfile(finalRoot, 'Iteracion_2', '02_resultados', ...
        'TF_SLST_onset', 'mapas');
end
outputParent = char(outputParent);
inventoryFile = fullfile(finalRoot, '03_resultados', 'semg', ...
    'tiempo_frecuencia', 'auditoria', 'TF_canonical_trial_inventory_long.csv');
sourceQCFile = fullfile(finalRoot, '03_resultados', 'semg', ...
    'tiempo_frecuencia', 'auditoria', 'TF_source_combination_QC.csv');
referenceFile = fullfile(finalRoot, '03_resultados', 'semg', ...
    'tiempo_frecuencia', 'mapas_markerlocked_canonicos', ...
    'tf_emg_final_morlet_canonical_markerlocked.mat');
for path = {inventoryFile, sourceQCFile, referenceFile}
    assert(isfile(path{1}), 'Missing input: %s', path{1});
end

P = struct();
P.SampleRate_Hz = 1024;
P.EpochInstruction_s = [-3 7];
P.BaselineInstruction_s = [-1.0 -0.4];
P.ReferenceSavedInstruction_s = [-1.5 4.0];
P.SavedOnset_s = [0 3];
P.Frequencies_Hz = 20:1:200;
P.Cycles = 6;
P.WaveletSupport_s = [-1 1];
P.ReferenceTolerance_dB = 5e-4;
P.OnsetInventoryTolerance_s = 2/P.SampleRate_Hz;
P.AlignmentMethod = 'linear interpolation of trial LINEAR POWER at existing event sample coordinates';
P.BaselineEstimator = 'temporal median of unshifted trial-mean linear power in original instruction baseline';
P.Aggregation = 'mean of onset-aligned linear trial powers / unchanged instruction baseline, then 10*log10';
P.ParticipantBlocks = {'B2','B3'};
P.Muscles = {'TA','GM'};
P.PermutationPerformed = false;
localTestAlignment();

I = readtable(inventoryFile, 'TextType', 'string');
Q = readtable(sourceQCFile, 'TextType', 'string');
required = ["Subject","Group","Block","Muscle","TrialKey", ...
    "ExperimentalTrial","TFValid","SLSTRel_s","JoinKey"];
assert(all(ismember(required, string(I.Properties.VariableNames))), ...
    'Required inventory columns missing.');
assert(height(I) == 2418 && numel(unique(I.Subject)) == 27, ...
    'Expected 1209 canonical trials x two muscles and 27 participants.');
assert(numel(unique(I.JoinKey)) == height(I), 'Duplicate trial/muscle keys.');
valid = localLogical(I.TFValid);
T = I(valid & ismember(I.Block, ["B2","B3"]), :);
assert(sum(T.Muscle == "TA") == 781 && sum(T.Muscle == "GM") == 788, ...
    'Unexpected TF-valid B2/B3 trial counts. No automatic sample changes allowed.');
assert(all(isfinite(T.SLSTRel_s)), 'Missing trial onset.');
subjects = unique(T.Subject, 'stable');
assert(numel(subjects) == 27, 'Expected 27 participants.');
assert(height(unique(T(:,{'Subject','Block','Muscle'}),'rows')) == 108, ...
    'Expected every participant x block x muscle combination.');
G = unique(T(:,{'Subject','Group'}), 'rows');
assert(height(G) == 27 && sum(G.Group == "placebo") == 15 && ...
    sum(G.Group == "anestesia") == 12, 'Group allocation differs from canonical inventory.');
assert(all(Q.Status == "OK"), 'Original source QC contains non-OK entries.');
Tused = T;

if exist('pop_loadset', 'file') ~= 2
    eeglabDir = fullfile(eegRoot, 'Files', 'EMG_bipolar', 'eeglab2026.0.0');
    assert(isfolder(eeglabDir), 'Missing EEGLAB: %s', eeglabDir);
    addpath(eeglabDir);
    eeglab('nogui');
end
assert(exist('pop_loadset', 'file') == 2, 'EEGLAB pop_loadset unavailable.');
fprintf('\n=== TF SLST: RECONSTRUCT MAPS (%s) ===\n', upper(mode));
fprintf('Baseline: -1.0 to -0.4 s from INSTRUCTION, unchanged.\n');
fprintf('Saved maps: 0 to 3 s from each existing trial SLST_onset.\n');
fprintf('Participants: %d | expected maps: %d\n', numel(subjects), numel(subjects)*4);
fprintf('Loading original averaged maps for numerical reproduction control...\n');
R = load(referenceFile, 'tf_emg_final');
assert(isfield(R,'tf_emg_final'), 'Reference structure missing.');
Reference = R.tf_emg_final;
clear R;

fs = P.SampleRate_Hz;
nData = round(diff(P.EpochInstruction_s)*fs)+1;
tFull = P.EpochInstruction_s(1) + (0:nData-1)/fs;
idxBase = tFull >= P.BaselineInstruction_s(1) & tFull <= P.BaselineInstruction_s(2);
idxRef = tFull >= P.ReferenceSavedInstruction_s(1) & tFull <= P.ReferenceSavedInstruction_s(2);
nOut = round(diff(P.SavedOnset_s)*fs)+1;
tOnset = (0:nOut-1)/fs;
waveletTime = P.WaveletSupport_s(1):1/fs:P.WaveletSupport_s(2);
nWave = numel(waveletTime);
halfWave = floor(nWave/2);
nConv = nWave+nData-1;
assert(nnz(idxBase) > 0 && nOut == 3073, 'Unexpected analysis grid.');

stamp = char(datetime('now','Format','yyyyMMdd_HHmmss_SSS'));
outDir = fullfile(outputParent, [mode '_' stamp]);
assert(~isfolder(outDir), 'Refusing to overwrite an existing run.');
mkdir(outDir);
checkpointDir = fullfile(outDir, 'checkpoints');
mkdir(checkpointDir);
writetable(Tused, fullfile(outDir, 'TF_SLST_selected_inventory.csv'));
Metadata = struct('Created', char(datetime('now')), 'Mode', mode, ...
    'RunStatus', 'STARTED', 'Parameters', P, 'InventoryFile', inventoryFile, ...
    'SourceQCFile', sourceQCFile, 'ReferenceFile', referenceFile, ...
    'InventorySHA256', localSHA256(inventoryFile), ...
    'SourceQCSHA256', localSHA256(sourceQCFile), ...
    'Participants', subjects, 'ExpectedMaps', numel(subjects)*4, ...
    'OnsetOriginPolicy', 'existing events retained; no provenance inferred from proximity to 0.9 s', ...
    'B1Used', false, 'NewExclusionsApplied', false, ...
    'ROIPerformed', false, 'PermutationPerformed', false);
refInfo = dir(referenceFile);
Metadata.ReferenceBytes = refInfo.bytes;
Metadata.ReferenceModified = refInfo.date;
save(fullfile(outDir,'TF_SLST_run_specification.mat'), 'Metadata');

tf_emg_final = struct();
qcRows = cell(0,17);
trialRows = cell(0,16);
fileRows = cell(0,6);
try
    for isub = 1:numel(subjects)
        subj = char(subjects(isub));
        fprintf('\n[%d/%d] %s\n', isub, numel(subjects), subj);
        for ib = 1:2
            blk = P.ParticipantBlocks{ib};
            marker = 10+ib;
            setDir = fullfile(eegRoot,'Files',subj,'EMG','EMG_bipolar','Epoched_extended',blk);
            setName = sprintf('%s_%s_block.set',subj,blk);
            setFile = fullfile(setDir,setName);
            assert(isfile(setFile), 'Missing signal: %s',setFile);
            EEG = pop_loadset('filename',setName,'filepath',setDir);
            assert(double(EEG.srate) == fs && double(EEG.trials) == 1, ...
                '%s: unexpected sampling rate or noncontinuous input.',setFile);
            assert(isnumeric(EEG.data) && size(EEG.data,2) == double(EEG.pnts), ...
                '%s: signal not fully loaded.',setFile);
            labels = string({EEG.chanlocs.labels});
            channel = zeros(1,2);
            for im = 1:2
                hit = find(strcmpi(labels,P.Muscles{im}));
                assert(numel(hit) == 1, '%s: missing/duplicate muscle channel.',setFile);
                channel(im) = hit;
            end
            E = localEpochs(EEG,marker,P);
            originalCounts = unique(Q.NTrialsOriginal(Q.Subject == string(subj) & Q.Block == string(blk)));
            assert(numel(originalCounts) == 1 && numel(E.Start) == originalCounts, ...
                '%s: original trial numbering does not reproduce source QC.',setFile);
            epochs = zeros(2,nData,numel(E.Start),'double');
            for tr = 1:numel(E.Start)
                epochs(:,:,tr) = double(EEG.data(channel,E.Start(tr):E.Stop(tr)));
            end
            info = dir(setFile);
            fileRows(end+1,:) = {string(subj),string(blk),string(setFile), ...
                info.bytes,string(info.date),string(localSHA256(setFile))}; %#ok<AGROW>
            clear EEG;

            for im = 1:2
                musc = P.Muscles{im};
                C = Tused(Tused.Subject == string(subj) & Tused.Block == string(blk) & ...
                    Tused.Muscle == string(musc),:);
                C = sortrows(C,'ExperimentalTrial');
                tr = double(C.ExperimentalTrial(:));
                assert(~isempty(tr) && numel(unique(tr)) == numel(tr) && ...
                    all(tr >= 1 & tr <= numel(E.Start) & tr == round(tr)), ...
                    '%s-%s-%s: invalid selected original trial indices.',subj,blk,musc);
                ons = E.OnsetRel(tr);
                onsetMismatch = max(abs(ons(:)-C.SLSTRel_s));
                assert(onsetMismatch < P.OnsetInventoryTolerance_s, ...
                    '%s-%s-%s: event/inventory onset mismatch %.9f s.',subj,blk,musc,onsetMismatch);
                assert(all(E.UniqueOnset(tr)), ...
                    '%s-%s-%s: onset is missing or ambiguous inside its trial.',subj,blk,musc);
                firstSample = E.OnsetLatency(tr)-E.Start(tr)+1;
                lastSample = firstSample+3*fs;
                assert(all(firstSample-fs >= 1 & lastSample+fs <= nData), ...
                    '%s-%s-%s: insufficient full wavelet margin.',subj,blk,musc);
                nSelected = numel(tr);
                X = reshape(epochs(im,:,tr),nData,nSelected)';
                assert(all(isfinite(X(:))), ...
                    '%s-%s-%s: nonfinite signal in selected trials.',subj,blk,musc);
                dataX = fft(X,nConv,2);
                markerMean = zeros(numel(P.Frequencies_Hz),nData);
                alignedMean = zeros(numel(P.Frequencies_Hz),nOut);
                fprintf('  %s %s: %d trials; reconstructing Morlet',blk,musc,nSelected);
                for fi = 1:numel(P.Frequencies_Hz)
                    sigma = P.Cycles/(2*pi*P.Frequencies_Hz(fi));
                    wavelet = exp(2*1i*pi*P.Frequencies_Hz(fi).*waveletTime) .* ...
                        exp(-(waveletTime.^2)./(2*sigma^2));
                    waveletX = fft(wavelet,nConv);
                    waveletX = waveletX./max(abs(waveletX));
                    convolution = ifft(bsxfun(@times,dataX,waveletX),[],2);
                    convolution = convolution(:,halfWave+1:halfWave+nData);
                    power = abs(convolution).^2;
                    markerMean(fi,:) = mean(power,1);
                    aligned = localAlignLinearPower(power,firstSample,nOut);
                    alignedMean(fi,:) = mean(aligned,1);
                    if mod(fi,60) == 0, fprintf('.'); end
                end
                fprintf(' done.\n');
                baselinePower = median(markerMean(:,idxBase),2);
                assert(all(isfinite(baselinePower) & baselinePower > 0), ...
                    '%s-%s-%s: invalid original baseline power.',subj,blk,musc);
                markerDB = single(10*log10(markerMean(:,idxRef)./baselinePower));
                assert(isfield(Reference,subj) && isfield(Reference.(subj),blk) && ...
                    isfield(Reference.(subj).(blk),musc), 'Archived reference map missing.');
                old = Reference.(subj).(blk).(musc);
                [maxError,rmsError] = localCompareReference(old,markerDB,tFull(idxRef),tr,C,P);
                assert(maxError <= P.ReferenceTolerance_dB, ...
                    ['%s-%s-%s: archived map does NOT reproduce (max %.9g dB; tolerance %.9g). ' ...
                    'Do not change the tolerance or proceed to permutation before resolving inputs.'], ...
                    subj,blk,musc,maxError,P.ReferenceTolerance_dB);
                onsetDB = 10*log10(alignedMean./baselinePower);
                assert(all(isfinite(onsetDB(:))), 'Nonfinite onset-locked dB map.');

                S = struct();
                S.tf_dB = single(onsetDB);
                S.mean_linear_power = single(alignedMean);
                S.baseline_power = baselinePower;
                S.baseline_mean_linear_power_unshifted = single(markerMean(:,idxBase));
                S.baseline_times_instruction_s = tFull(idxBase);
                S.frex = P.Frequencies_Hz;
                S.times = tOnset;
                S.time_reference = 'each trial SLST_onset (t=0), aligned BEFORE trial averaging';
                S.baseline = P.BaselineInstruction_s;
                S.baseline_reference = 'INSTRUCTION; never pre-SLST_onset';
                S.computation_epoch = P.EpochInstruction_s;
                S.computation_epoch_reference = 'instruction';
                S.saved_window = P.SavedOnset_s;
                S.saved_window_reference = 'SLST_onset';
                S.srate = fs;
                S.nCycles = P.Cycles;
                S.group = char(C.Group(1));
                S.nTrials = nSelected;
                S.nTrials_orig = numel(E.Start);
                S.canonical_valid_trials = tr';
                S.trial_keys = C.TrialKey;
                S.slst_rel_times = ons(:)';
                S.source_onset_latency_samples = E.OnsetLatency(tr)';
                S.source_instruction_latency_samples = E.MarkerLatency(tr)';
                S.source_epoch_start_samples = E.Start(tr)';
                S.source_trial_onset_first_sample = firstSample(:)';
                S.aggregation = P.Aggregation;
                S.alignment = P.AlignmentMethod;
                S.rejection = 'unchanged canonical mask intersected with historical TFValid';
                S.source_set = setFile;
                S.reference_max_error_dB = maxError;
                S.reference_rms_error_dB = rmsError;
                tf_emg_final.(subj).(blk).(musc) = S;
                effective = (firstSample-1)/fs+P.EpochInstruction_s(1);
                qcRows(end+1,:) = {string(subj),C.Group(1),string(blk),string(musc), ...
                    numel(E.Start),nSelected,min(ons),median(ons),max(ons), ...
                    onsetMismatch,max(abs(effective(:)-ons(:))), ...
                    max(abs(firstSample-round(firstSample)))/fs, ...
                    min((nData-lastSample)/fs),maxError,rmsError, ...
                    P.ReferenceTolerance_dB,true}; %#ok<AGROW>
                for j = 1:nSelected
                    trialRows(end+1,:) = {string(subj),C.Group(j),string(blk),string(musc), ...
                        tr(j),C.TrialKey(j),ons(j),E.MarkerLatency(tr(j)), ...
                        E.OnsetLatency(tr(j)),E.Start(tr(j)),firstSample(j), ...
                        effective(j),-1-ons(j),-0.4-ons(j), ...
                        (nData-lastSample(j))/fs,E.OnsetOrigin(tr(j))}; %#ok<AGROW>
                end
                fprintf('    Reference reproduced: max error %.9g dB.\n',maxError);
                clear X dataX markerMean alignedMean markerDB onsetDB old S;
                clear convolution power aligned;
            end
            clear epochs;
        end
        ParticipantMaps = tf_emg_final.(subj); %#ok<NASGU>
        save(fullfile(checkpointDir,[subj '_B2B3_onset_maps.mat']), ...
            'ParticipantMaps','P','-v7.3');
        clear ParticipantMaps;
        localWriteQC(outDir,qcRows,trialRows,fileRows);
    end
    clear Reference;
    QC = localQCTable(qcRows);
    assert(height(QC) == numel(subjects)*4, 'Not all expected maps were created.');
    assert(sum(QC.NTrials(QC.Muscle == "TA")) == sum(Tused.Muscle == "TA") && ...
        sum(QC.NTrials(QC.Muscle == "GM")) == sum(Tused.Muscle == "GM"), ...
        'Trial counts changed during reconstruction.');
    assert(height(QC) == 108, 'Full cohort must contain 108 maps.');
    Metadata.RunStatus = 'COMPLETED_QC_PASSED';
    Metadata.Completed = char(datetime('now'));
    Metadata.MaximumReferenceError_dB = max(QC.ReferenceMaxError_dB);
    Metadata.NMaps = height(QC);
    Metadata.NTrialsTA = sum(QC.NTrials(QC.Muscle == "TA"));
    Metadata.NTrialsGM = sum(QC.NTrials(QC.Muscle == "GM"));
    outMat = fullfile(outDir,'tf_emg_final_morlet_canonical_slstonset_B2B3.mat');
    save(outMat,'tf_emg_final','Metadata','QC','-v7.3');
    localWriteQC(outDir,qcRows,trialRows,fileRows);
    save(fullfile(outDir,'TF_SLST_run_specification.mat'),'Metadata');
    localWriteReadme(outDir,Metadata);
catch ME
    Metadata.RunStatus = 'FAILED_DO_NOT_USE_FOR_INFERENCE';
    Metadata.ErrorIdentifier = ME.identifier;
    Metadata.ErrorMessage = ME.message;
    save(fullfile(outDir,'TF_SLST_run_failed.mat'),'Metadata');
    localWriteQC(outDir,qcRows,trialRows,fileRows);
    fprintf(2,'\nStopped. Audit/checkpoints retained in:\n%s\n',outDir);
    rethrow(ME);
end
Run = struct('Mode',mode,'OutputDirectory',outDir,'MapFile',outMat, ...
    'Passed',true,'NParticipants',numel(subjects),'NMaps',height(QC), ...
    'MaximumReferenceError_dB',Metadata.MaximumReferenceError_dB);
fprintf('\n=== COMPLETED: %s ===\n',upper(mode));
fprintf('Maps: %d | TA trials: %d | GM trials: %d\n', ...
    height(QC),Metadata.NTrialsTA,Metadata.NTrialsGM);
fprintf('Maximum archived-map error: %.9g dB\n',Metadata.MaximumReferenceError_dB);
fprintf('Output: %s\n',outMat);
fprintf('Baseline remains relative to instruction. B1 was NOT used.\n');
fprintf('No clusters, ROI or permutation tests were computed.\n');
end

function E = localEpochs(EEG,marker,P)
fs = P.SampleRate_Hz;
lat = double([EEG.event.latency]);
types = strings(size(lat));
codes = nan(size(lat));
for k = 1:numel(lat)
    value = EEG.event(k).type;
    types(k) = string(value);
    if isnumeric(value)
        codes(k) = double(value);
    else
        token = regexp(char(value),'\d+','match','once');
        if ~isempty(token), codes(k) = str2double(token); end
    end
end
assert(all(isfinite(lat)) && all(diff(lat) >= 0), 'Events are nonfinite or not ordered.');
idxMarker = find(codes == marker);
idxOnset = find(contains(types,'SLST_onset','IgnoreCase',true));
assert(~isempty(idxMarker) && ~isempty(idxOnset), 'Missing instruction or onset events.');
E = struct('Start',[],'Stop',[],'MarkerLatency',[], ...
    'OnsetLatency',[],'OnsetRel',[],'UniqueOnset',[],'OnsetOrigin',strings(0,1));
for k = 1:numel(idxMarker)
    ml = lat(idxMarker(k));
    ini = round(ml+P.EpochInstruction_s(1)*fs);
    fin = round(ml+P.EpochInstruction_s(2)*fs);
    if ini < 1 || fin > double(EEG.pnts), continue; end
    later = idxOnset(lat(idxOnset) > ml);
    if isempty(later), continue; end
    oi = later(1); % Exactly the pairing used in the canonical reconstruction.
    next = inf;
    following = lat(idxMarker(lat(idxMarker) > ml));
    if ~isempty(following), next = following(1); end
    E.Start(end+1,1) = ini;
    E.Stop(end+1,1) = fin;
    E.MarkerLatency(end+1,1) = ml;
    E.OnsetLatency(end+1,1) = lat(oi);
    E.OnsetRel(end+1,1) = (lat(oi)-ml)/fs;
    E.UniqueOnset(end+1,1) = lat(oi) < next && ...
        sum(lat(idxOnset) > ml & lat(idxOnset) < next) == 1;
    E.OnsetOrigin(end+1,1) = localOrigin(EEG.event(oi));
end
end

function aligned = localAlignLinearPower(power,firstSample,nOut)
assert(size(power,1) == numel(firstSample), 'Alignment trial count mismatch.');
q = firstSample(:)+(0:nOut-1);
assert(all(q(:) >= 1 & q(:) <= size(power,2)), 'Alignment outside available samples.');
lo = floor(q);
hi = min(lo+1,size(power,2));
w = q-lo;
row = (1:size(power,1))';
ilo = row+(lo-1)*size(power,1);
ihi = row+(hi-1)*size(power,1);
aligned = (1-w).*power(ilo)+w.*power(ihi);
assert(all(isfinite(aligned(:))) && all(aligned(:) >= 0), 'Invalid aligned linear power.');
end

function localTestAlignment()
power = [1:30;101:130];
a = localAlignLinearPower(power,[3;4.25],5);
assert(max(abs(a(1,:)-(3:7))) < 1e-12, 'Integer alignment self-test failed.');
assert(max(abs(a(2,:)-(104.25:108.25))) < 1e-12, 'Fractional alignment self-test failed.');
a = localAlignLinearPower(power,[1;1],30);
assert(isequal(a,power), 'Zero-shift alignment self-test failed.');
end

function [maxError,rmsError] = localCompareReference(old,rebuilt,times,tr,C,P)
assert(isequal(double(old.frex(:)),double(P.Frequencies_Hz(:))), ...
    'Archived frequency grid differs.');
assert(numel(old.times) == numel(times) && ...
    max(abs(double(old.times(:))-times(:))) < 1e-10, 'Archived time grid differs.');
assert(isequal(double(old.canonical_valid_trials(:)),tr(:)) && old.nTrials == numel(tr), ...
    'Archived trial set/order differs.');
assert(strcmp(char(old.group),char(C.Group(1))), 'Archived group differs.');
assert(isequal(double(old.baseline(:)),P.BaselineInstruction_s(:)), ...
    'Archived baseline interval differs.');
assert(double(old.srate) == P.SampleRate_Hz && double(old.nCycles) == P.Cycles, ...
    'Archived wavelet parameters differ.');
assert(isequal(double(old.computation_epoch(:)),P.EpochInstruction_s(:)), ...
    'Archived convolution epoch differs.');
assert(isequal(size(old.tf_dB),size(rebuilt)), 'Archived map size differs.');
d = double(rebuilt)-double(old.tf_dB);
assert(all(isfinite(d(:))), 'Nonfinite reference-map difference.');
maxError = max(abs(d(:)));
rmsError = sqrt(mean(d(:).^2));
end

function values = localLogical(values)
if islogical(values), return; end
if isnumeric(values)
    assert(all(ismember(values,[0 1])), 'Invalid TFValid entries.');
    values = logical(values);
else
    s = lower(strtrim(string(values)));
    assert(all(ismember(s,["0","1","true","false"])), 'Invalid TFValid entries.');
    values = ismember(s,["1","true"]);
end
end

function origin = localOrigin(ev)
origin = "not_recorded";
fields = {'onset_method','detection_method','onset_source','onset_origin'};
for k = 1:numel(fields)
    if isfield(ev,fields{k}) && ~isempty(ev.(fields{k}))
        origin = string(ev.(fields{k}));
        return;
    end
end
end

function hash = localSHA256(path)
fid = fopen(path,'rb');
assert(fid ~= -1, 'Cannot read input for checksum: %s',path);
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
bytes = fread(fid,inf,'*uint8');
md = java.security.MessageDigest.getInstance('SHA-256');
md.update(typecast(bytes(:),'int8'));
digest = typecast(md.digest(),'uint8');
hash = lower(reshape(dec2hex(digest,2).',1,[]));
end

function QC = localQCTable(rows)
QC = cell2table(rows,'VariableNames',{'Subject','Group','Block','Muscle', ...
    'NTrialsOriginal','NTrials','MinimumOnsetInstruction_s','MedianOnsetInstruction_s', ...
    'MaximumOnsetInstruction_s','OnsetInventoryMaxError_s','EpochAnchorOffsetMax_s', ...
    'MaximumFractionalSampleOffset_s','MinimumPostConvolutionMargin_s', ...
    'ReferenceMaxError_dB','ReferenceRMSError_dB','ReferenceTolerance_dB','ReferencePassed'});
end

function localWriteQC(outDir,qcRows,trialRows,fileRows)
if ~isempty(qcRows)
    QC = localQCTable(qcRows);
    writetable(QC,fullfile(outDir,'TF_SLST_map_QC.csv'));
end
if ~isempty(trialRows)
    TrialAudit = cell2table(trialRows,'VariableNames',{'Subject','Group','Block','Muscle', ...
        'ExperimentalTrial','TrialKey','OnsetFromInstruction_s','InstructionSample', ...
        'OnsetSample','EpochStartSample','OnsetIndexInEpoch','EffectiveOffsetInNominalEpoch_s', ...
        'BaselineStartRelativeOnset_s','BaselineEndRelativeOnset_s', ...
        'PostConvolutionMargin_s','OnsetOrigin'});
    writetable(TrialAudit,fullfile(outDir,'TF_SLST_trial_alignment_QC.csv'));
end
if ~isempty(fileRows)
    SourceFiles = cell2table(fileRows,'VariableNames', ...
        {'Subject','Block','Path','Bytes','Modified','SHA256'});
    writetable(SourceFiles,fullfile(outDir,'TF_SLST_source_files.csv'));
end
end

function localWriteReadme(outDir,M)
fid = fopen(fullfile(outDir,'LEEME_TF_SLST.txt'),'w');
assert(fid ~= -1, 'Cannot write run metadata.');
cleanup = onCleanup(@() fclose(fid)); %#ok<NASGU>
fprintf(fid,'TF SLST sensitivity: mode %s; status %s\n',M.Mode,M.RunStatus);
fprintf(fid,'Baseline: original -1.0 to -0.4 s relative to INSTRUCTION.\n');
fprintf(fid,'Time zero: existing SLST_onset of EACH TRIAL; save 0-3 s.\n');
fprintf(fid,'Wavelets: 20:1:200 Hz, 6 cycles, original -3 to +7 s epochs.\n');
fprintf(fid,'Alignment: linear interpolation of trial LINEAR power at event coordinates.\n');
fprintf(fid,'Aggregation: aligned linear mean, original unshifted baseline, then dB.\n');
fprintf(fid,'No new rejection, onset detection, RMS scaling or B1 normalization.\n');
fprintf(fid,'Maps: %d; TA trials %d; GM trials %d.\n',M.NMaps,M.NTrialsTA,M.NTrialsGM);
fprintf(fid,'Maximum original-map reproduction error: %.9g dB.\n',M.MaximumReferenceError_dB);
fprintf(fid,'Reference tolerance fixed before calculation: %.9g dB.\n',M.Parameters.ReferenceTolerance_dB);
fprintf(fid,'No permutation tests, ROI selection or association models performed.\n');
fprintf(fid,'A full run contains 27 subjects, 108 maps, 781 TA and 788 GM B2/B3 trials.\n');
fprintf(fid,'No onset origin is inferred from a latency near 0.9 s.\n');
fprintf(fid,'Original scientific files are read-only; checkpoints belong to this new run.\n');
end
