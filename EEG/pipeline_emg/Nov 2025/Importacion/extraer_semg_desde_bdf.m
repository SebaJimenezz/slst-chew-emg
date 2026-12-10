function extraer_semg_desde_bdf()
% Import BDF and preserve the study's standard and alternate EMG channel order.
% Source variant covers regular imports; reconstruction or joins of individual
% recordings are not automated here. Requires EEGLAB with BIOSIG.

basePath = slst_path('files');
channelFile = getenv('SLST_ELECTRODE_LOCATIONS');
assert(~isempty(channelFile) && isfile(channelFile), ...
    'Set SLST_ELECTRODE_LOCATIONS to the authorized EEGLAB channel lookup file.');
cohort = slst_cohort('bdf_import');
for i = 1:height(cohort)
    subject = char(cohort.Subject(i));
    inDir = fullfile(basePath,subject,'EEG');
    outDir = fullfile(basePath,subject,'EMG');
    files = dir(fullfile(inDir,'*.bdf'));
    if isempty(files), continue; end
    if ~isfolder(outDir), mkdir(outDir); end
    if cohort.AlternateChannels(i)
        indices = [65 66 67 68 70 71];
        labels = {'RF1','TA1','TA2','RF2','GM1','GM2'};
        types = {'RF','TA','TA','RF','GM','GM'};
    else
        indices = 65:70;
        labels = {'RF1','RF2','TA1','TA2','GM1','GM2'};
        types = {'RF','RF','TA','TA','GM','GM'};
    end
    for j = 1:numel(files)
        [~,stem] = fileparts(files(j).name);
        outName = [stem '_emg_raw.set'];
        assert(~isfile(fullfile(outDir,outName)), ...
            'Use an external working tree without an existing import of this BDF.');
        EEG = pop_biosig(fullfile(inDir,files(j).name));
        if max(indices)>EEG.nbchan
            warning('The selected channel indices exceed the number of available channels.');
            continue
        end
        EEG = pop_select(EEG,'channel',indices);
        EEG.data = double(EEG.data);
        EEG = pop_chanedit(EEG,'lookup',channelFile);
        assert(EEG.nbchan==numel(labels), 'Unexpected channel count after selection.');
        for ch = 1:EEG.nbchan
            EEG.chanlocs(ch).labels = labels{ch};
            EEG.chanlocs(ch).type = types{ch};
        end
        EEG = eeg_checkset(EEG);
        pop_saveset(EEG,'filename',outName,'filepath',outDir);
    end
end
