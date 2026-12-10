function outputFile = segment_cop_recordings(outputDir)
% Interactively segment the CoP CSVs listed in the authorized cohort.
% Accepted segments and review outputs contain data; keep them outside Git.

if nargin < 1 || isempty(outputDir)
    outputDir = fullfile(slst_path('final'),'02_datos_base_posturo','segmentos');
end
outputFile = fullfile(outputDir,'segmentos_todos.mat');
assert(~isfile(outputFile), 'Choose a new output directory; the archived MAT will not be overwritten.');
if ~isfolder(outputDir), mkdir(outputDir); end

fs = 1000;
filesRoot = slst_path('files');
cohort = slst_cohort('cop_segment');
blocks = {'B1','B2','B3'};
segmentos_todos = struct();
Index = table();
for i = 1:height(cohort)
    subject = char(cohort.Subject(i));
    group = cohort.Group(i);
    if group == "anesthesia", group = "anestesia"; end
    segmentos_todos.(subject).grupo = categorical(group);
    for j = 1:numel(blocks)
        block = blocks{j};
        path = fullfile(filesRoot,subject,'Plat',[block '.csv']);
        if ~isfile(path)
            warning('Missing a CoP input; skipping that block.');
            continue
        end
        segments = review_cop_trial_segments(path,fs);
        segmentos_todos.(subject).(block) = segments;
        nManual = sum([segments.manual]);
        Index = [Index; table(string(subject),categorical(group),categorical(string(block)), ...
            numel(segments),numel(segments)-nManual,nManual,string(path), ...
            'VariableNames',{'sujeto','grupo','block','n_total','n_auto','n_manual','ruta_csv'})]; %#ok<AGROW>
    end
end
Meta.fecha = char(datetime('now','Format','yyyy-MM-dd HH:mm'));
Meta.review = 'Interactive selection of automatic candidates and manually added starts.';
Meta.fs = fs;
save(outputFile,'segmentos_todos','Index','Meta','-v7.3');
end
