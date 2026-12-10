function T = slst_cohort(stage)
% Read an authorized stage-specific roster; never infer groups from codes.
file = getenv('SLST_COHORT_FILE');
assert(~isempty(file) && isfile(file), ...
    'Set SLST_COHORT_FILE to the authorized cohort CSV outside the repository.');
T = readtable(file, 'TextType', 'string');
required = ["Stage","Subject","Group","AlternateChannels"];
assert(all(ismember(required,string(T.Properties.VariableNames))), ...
    'The cohort CSV must contain Stage, Subject, Group and AlternateChannels.');
T.Stage = strtrim(string(T.Stage));
T.Subject = strtrim(string(T.Subject));
T = T(T.Stage == string(stage), :);
assert(height(T) > 0 && all(~ismissing(T.Subject) & strlength(T.Subject) > 0) && ...
    numel(unique(T.Subject)) == height(T), 'Missing stage or invalid/duplicate study codes.');
T.Group = lower(strip(string(T.Group)));
T.Group(ismissing(T.Group)) = "";
T.Group(T.Group == "anestesia") = "anesthesia";
flag = lower(strtrim(string(T.AlternateChannels)));
assert(all(ismember(flag,["0","1","true","false"])), ...
    'AlternateChannels must be 0/1 or true/false.');
T.AlternateChannels = ismember(flag,["1","true"]);
if ismember(string(stage),["line_noise","cop_segment"])
    assert(all(ismember(T.Group,["anesthesia","placebo"])), ...
        'A valid group is required for each entry of this stage.');
end
T = sortrows(T,'Subject');
end
