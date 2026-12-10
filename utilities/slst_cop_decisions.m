function T = slst_cop_decisions()
% Read approved CoP inclusion decisions from private metadata, not source code.
file = getenv('SLST_COP_DECISIONS_FILE');
assert(~isempty(file) && isfile(file), ...
    'Set SLST_COP_DECISIONS_FILE to the authorized CoP decisions CSV.');
T = readtable(file,'TextType','string');
keys = {'Subject','Block','ExperimentalTrial'};
required = [keys,{'CoPIncluded','MappingMethod','MappingConfidence','ExclusionReason'}];
assert(all(ismember(required,T.Properties.VariableNames)), ...
    'The CoP CSV must contain the columns listed in the README.');
T.Subject = strip(string(T.Subject));
T.Block = strip(string(T.Block));
assert(height(T) > 0 && all(~ismissing(T.Subject) & strlength(T.Subject) > 0) && ...
    all(ismember(T.Block,["B1","B2","B3"])), 'Invalid CoP decision identifiers.');
trial = str2double(string(T.ExperimentalTrial));
assert(all(isfinite(trial) & trial >= 1 & trial == floor(trial)), ...
    'ExperimentalTrial must contain positive integers.');
T.ExperimentalTrial = trial;
assert(height(unique(T(:,keys),'rows')) == height(T), 'Duplicate CoP decision keys.');
flag = lower(strip(string(T.CoPIncluded)));
assert(all(ismember(flag,["0","1","true","false"])), 'CoPIncluded must be 0/1 or true/false.');
T.CoPIncluded = ismember(flag,["1","true"]);
T.MappingMethod = strip(string(T.MappingMethod));
T.MappingConfidence = strip(string(T.MappingConfidence));
T.ExclusionReason = strip(string(T.ExclusionReason));
assert(all(~ismissing(T.MappingMethod) & strlength(T.MappingMethod) > 0 & ...
    ~ismissing(T.MappingConfidence) & strlength(T.MappingConfidence) > 0), ...
    'Each row must provide a mapping method and confidence.');
assert(all(~ismissing(T.ExclusionReason(~T.CoPIncluded)) & ...
    strlength(T.ExclusionReason(~T.CoPIncluded)) > 0), ...
    'Each excluded trial must have a reason.');
end
