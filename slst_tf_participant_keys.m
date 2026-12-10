function keys = slst_tf_participant_keys(tfData, blocks)
% Return participant records in the stored order, independent of key names.
assert(isstruct(tfData) && isscalar(tfData), 'Expected a scalar TF structure.');
keys = fieldnames(tfData);
keep = false(size(keys));
for k = 1:numel(keys)
    record = tfData.(keys{k});
    keep(k) = isstruct(record) && isscalar(record) && any(isfield(record, blocks));
end
keys = keys(keep);
end
