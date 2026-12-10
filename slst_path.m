function p = slst_path(kind)
% Resolve the external working tree. Keep study files outside the repository.
root = getenv('SLST_WORK_ROOT');
assert(~isempty(root) && isfolder(root), ...
    'Set SLST_WORK_ROOT to an external working directory containing Files/ and final/.');
switch kind
    case 'eeg'
        p = root;
    case 'final'
        p = fullfile(root, 'final');
    case 'files'
        p = fullfile(root, 'Files');
    otherwise
        error('Unknown SLST path kind.');
end
end
