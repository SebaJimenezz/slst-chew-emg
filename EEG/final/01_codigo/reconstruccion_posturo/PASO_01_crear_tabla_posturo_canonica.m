% Entrada para generar la tabla canónica por ensayo.
% Study inputs and generated outputs are not distributed with this code.

clear; clc;

scriptPath = mfilename('fullpath');
if isempty(scriptPath)
    error('Ejecute este archivo guardado directamente desde MATLAB.');
end

codeDir = fileparts(scriptPath);
helperFile = fullfile(codeDir, 'recompute_posturo_metrics_canonical.m');

if ~isfile(helperFile)
    error(['Falta la función auxiliar:\n%s\n\n' ...
        'Verifique que los dos archivos del Paso 01 estén en la misma carpeta.'], ...
        helperFile);
end

addpath(codeDir);

fprintf('\n=== PASO 01: TRIALS CANONICOS DE POSTUROGRAFIA ===\n');
[PosturoTrials, ReproductionCheck] = ...
    recompute_posturo_metrics_canonical();

fprintf('\n=== CONTROL PRINCIPAL ===\n');
fprintf('Trials creados: %d (esperado: 1209)\n', height(PosturoTrials));
fprintf('Sujetos: %d (esperado: 27)\n', ...
    numel(unique(PosturoTrials.Subject)));

subjectBlocks = unique(PosturoTrials(:, {'Subject','Block'}), 'rows');
fprintf('Combinaciones sujeto x bloque: %d (esperado: 81)\n', ...
    height(subjectBlocks));

blockNames = unique(string(PosturoTrials.Block), 'stable');
nTrialsByBlock = zeros(numel(blockNames), 1);
for ib = 1:numel(blockNames)
    nTrialsByBlock(ib) = sum(string(PosturoTrials.Block) == blockNames(ib));
end
summaryByBlock = table(blockNames, nTrialsByBlock, ...
    'VariableNames', {'Block','NTrials'});
disp(summaryByBlock);

disp('Comprobación frente a las métricas originales:');
disp(ReproductionCheck);

fprintf('\nPASO 01 COMPLETADO.\n');
fprintf(['Llave de unión futura: ' ...
    'Subject + Block + ExperimentalTrial.\n']);
fprintf(['Convención Bertec: COPx = ML (+ izquierda); ' ...
    'COPy = AP (+ adelante).\n']);
