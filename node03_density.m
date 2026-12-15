function [densities, info] = node03_density(blocks, potentials, occupation, maxDenseGB)
%NODE03_DENSITY Exact occupations of independent Hermitian spin blocks.
% Global count mode occupies occupation.count levels across all blocks.
% Negative mode occupies energies strictly below occupation.mu.
% The fourth argument is a conservative memory budget in decimal GB (40).
% No stochastic approximation is used for the self-consistent densities.

if nargin < 4 || isempty(maxDenseGB), maxDenseGB = 40; end
cfg = struct('maxDenseGB',maxDenseGB,'densityChunkSize',64, ...
    'hermitianTolerance',1e-12,'fermiTolerance',1e-10);
maxDenseGB = cfg_value(cfg, 'maxDenseGB', 40);
chunkSize = cfg_value(cfg, 'densityChunkSize', 64);
hermitianTolerance = cfg_value(cfg, 'hermitianTolerance', 1e-12);
fermiTolerance = cfg_value(cfg, 'fermiTolerance', 1e-10);
validate_scalar(maxDenseGB, 'maxDenseGB', false, true);
validate_scalar(chunkSize, 'densityChunkSize', true, true);
validate_scalar(hermitianTolerance, 'hermitianTolerance', false, false);
validate_scalar(fermiTolerance, 'fermiTolerance', false, false);

if ~iscell(blocks) || isempty(blocks) || ~iscell(potentials) || ...
        numel(blocks) ~= numel(potentials)
    error('Node03:Density:Inputs', ...
        'blocks and potentials must be nonempty cell arrays of equal length.');
end
if ~isstruct(occupation) || ~isscalar(occupation) || ~isfield(occupation, 'mode')
    error('Node03:Density:Occupation', ...
        'occupation must be a scalar structure containing mode.');
end
if ~((ischar(occupation.mode) && isrow(occupation.mode) && ~isempty(occupation.mode)) || ...
        (isa(occupation.mode,'string') && isscalar(occupation.mode)))
    error('Node03:Density:Occupation', 'occupation.mode must be a text scalar.');
end
mode = lower(char(occupation.mode));
if ~any(strcmp(mode, {'count', 'negative'}))
    error('Node03:Density:Occupation', ...
        'occupation.mode must be ''count'' or ''negative''.');
end

numberOfBlocks = numel(blocks);
N = size(blocks{1}, 1);
if N == 0
    error('Node03:Density:Dimensions', 'Hamiltonian blocks must be nonempty.');
end
elementBytes = zeros(numberOfBlocks, 1);
inputDenseBytes = 0;
inputSparseBytes = 0;
for b = 1:numberOfBlocks
    H = blocks{b};
    if ~isnumeric(H) || ~ismatrix(H) || ~isequal(size(H), [N N])
        error('Node03:Density:Dimensions', ...
            'Each Hamiltonian block must be a numeric N-by-N matrix.');
    end
    p = potentials{b};
    if ~isnumeric(p) || ~isreal(p) || ~isvector(p) || numel(p) ~= N || ...
            any(~isfinite(p(:)))
        error('Node03:Density:Potential', ...
            'Potential %d must be a finite real vector with N elements.', b);
    end
    elementBytes(b) = 8 * (1 + ~isreal(H));
    if issparse(H)
        % Double sparse values, row indices and column pointers.
        inputSparseBytes = inputSparseBytes + ...
            (elementBytes(b) + 8) * nnz(H) + 8 * (N + 1);
    else
        inputDenseBytes = inputDenseBytes + elementBytes(b) * N^2;
    end
end

totalLevels = N * numberOfBlocks;
if strcmp(mode, 'count')
    if ~isfield(occupation, 'count')
        error('Node03:Density:Occupation', 'Count mode requires occupation.count.');
    end
    count = occupation.count;
    validate_scalar(count, 'occupation.count', true, false);
    if count > totalLevels
        error('Node03:Density:Occupation', ...
            'occupation.count must not exceed the total number of levels.');
    end
else
    mu = cfg_value(occupation, 'mu', 0);
    if ~isnumeric(mu) || ~isreal(mu) || ~isscalar(mu) || ~isfinite(mu)
        error('Node03:Density:Occupation', 'occupation.mu must be a finite real scalar.');
    end
end

% Include retained eigenvectors, six full-size work arrays for an active
% eigensolve, input blocks, and small column-summation/level workspaces.
% This is deliberately conservative and is not an OS free-memory probe.
estimatedBytes = N^2 * (sum(elementBytes) + 6 * max(elementBytes)) + ...
    inputDenseBytes + inputSparseBytes + ...
    4 * max(elementBytes) * N * min(chunkSize, N) + 64 * totalLevels;
estimatedDenseGB = estimatedBytes / 1e9;
if estimatedDenseGB > maxDenseGB
    error('Node03:Memory', ...
        ['Exact densities require an estimated %.2f GB for N=%d and %d blocks; ' ...
         'maxDenseGB is %.2f GB. Reduce lattice size or use an explicitly ' ...
         'controlled approximate solver; do not raise the budget beyond available RAM.'], ...
        estimatedDenseGB, N, numberOfBlocks, maxDenseGB);
end

% Do allocation-producing validation only after the budget check. This
% matters when callers supply already-dense matrices instead of sparse ones.
for b = 1:numberOfBlocks
    H = blocks{b};
    if any(~isfinite(nonzeros(H)))
        error('Node03:Density:Finite', 'Hamiltonian block %d is not finite.', b);
    end
    Hscale = max(1, norm(H, 1));
    if norm(H - H', 1) > hermitianTolerance * Hscale
        error('Node03:Density:Hermitian', ...
            'Hamiltonian block %d is not Hermitian within the requested tolerance.', b);
    end
end

Q = cell(numberOfBlocks, 1);
levels = zeros(N, numberOfBlocks);
reusedFromBlock = zeros(numberOfBlocks, 1);
reuseConjugated = false(numberOfBlocks, 1);
eigensolvesPerformed = 0;
diagonalIndices = 1:(N + 1):N^2;
for b = 1:numberOfBlocks
    p = double(potentials{b}(:));
    % Reuse only exact identities; the Hermitian tolerance above never
    % authorizes replacing a physically distinct spin block or potential.
    for a = 1:(b - 1)
        if ~isequal(p, double(potentials{a}(:)))
            continue
        end
        if isequal(blocks{b}, blocks{a})
            reusedFromBlock(b) = a;
            Q{b} = Q{a};
        elseif isequal(blocks{b}, conj(blocks{a}))
            reusedFromBlock(b) = a;
            reuseConjugated(b) = true;
            Q{b} = conj(Q{a});
        else
            continue
        end
        levels(:, b) = levels(:, a);
        break
    end
    if reusedFromBlock(b) ~= 0
        continue
    end
    H = full(double(blocks{b}));
    H(diagonalIndices) = H(diagonalIndices) + p.';
    % Symmetrize only within the validated numerical tolerance so MATLAB
    % consistently takes the Hermitian eigensolver path.
    H = (H + H') * 0.5;
    [Q{b}, D] = eig(H);
    d = diag(D);
    clear D
    eigensolvesPerformed = eigensolvesPerformed + 1;
    clear H
    if any(~isfinite(d)) || any(abs(imag(d)) > hermitianTolerance * max(1, max(abs(d))))
        error('Node03:Density:Eigensolver', ...
            'Block %d did not return a finite real Hermitian spectrum.', b);
    end
    levels(:, b) = real(d);
end

% Explicit level index as secondary key guarantees reproducible tie order.
levelTable = [levels(:), (1:totalLevels).'];
levelTable = sortrows(levelTable, [1 2]);
sortedLevels = levelTable(:, 1);
sortedIndices = levelTable(:, 2);
occupied = false(N, numberOfBlocks);
if strcmp(mode, 'count')
    occupied(sortedIndices(1:count)) = true;
else
    occupied = levels < mu;
    count = nnz(occupied);
end

densities = zeros(N, numberOfBlocks);
occupiedByBlock = zeros(1, numberOfBlocks);
for b = 1:numberOfBlocks
    columns = find(occupied(:, b));
    occupiedByBlock(b) = numel(columns);
    for first = 1:chunkSize:numel(columns)
        last = min(first + chunkSize - 1, numel(columns));
        vectors = Q{b}(:, columns(first:last));
        densities(:, b) = densities(:, b) + sum(abs(vectors).^2, 2);
    end
    % Release each eigenvector matrix as soon as its density is summed.
    Q{b} = [];
end

energyScale = max(1, max(abs(sortedLevels)));
degeneracyTolerance = fermiTolerance * energyScale;
partialFermiDegeneracy = false;
fermiDegeneracySize = 0;
occupiedInFermiMultiplet = 0;
if count == 0
    highestOccupied = -Inf;
    lowestUnoccupied = sortedLevels(1);
    fermiGap = Inf;
elseif count == totalLevels
    highestOccupied = sortedLevels(end);
    lowestUnoccupied = Inf;
    fermiGap = Inf;
else
    highestOccupied = sortedLevels(count);
    lowestUnoccupied = sortedLevels(count + 1);
    fermiGap = lowestUnoccupied - highestOccupied;
end
if strcmp(mode, 'count')
    if count == 0
        fermiEnergy = -Inf;
    elseif count == totalLevels
        fermiEnergy = Inf;
    else
        fermiEnergy = highestOccupied + fermiGap / 2;
        if fermiGap <= degeneracyTolerance
            multiplet = abs(levels - fermiEnergy) <= degeneracyTolerance;
            fermiDegeneracySize = nnz(multiplet);
            occupiedInFermiMultiplet = nnz(multiplet & occupied);
            partialFermiDegeneracy = occupiedInFermiMultiplet > 0 && ...
                occupiedInFermiMultiplet < fermiDegeneracySize;
        end
    end
else
    fermiEnergy = mu;
    multiplet = abs(levels - mu) <= degeneracyTolerance;
    fermiDegeneracySize = nnz(multiplet);
    occupiedInFermiMultiplet = nnz(multiplet & occupied);
    partialFermiDegeneracy = occupiedInFermiMultiplet > 0 && ...
        occupiedInFermiMultiplet < fermiDegeneracySize;
end

info = struct();
info.mode = mode;
info.siteCount = N;
info.blockCount = numberOfBlocks;
info.occupiedCount = count;
info.occupiedByBlock = occupiedByBlock;
info.fillingPerSite = count / N;
info.densitySum = sum(densities(:));
info.densitySumError = abs(info.densitySum - count);
info.energyRange = [sortedLevels(1), sortedLevels(end)];
info.eigenvalues = sortedLevels;
info.fermiEnergy = fermiEnergy;
info.highestOccupied = highestOccupied;
info.lowestUnoccupied = lowestUnoccupied;
info.fermiGap = fermiGap;
info.partialFermiDegeneracy = partialFermiDegeneracy;
info.fermiDegeneracySize = fermiDegeneracySize;
info.occupiedInFermiMultiplet = occupiedInFermiMultiplet;
info.degeneracyTolerance = degeneracyTolerance;
info.estimatedDenseGB = estimatedDenseGB;
info.memoryBudgetGB = maxDenseGB;
info.densityChunkSize = chunkSize;
info.eigensolvesPerformed = eigensolvesPerformed;
info.reusedBlocks = find(reusedFromBlock > 0).';
info.reusedFromBlock = reusedFromBlock.';
info.conjugatedReuseBlocks = find(reuseConjugated).';
end

function value = cfg_value(cfg, name, defaultValue)
if isfield(cfg, name) && ~isempty(cfg.(name))
    value = cfg.(name);
else
    value = defaultValue;
end
end

function validate_scalar(value, name, integerRequired, positiveRequired)
if ~isnumeric(value) || ~isreal(value) || ~isscalar(value) || ...
        ~isfinite(value) || value < 0 || (positiveRequired && value == 0) || ...
        (integerRequired && value ~= floor(value))
    error('Node03:Density:Config', ...
        '%s must be a finite %sreal scalar%s.', name, ...
        conditional_text(positiveRequired, 'positive ', 'nonnegative '), ...
        conditional_text(integerRequired, ' integer', ''));
end
end

function value = conditional_text(condition, yes, no)
if condition
    value = yes;
else
    value = no;
end
end
