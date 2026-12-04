function out = de_rand_1_bin(initial, objective, generations, seed, checkpoints, settings)
%DE_RAND_1_BIN Synchronous maximization by DE/rand/1/bin.
%   OBJECTIVE evaluates one row per candidate. The initial objective values
%   are generation zero. The final generation is always saved.
%   SETTINGS may provide Config_Paper bounds, DE parameters, and RNG offset.

    if nargin < 5 || isempty(checkpoints), checkpoints = generations; end
    if nargin < 6 || isempty(settings), settings = struct(); end
    validateattributes(settings, {'struct'}, {'scalar'});
    lower = option(settings, 'x_lower', -32);
    upper = option(settings, 'x_upper', 20);
    de = option(settings, 'de', struct());
    validateattributes(de, {'struct'}, {'scalar'});
    F = option(de, 'F', 0.7);
    CR = option(de, 'CR', 0.5);
    rngOffset = option(settings, 'de_rng_offset', 100000);
    generator = option(settings, 'rng_generator', 'twister');
    validateattributes(lower, {'numeric'}, {'scalar','real','finite'});
    validateattributes(upper, {'numeric'}, {'scalar','real','finite','>',lower});
    validateattributes(F, {'numeric'}, {'scalar','real','finite','nonnegative'});
    validateattributes(CR, {'numeric'}, {'scalar','real','finite','>=',0,'<=',1});
    validateattributes(rngOffset, {'numeric'}, {'scalar','integer','nonnegative','finite','<=',2^32-1});
    validateattributes(initial, {'numeric'}, ...
        {'2d','nonempty','real','finite','>=',lower,'<=',upper});
    validateattributes(generations, {'numeric'}, {'scalar','integer','nonnegative','finite'});
    validateattributes(seed, {'numeric'}, ...
        {'scalar','integer','nonnegative','finite','<=',2^32-1-max(200000,rngOffset)});
    validateattributes(checkpoints, {'numeric'}, ...
        {'vector','integer','nonnegative','finite','<=',generations});

    [populationSize, dimension] = size(initial);
    if populationSize < 4
        error('NativeOptimizer:PopulationSize', 'DE requires four population members.');
    end
    checkpoints = unique([checkpoints(:).', generations]);
    checkpointIndex = zeros(1, generations + 1);
    checkpointIndex(checkpoints + 1) = 1:numel(checkpoints);
    callerState = rng;
    restoreCaller = onCleanup(@() rng(callerState)); %#ok<NASGU>
    rng(double(seed) + rngOffset, generator);

    started = tic;
    cpuStarted = cputime;
    population = double(initial);
    scores = evaluate_objective(objective, population);
    history = zeros(1, generations + 1);
    checkpointX = zeros(numel(checkpoints), dimension);
    checkpointScores = zeros(numel(checkpoints), 1);

    for generation = 0:generations
        if generation > 0
            trials = de_trials(population, lower, upper, F, CR);
            trialScores = evaluate_objective(objective, trials);
            accept = trialScores >= scores;
            population(accept, :) = trials(accept, :);
            scores(accept) = trialScores(accept);
        end

        [bestScore, bestIndex] = max(scores);
        bestPosition = population(bestIndex, :);
        history(generation + 1) = bestScore;
        row = checkpointIndex(generation + 1);
        if row > 0
            checkpointX(row, :) = bestPosition;
            checkpointScores(row) = bestScore;
        end
    end

    out = struct('method', 'DE', 'x', bestPosition, 'score', bestScore, ...
        'history', history, 'checkpoint_generations', checkpoints, ...
        'checkpoint_x', checkpointX, 'checkpoint_scores', checkpointScores, ...
        'nfe', populationSize*(generations + 1), ...
        'cpu_seconds', cputime - cpuStarted, 'wall_seconds', toc(started));
end

function scores = evaluate_objective(objective, candidates)
    % Objective randomization must not advance the DE search stream.
    optimizerState = rng;
    scores = objective(candidates);
    rng(optimizerState);
    validateattributes(scores, {'numeric'}, {'vector','real','finite', ...
        'numel',size(candidates, 1)});
    scores = scores(:);
end

function trials = de_trials(population, lower, upper, F, CR)
    [populationSize, dimension] = size(population);
    donors = zeros(populationSize, 3);
    % Draw donors for the full generation before crossover and repair.
    for target = 1:populationSize
        selected = randperm(populationSize - 1, 3);
        donors(target, :) = selected + (selected >= target);
    end
    mutant = population(donors(:, 1), :) + ...
        F*(population(donors(:, 2), :) - population(donors(:, 3), :));
    crossover = rand(dimension, populationSize).' < CR;
    forced = randi(dimension, populationSize, 1);
    crossover(sub2ind(size(crossover), (1:populationSize).', forced)) = true;

    trials = population;
    trials(crossover) = mutant(crossover);
    outside = trials < lower | trials > upper;
    trials(outside) = lower + (upper - lower)*rand(nnz(outside), 1);
end

function value = option(settings, name, fallback)
    value = fallback;
    if isfield(settings,name), value = settings.(name); end
end
