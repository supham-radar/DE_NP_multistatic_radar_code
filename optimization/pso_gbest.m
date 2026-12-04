function out = pso_gbest(initial, objective, generations, seed, checkpoints, settings)
%PSO_GBEST Global-best particle swarm maximizer.
%   OBJECTIVE evaluates one row per candidate. The initial objective values
%   are generation zero. The final generation is always saved.
%   SETTINGS may provide Config_Paper bounds, PSO parameters, and RNG offset.

    if nargin < 5 || isempty(checkpoints), checkpoints = generations; end
    if nargin < 6 || isempty(settings), settings = struct(); end
    validateattributes(settings, {'struct'}, {'scalar'});
    lower = option(settings, 'x_lower', -32);
    upper = option(settings, 'x_upper', 20);
    pso = option(settings, 'pso', struct());
    validateattributes(pso, {'struct'}, {'scalar'});
    w = option(pso, 'w', 0.5);
    c1 = option(pso, 'c1', 2);
    c2 = option(pso, 'c2', 2);
    velocityFraction = option(pso, 'vmax_fraction', 0.4);
    rngOffset = option(settings, 'pso_rng_offset', 200000);
    generator = option(settings, 'rng_generator', 'twister');
    validateattributes(lower, {'numeric'}, {'scalar','real','finite'});
    validateattributes(upper, {'numeric'}, {'scalar','real','finite','>',lower});
    validateattributes(w, {'numeric'}, {'scalar','real','finite','nonnegative'});
    validateattributes(c1, {'numeric'}, {'scalar','real','finite','nonnegative'});
    validateattributes(c2, {'numeric'}, {'scalar','real','finite','nonnegative'});
    validateattributes(velocityFraction, {'numeric'}, {'scalar','real','finite','nonnegative'});
    validateattributes(rngOffset, {'numeric'}, {'scalar','integer','nonnegative','finite','<=',2^32-1});
    validateattributes(initial, {'numeric'}, ...
        {'2d','nonempty','real','finite','>=',lower,'<=',upper});
    validateattributes(generations, {'numeric'}, {'scalar','integer','nonnegative','finite'});
    validateattributes(seed, {'numeric'}, ...
        {'scalar','integer','nonnegative','finite','<=',2^32-1-max(200000,rngOffset)});
    validateattributes(checkpoints, {'numeric'}, ...
        {'vector','integer','nonnegative','finite','<=',generations});

    [populationSize, dimension] = size(initial);
    checkpoints = unique([checkpoints(:).', generations]);
    checkpointIndex = zeros(1, generations + 1);
    checkpointIndex(checkpoints + 1) = 1:numel(checkpoints);
    callerState = rng;
    restoreCaller = onCleanup(@() rng(callerState)); %#ok<NASGU>
    rng(double(seed) + rngOffset, generator);

    started = tic;
    cpuStarted = cputime;
    positions = double(initial);
    bestPositions = positions;
    bestScores = evaluate_objective(objective, positions);
    maxVelocity = velocityFraction*(upper - lower);
    velocity = -maxVelocity + 2*maxVelocity*rand(dimension, populationSize).';
    history = zeros(1, generations + 1);
    checkpointX = zeros(numel(checkpoints), dimension);
    checkpointScores = zeros(numel(checkpoints), 1);

    for generation = 0:generations
        if generation > 0
            velocity = w*velocity + ...
                c1*rand(dimension, populationSize).'.*(bestPositions - positions) + ...
                c2*rand(dimension, populationSize).'.*(bestPosition - positions);
            velocity = min(max(velocity, -maxVelocity), maxVelocity);
            proposed = positions + velocity;
            outside = proposed < lower | proposed > upper;
            positions = min(max(proposed, lower), upper);
            velocity(outside) = 0;

            scores = evaluate_objective(objective, positions);
            accept = scores >= bestScores;
            bestPositions(accept, :) = positions(accept, :);
            bestScores(accept) = scores(accept);
        end

        [bestScore, bestIndex] = max(bestScores);
        bestPosition = bestPositions(bestIndex, :);
        history(generation + 1) = bestScore;
        row = checkpointIndex(generation + 1);
        if row > 0
            checkpointX(row, :) = bestPosition;
            checkpointScores(row) = bestScore;
        end
    end

    out = struct('method', 'PSO', 'x', bestPosition, 'score', bestScore, ...
        'history', history, 'checkpoint_generations', checkpoints, ...
        'checkpoint_x', checkpointX, 'checkpoint_scores', checkpointScores, ...
        'nfe', populationSize*(generations + 1), ...
        'cpu_seconds', cputime - cpuStarted, 'wall_seconds', toc(started));
end

function scores = evaluate_objective(objective, candidates)
    % Objective randomization must not advance the PSO search stream.
    optimizerState = rng;
    scores = objective(candidates);
    rng(optimizerState);
    validateattributes(scores, {'numeric'}, {'vector','real','finite', ...
        'numel',size(candidates, 1)});
    scores = scores(:);
end

function value = option(settings, name, fallback)
    value = fallback;
    if isfield(settings,name), value = settings.(name); end
end
