function population = initial_population(n, seed, cfg)
%INITIAL_POPULATION Random initial population shared by DE and PSO.
%   X0 = INITIAL_POPULATION(N, SEED, CFG) returns a (population_factor*N)-by-N
%   matrix. A row is one candidate: the logits of the N local false-alarm
%   probabilities, drawn uniformly in [cfg.x_lower, cfg.x_upper]. The draw
%   depends only on SEED, so DE and PSO of one pair start from the same
%   population. The random stream of the caller is restored on exit.

    validateattributes(n, {'numeric'}, {'scalar','integer','positive','finite'});
    validateattributes(seed, {'numeric'}, ...
        {'scalar','integer','nonnegative','finite','<=',2^32-1});
    lower = cfg.x_lower;
    upper = cfg.x_upper;
    callerState = rng;
    restoreCaller = onCleanup(@() rng(callerState)); %#ok<NASGU>
    rng(double(seed), 'twister');
    population = lower + (upper - lower)*rand(cfg.population_factor*n, n);
end
