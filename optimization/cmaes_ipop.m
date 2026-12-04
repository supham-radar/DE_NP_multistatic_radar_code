function out = cmaes_ipop(initial, objective, generations, seed, settings)
%CMAES_IPOP CMA-ES with restarts of increasing population size (IPOP), maximization.
%   OUT = CMAES_IPOP(INITIAL, OBJECTIVE, GENERATIONS, SEED, SETTINGS) uses the same
%   random initial population INITIAL as DE and PSO (P rows, one candidate per
%   row) and the same budget P*(GENERATIONS+1) evaluations. The initial
%   population is evaluated first; the best member is the mean of the first run.
%   Every run starts with the population size P (doubled at each restart) and
%   the step size settings.cmaes.sigma0 (default 13); restarts begin at a
%   uniformly random mean in [x_lower, x_upper]. Samples that leave the box are
%   moved to the box, and the repaired steps are used in the update, so the
%   covariance matrix does not grow outside the box. A run stops when its step
%   size is below 1e-4 in every direction, its condition number exceeds 1e7, its
%   objective values are equal for 10 generations, or its step size exceeds 1e3.
%   Reference: N. Hansen, A. Ostermeier, "Completely derandomized self-adaptation
%   in evolution strategies", Evolutionary Computation 9(2), 2001; restarts after
%   A. Auger, N. Hansen, "A restart CMA evolution strategy with increasing
%   population size", CEC 2005.

    if nargin < 5 || isempty(settings), settings = struct(); end
    lower = option(settings, 'x_lower', -32);
    upper = option(settings, 'x_upper', 20);
    parameters = option(settings, 'cmaes', struct());
    sigma0 = option(parameters, 'sigma0', 13);
    lambdaFactor = option(parameters, 'lambda_factor', 1);
    rngOffset = option(settings, 'cmaes_rng_offset', 500000);
    generator = option(settings, 'rng_generator', 'twister');
    validateattributes(initial, {'numeric'}, ...
        {'2d','nonempty','real','finite','>=',lower,'<=',upper});
    validateattributes(generations, {'numeric'}, {'scalar','integer','nonnegative','finite'});
    validateattributes(seed, {'numeric'}, {'scalar','integer','nonnegative','finite'});

    [populationSize, dimension] = size(initial);
    callerState = rng;
    restoreCaller = onCleanup(@() rng(callerState)); %#ok<NASGU>
    rng(double(seed) + rngOffset, generator);

    started = tic;
    cpuStarted = cputime;
    limit = populationSize*(generations + 1);
    budget = eval_budget(objective, limit, populationSize);
    initialScores = budget.evaluate(double(initial));
    [~, bestIndex] = max(initialScores);
    lambda = max(4, round(lambdaFactor*populationSize));
    mean0 = double(initial(bestIndex, :)).';
    restarts = 0;
    while budget.left() > 0
        if restarts == 0
            start = mean0;
        else
            start = lower + (upper - lower)*rand(dimension, 1);
        end
        one_run(budget, dimension, start, sigma0, lambda, lower, upper);
        restarts = restarts + 1;
        lambda = 2*lambda;
    end

    history = budget.trace;
    if numel(history) < generations + 1
        history(end+1:generations+1) = history(end);
    end
    history = history(1:generations + 1);
    out = struct('method', 'CMAES', 'x', budget.x, 'score', budget.best, ...
        'history', history, 'checkpoint_generations', generations, ...
        'checkpoint_x', budget.x, 'checkpoint_scores', budget.best, ...
        'nfe', budget.count, 'restarts', restarts - 1, ...
        'cpu_seconds', cputime - cpuStarted, 'wall_seconds', toc(started));
end

function one_run(budget, n, m, sigma, lambda, lower, upper)
    mu = floor(lambda/2);
    w = log(mu + 0.5) - log(1:mu);
    w = w/sum(w);                                   % 1-by-mu weights
    mueff = 1/sum(w.^2);
    cc = (4 + mueff/n)/(n + 4 + 2*mueff/n);
    cs = (mueff + 2)/(n + mueff + 5);
    c1 = 2/((n + 1.3)^2 + mueff);
    cmu = min(1 - c1, 2*(mueff - 2 + 1/mueff)/((n + 2)^2 + mueff));
    damps = 1 + 2*max(0, sqrt((mueff - 1)/(n + 1)) - 1) + cs;
    chiN = sqrt(n)*(1 - 1/(4*n) + 1/(21*n*n));
    pc = zeros(n, 1);
    ps = zeros(n, 1);
    B = eye(n);
    D = ones(n, 1);
    C = eye(n);
    invsqrtC = eye(n);
    generation = 0;
    flat = 0;
    while budget.left() > 0
        z = randn(n, lambda);
        y = B*(repmat(D, 1, lambda).*z);
        x = min(max(repmat(m, 1, lambda) + sigma*y, lower), upper);
        f = budget.evaluate(x.');
        if ~any(isfinite(f))
            break
        end
        [~, order] = sort(f, 'descend');
        steps = (x - repmat(m, 1, lambda))/sigma;   % repaired steps
        selected = steps(:, order(1:mu));
        weighted = selected*w.';
        m = min(max(m + sigma*weighted, lower), upper);
        ps = (1 - cs)*ps + sqrt(cs*(2 - cs)*mueff)*(invsqrtC*weighted);
        generation = generation + 1;
        hsig = double(norm(ps)/sqrt(1 - (1 - cs)^(2*generation))/chiN < 1.4 + 2/(n + 1));
        pc = (1 - cc)*pc + hsig*sqrt(cc*(2 - cc)*mueff)*weighted;
        C = (1 - c1 - cmu)*C + c1*(pc*pc.' + (1 - hsig)*cc*(2 - cc)*C) ...
            + cmu*(selected.*repmat(w, n, 1))*selected.';
        sigma = sigma*exp((cs/damps)*(norm(ps)/chiN - 1));
        C = 0.5*(C + C.');
        if any(~isfinite(C(:))) || ~isfinite(sigma)
            break
        end
        [B, E] = eig(C);
        D = sqrt(max(diag(E), 1e-30));
        invsqrtC = B*diag(1./D)*B.';
        if (f(order(1)) - f(order(end))) < 1e-13
            flat = flat + 1;
        else
            flat = 0;
        end
        if sigma*max(D) < 1e-4 || max(D)/min(D) > 1e7 || flat > 10 || sigma > 1e3
            break
        end
    end
end

function value = option(settings, name, fallback)
    value = fallback;
    if isfield(settings, name) && ~isempty(settings.(name)), value = settings.(name); end
end
