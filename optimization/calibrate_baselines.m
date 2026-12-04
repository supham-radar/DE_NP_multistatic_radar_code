function reference = calibrate_baselines(L, F, R0, R1, alpha0, options)
%CALIBRATE_BASELINES Recompute common energy-threshold counting and NP controls.
%   Calibrate one threshold for every K = 1,...,N, verify the fixed counting
%   rules, and select the largest checked PD among the feasible rules.
%   For NP, screen a scalar threshold grid, refine promising peaks, and
%   independently check the fitted NP rule at each finalist.
%
%   L is the struct returned by local_detection. F is the prepared search
%   integrator from fusion. Matrix and decision-word order are the
%   same as in the objective evaluator. No stored experiment result is used.
%
%   options.case_name is printed during calibration. options.smoke reduces
%   grids and integration budgets. options.count_only skips the NP control.
%   options.check_options overrides settings passed to paper_postcheck.
%   options.alpha_work specifies the numerical fitting probability.

    if nargin < 6
        options = struct();
    end
    n = size(R0, 1);
    validateattributes(alpha0, {'double'}, {'scalar', 'real', '>', 0, '<', 1});
    if ~isequal(size(R0), [n, n]) || ~isequal(size(R1), [n, n]) || n < 2 ...
            || numel(F.counts) ~= 2 ^ n
        error('calibrate_baselines:InconsistentSize', 'Inconsistent scenario dimensions.');
    end
    group = F.structure;
    caseName = option(options, 'case_name', '');
    smoke = option(options, 'smoke', false);
    countOnly = option(options, 'count_only', false);
    work = option(options, 'alpha_work', 0.999 * alpha0);
    validateattributes(work, {'double'}, {'scalar', 'real', '>', 0, '<=', alpha0});
    checkOptions = option(options, 'check_options', struct());
    checkOptions.group = group;
    checkOptions.alpha_work = work;
    denseBudget = 3072;
    checkBudget = 16000;
    numGeometric = 180;
    numLinear = 170;
    maxPeaks = 6;
    if smoke
        checkOptions.fit_budget = option(checkOptions, 'fit_budget', 256);
        checkOptions.shift_count = option(checkOptions, 'shift_count', 4);
        denseBudget = 512;
        checkBudget = 1024;
        numGeometric = 32;
        numLinear = 32;
        maxPeaks = 2;
    end
    checkOptions.check_budget = option(checkOptions, 'check_budget', checkBudget);
    independent = max(max(abs(R0 - eye(n)))) < 1e-14;
    g1 = strcmpi(group, 'G1');

    cpuStart = cputime;
    wallStart = tic;
    countingCells = cell(1, n);
    for K = 1:n
        delta = double(F.counts(:) >= K);
        plan = paper_rule_prefixes(delta, n);
        upper = bisect_tail(@(lam) count_fa(lam, K, delta, []), work, 0, 5);
        fitLevel = work;
        for trial = 1:4
            if (~g1 && ~independent) || trial > 1
                upper = bisect_tail(@(lam) count_fa(lam, K, delta, plan), ...
                    fitLevel, 0.75 * upper, 1.35 * upper);
            end
            if g1
                result = verify_g1(upper, delta);
            else
                [p, q] = L.adaptive(repmat(upper, 1, n));
                result = paper_postcheck(p, q, R0, R1, alpha0, checkOptions, delta);
            end
            if result.valid || trial == 4
                break
            end
            excess = result.pfa_guard - alpha0;
            nextLevel = fitLevel - 1.25 * excess - 0.0005 * alpha0;
            if nextLevel <= 0
                break
            end
            fitLevel = nextLevel;
        end
        result.K = K;
        result.lambda_common = upper;
        result.alpha_work = fitLevel;
        result.recalibrations = trial - 1;
        countingCells{K} = result;
        fprintf('%s common threshold + K/N, K=%d, lambda=%.7g, PD=%.8g, valid=%d\n', ...
            caseName, K, upper, result.pd, result.valid);
    end
    counting = [countingCells{:}];
    feasible = sort_verified(counting);
    if isempty(feasible)
        error('calibrate_baselines:NoFeasibleCounting', ...
            'No common-threshold counting rule passed the check for %s.', caseName);
    end
    reference.counting = counting(feasible(1));
    reference.counting.cpu_seconds = cputime - cpuStart;
    reference.counting.wall_seconds = toc(wallStart);
    reference.counting_candidates = counting;

    reference.common_np = [];
    reference.common_np_candidates = [];
    reference.scalar_screen_interval = [];
    if countOnly
        return
    end

    cpuStart = cputime;
    wallStart = tic;
    bestKn = reference.counting.lambda_common;
    [low, high] = scalar_domain(L, n, alpha0, reference.counting.pd);
    grid = unique([exp(linspace(log(low), log(high), numGeometric)), ...
        linspace(low, min(high, 55), numLinear), [counting.lambda_common]]);
    scores = screen(grid);
    selected = select_peaks(grid, scores, maxPeaks);
    candidates = [counting(feasible(1:min(numel(feasible), 3))).lambda_common];
    for idx = selected
        lo = grid(max(1, idx - 2));
        hi = grid(min(numel(grid), idx + 2));
        refined = fminbnd(@(lambda) -screen(lambda), lo, hi, ...
            optimset('TolX', 8e-6, 'Display', 'off', 'MaxFunEvals', 80));
        candidates = [candidates, grid(idx), refined]; %#ok<AGROW>
    end
    if ~g1
        candidates = [candidates, bestKn * [0.8, 0.9, 0.97, 1.03, 1.1, 1.25, 1.5]];
    end
    candidates = unique(candidates, 'stable');
    trials = verify_np(candidates);
    feasible = sort_verified(trials);
    if ~g1 && ~isempty(feasible)
        best = trials(feasible(1)).lambda_common;
        refine = best * [0.955, 0.985, 0.994, 1.006, 1.015, 1.045];
        trials = [trials, verify_np(setdiff(refine, candidates, 'stable'))];
        feasible = sort_verified(trials);
    end
    if isempty(feasible)
        error('calibrate_baselines:NoFeasibleNP', ...
            'No candidate common threshold with NP passed the check for %s.', caseName);
    end
    reference.common_np = trials(feasible(1));
    reference.common_np.cpu_seconds = cputime - cpuStart;
    reference.common_np.wall_seconds = toc(wallStart);
    reference.common_np_candidates = trials;
    reference.scalar_screen_interval = [low, high];

    function value = count_fa(lambda, K0, delta0, plan0)
        [p0, ~] = L.gauss(repmat(lambda, 1, n));
        if independent
            % The user's Poisson-binomial implementation is exact when R0=I.
            value = prob_k_or_more(p0, K0);
        elseif ~isempty(plan0) && ~g1
            value = paper_fixed_probability(p0, R0, plan0, denseBudget, 2113, ...
                option(checkOptions, 'shift_count', 8));
        else
            value = fusion('mass', F, p0, 0) * delta0;
        end
    end

    function values = screen(lambdas)
        values = zeros(1, numel(lambdas));
        for first = 1:8:numel(lambdas)
            indexes = first:min(first + 7, numel(lambdas));
            thresholds = repmat(reshape(lambdas(indexes), [], 1), 1, n);
            [p0, q0] = L.gauss(thresholds);
            values(indexes) = fusion('score', F, p0, q0, work);
        end
    end

    function checked = verify_np(lambdas)
        allRows = cell(1, numel(lambdas));
        for j = 1:numel(lambdas)
            thresholds = repmat(lambdas(j), 1, n);
            if g1
                [p0, q0] = L.gauss(thresholds);
                [m0, m1] = fusion('pair', F, p0, q0);
                [~, rule] = fusion('np', m0, m1, work);
                candidate = verify_g1(lambdas(j), rule(:));
            else
                [p0, q0] = L.adaptive(thresholds);
                candidate = paper_postcheck(p0, q0, R0, R1, alpha0, checkOptions);
            end
            candidate.lambda_common = lambdas(j);
            allRows{j} = candidate;
            fprintf('%s common threshold + NP, lambda=%.7g, PD=%.8g, valid=%d\n', ...
                caseName, lambdas(j), candidate.pd, candidate.valid);
        end
        checked = [allRows{:}];
    end

    function result = verify_g1(lambda, rule)
        % Match the G1 reference protocol. Compare 256-node Gauss–Hermite
        % with composite Gauss–Legendre, at the same checked local marginals.
        thresholds = repmat(lambda, 1, n);
        [pFit, ~] = L.gauss(thresholds);
        [p, q] = L.adaptive(thresholds);
        h0 = fusion('gh', p, R0, 256);
        h1 = fusion('gh', q, R1, 256);
        pfa = (h0 * rule) / sum(h0);
        pd = (h1 * rule) / sum(h1);
        h0 = fusion('gh', pFit, R0, 256);
        pfaFit = (h0 * rule) / sum(h0);
        pfaIndependent = conditional_weighted_mass(p, R0(1, 2), rule);
        pdIndependent = conditional_weighted_mass(q, R1(1, 2), rule);
        guard = max(pfa, pfaIndependent) + abs(pfa - pfaIndependent) + abs(pfa - pfaFit);
        result = struct('pfa', pfa, 'pd', pd, 'pfa_guard', guard, ...
            'pfa_error', guard - pfa, 'pd_error', abs(pd - pdIndependent), ...
            'pfa_replicates', [pfa, pfaIndependent], 'pd_replicates', [pd, pdIndependent], ...
            'valid', guard <= alpha0, 'pfa_local', p(:), 'pd_local', q(:), 'delta', rule);
    end
end

function probability = conditional_weighted_mass(p, rho, rule)
% Composite order-16 Gauss–Legendre on standard normal intervals of width 0.2.
    persistent z w
    if isempty(z)
        order = 16;
        i = 1:order-1;
        offdiag = i ./ sqrt(4 * i.^2 - 1);
        [vectors, values] = eig(diag(offdiag, 1) + diag(offdiag, -1));
        [nodes, sequence] = sort(diag(values));
        wLegendre = 2 * vectors(1, sequence).^2;
        z = reshape(((-10:0.2:9.8).' + (nodes.' + 1) * 0.1).', [], 1);
        w = repmat(0.1 * wLegendre(:), 100, 1) .* exp(-z.^2 / 2) / sqrt(2*pi);
        w = w / sum(w);
    end
    cuts = sqrt(2) * erfcinv(2 * p);
    x = (sqrt(rho) * z - cuts) / sqrt(1 - rho);
    bit0 = 0.5 * erfc(x / sqrt(2));
    bit1 = 0.5 * erfc(-x / sqrt(2));
    word = ones(numel(z), 1);
    for station = numel(p):-1:1
        word = [word .* bit0(:, station), word .* bit1(:, station)];
    end
    probability = (w.' * (word * rule)) / (w.' * sum(word, 2));
end

function threshold = bisect_tail(probability, target, left, right)
% Bracket and retain the feasible side of the bisection. The user supplied
% independent K/N calibration follows the same threshold bracket pattern.
    for i = 1:70
        if probability(right) <= target
            break
        end
        right = 2 * right;
    end
    if i == 70 && probability(right) > target
        error('calibrate_baselines:ThresholdBracket', 'Could not bracket common threshold.');
    end
    while left > 0 && probability(left) < target
        left = left / 2;
    end
    for i = 1:48
        mid = 0.5 * (left + right);
        if probability(mid) > target
            left = mid;
        else
            right = mid;
        end
        if right - left <= 2e-7 * max(1, right)
            break
        end
    end
    threshold = right;
end

function [low, high] = scalar_domain(local, n, alpha0, incumbent)
% Bound the outer tails with the union bound and the dominant codeword's
% share of the NP false-alarm budget. Marginal probabilities are numerical.
    low = 0.5;
    high = 60;
    for i = 1:20
        [p, q] = local.gauss(repmat(low, 1, n));
        absentMiss = sum(1 - p);
        if absentMiss < 1 && sum(1 - q) + alpha0 / (1 - absentMiss) < incumbent
            break
        end
        low = low / 2;
    end
    for i = 1:20
        [p, q] = local.gauss(repmat(high, 1, n));
        absentHit = sum(p);
        if absentHit < 1 && sum(q) + alpha0 / (1 - absentHit) < incumbent
            break
        end
        high = high * 2;
    end
end

function indexes = select_peaks(grid, scores, maxPeaks)
    extrema = find(scores(2:end - 1) >= scores(1:end - 2) & ...
        scores(2:end - 1) >= scores(3:end)) + 1;
    [~, best] = max(scores);
    eligible = unique([extrema, best]);
    [~, order] = sort(scores(eligible), 'descend');
    indexes = [];
    for idx = eligible(order)
        if all(abs(grid(idx) - grid(indexes)) >= max(0.4, 0.02 * grid(idx)))
            indexes(end + 1) = idx; %#ok<AGROW>
            if numel(indexes) == maxPeaks
                break
            end
        end
    end
end

function indexes = sort_verified(rows)
    flags = [rows.valid] & isfinite([rows.pd]) & isfinite([rows.pfa_guard]);
    indexes = find(flags);
    [~, order] = sort([rows(indexes).pd], 'descend');
    indexes = indexes(order);
end

function value = option(options, name, defaultValue)
    if isfield(options, name) && ~isempty(options.(name))
        value = options.(name);
    else
        value = defaultValue;
    end
end

function P = prob_k_or_more(p, K)
% Poisson-binomial DP: P(sum Bernoulli(p_i) >= K)
d = numel(p);

% dp(j+1) = P(sum = j)
dp = zeros(1, d+1);
dp(1) = 1;

for i = 1:d
    pi = max(0, min(1, p(i)));
    for j = i:-1:1
        dp(j+1) = dp(j+1)*(1-pi) + dp(j)*pi;
    end
    dp(1) = dp(1)*(1-pi);
end

P = sum(dp(K+1:end));
end