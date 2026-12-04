function out = pbpo_line_search(start, objective, limit, block, settings)
%PBPO_LINE_SEARCH Person-by-person optimization (line search per station), maximization.
%   OUT = PBPO_LINE_SEARCH(START, OBJECTIVE, LIMIT, BLOCK, SETTINGS) starts from the
%   row vector START (here the logits of the CT+NP design) and optimizes the
%   stations one after another. For station k, the objective is evaluated at
%   settings.pbpo.points equally spaced values of x(k) in [x(k)-w, x(k)+w]
%   (default 33 points, w = 8, clipped to the search box) with the other stations
%   fixed, and x(k) moves to the best value if the objective improves. When a
%   full sweep over the stations brings no improvement, w is halved. The search
%   stops when fewer than 'points' evaluations are left or w < min_window (1e-3).
%   LIMIT is the total number of evaluations (the same as for the other solvers)
%   and BLOCK the population size of the other solvers (for the history only).
%   The search is deterministic.
%   Reference: a coordinate (person-by-person) search for the local thresholds of
%   distributed detection, as in Tenney and Sandell, IEEE Trans. AES 17, 1981.

    if nargin < 5 || isempty(settings), settings = struct(); end
    lower = option(settings, 'x_lower', -32);
    upper = option(settings, 'x_upper', 20);
    parameters = option(settings, 'pbpo', struct());
    window = option(parameters, 'window', 8);
    points = option(parameters, 'points', 33);
    minWindow = option(parameters, 'min_window', 1e-3);
    validateattributes(start, {'numeric'}, {'vector','real','finite','>=',lower,'<=',upper});

    started = tic;
    cpuStarted = cputime;
    x = double(start(:).');
    n = numel(x);
    budget = eval_budget(objective, limit, block);
    fx = budget.evaluate(x);
    offsets = linspace(-1, 1, points).';
    w = window;
    sweeps = 0;
    while budget.left() >= points && w > minWindow
        improved = false;
        for k = 1:n
            candidates = repmat(x, points, 1);
            candidates(:, k) = min(max(x(k) + w*offsets, lower), upper);
            f = budget.evaluate(candidates);
            [best, j] = max(f);
            if best > fx
                x = candidates(j, :);
                fx = best;
                improved = true;
            end
            if budget.left() < points
                break
            end
        end
        sweeps = sweeps + 1;
        if ~improved
            w = w/2;
        end
    end

    history = budget.trace;
    generations = floor(limit/block) - 1;
    if isempty(history)
        history = fx;
    end
    if numel(history) < generations + 1
        history(end+1:generations+1) = history(end);
    end
    history = history(1:generations + 1);
    out = struct('method', 'PBPO', 'x', budget.x, 'score', budget.best, ...
        'history', history, 'checkpoint_generations', generations, ...
        'checkpoint_x', budget.x, 'checkpoint_scores', budget.best, ...
        'nfe', budget.count, 'sweeps', sweeps, 'final_window', w, ...
        'cpu_seconds', cputime - cpuStarted, 'wall_seconds', toc(started));
end

function value = option(settings, name, fallback)
    value = fallback;
    if isfield(settings, name) && ~isempty(settings.(name)), value = settings.(name); end
end
