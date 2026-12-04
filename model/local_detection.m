function local = local_detection(nu, scnr, cnr, options)
%LOCAL_DETECTION One-pulse Swerling-I detector for the paper.
%   local = local_detection(nu, scnr, cnr, options)
%   nu and scnr have one entry per station. Ratios use linear units.
%   options.logitBounds   search interval, default [-32 20]
%   options.gridSize      points in the ROC table, default 4097
%   options.quadratureOrder  generalized Gauss-Laguerre nodes, default 200
%
% A row represents all stations for one candidate. The returned functions:
%   [p,q] = local.search(X)   H0 logistic tail and H1 PCHIP ROC at logits X
%   lambda = local.invert(X)  solve the local H0 tail equation at each logit
%   X = local.logit(p)        convert local H0 tails to search coordinates
%   [p,q] = local.gauss(lambda)     direct Gauss-Laguerre tails
%   [p,q] = local.adaptive(lambda)  independent direct adaptive tails
%
% The search tables and direct Gauss-Laguerre calculations use the
% supplied m_kcdf_shnidman detector with an explicit quadrature order.
% Its Shnidman and generalized Gauss-Laguerre routines are local functions
% in this file, following the adaptive-quadrature implementation.

    if nargin < 4 || isempty(options)
        options = struct();
    end
    validateattributes(nu, {'numeric'}, {'vector', 'nonempty', 'real', ...
        'finite', 'positive'}, mfilename, 'nu');
    validateattributes(scnr, {'numeric'}, {'vector', 'numel', numel(nu), ...
        'real', 'finite', 'nonnegative'}, mfilename, 'scnr');
    validateattributes(cnr, {'numeric'}, {'scalar', 'real', 'finite', ...
        'nonnegative'}, mfilename, 'cnr');
    bounds = field_or(options, 'logitBounds', [-32, 20]);
    gridSize = field_or(options, 'gridSize', 4097);
    quadratureOrder = field_or(options, 'quadratureOrder', 200);
    validateattributes(bounds, {'numeric'}, {'vector', 'numel', 2, ...
        'real', 'finite', 'increasing'}, mfilename, 'options.logitBounds');
    validateattributes(gridSize, {'numeric'}, {'scalar', 'real', ...
        'integer', '>=', 3}, mfilename, 'options.gridSize');
    validateattributes(quadratureOrder, {'numeric'}, {'scalar', 'real', ...
        'integer', 'positive'}, mfilename, 'options.quadratureOrder');
    if logistic(bounds(1)) == 0 || logistic(bounds(2)) == 1
        error('local_detection:LogitBounds', ...
            'Logit bounds must map to strictly interior probabilities.');
    end

    nu = double(nu(:).');
    scnr = double(scnr(:).');
    n = numel(nu);
    [uniqueShape, ~, shapeIndex] = unique(nu);
    maxScale = ones(size(uniqueShape));
    grid = linspace(bounds(1), bounds(2), gridSize).';
    pGrid = logistic(grid);
    lambdaGrid = cell(size(uniqueShape));
    % The threshold tables depend on the shape parameters, the CNR and the grid
    % but not on the SCNR. A struct local.tables returned by an earlier call can be
    % passed as options.tables to skip the inversion when only the SCNR changes.
    tableKey = [bounds(:).', gridSize, quadratureOrder, cnr];
    cached = field_or(options, 'tables', []);
    useCache = ~isempty(cached) && isequal(cached.key, tableKey);
    for j = 1:numel(uniqueShape)
        shape = uniqueShape(j);
        hit = [];
        if useCache
            hit = find(cached.shape == shape, 1);
        end
        if ~isempty(hit)
            maxScale(j) = cached.maxScale(hit);
            lambdaGrid{j} = cached.lambdaGrid{hit};
            continue
        end
        if cnr > 0
            nodes = k_texture_quadrature(quadratureOrder, shape);
            maxScale(j) = (1 + cnr*nodes(end)/shape)/(1 + cnr);
        end
        lambdaGrid{j} = invert_tail( ...
            pGrid, shape, cnr, quadratureOrder, maxScale(j));
    end
    roc = cell(1, n);
    for i = 1:n
        [~, tail] = m_kcdf_shnidman( ...
            'Sw1', lambdaGrid{shapeIndex(i)}, 1, nu(i), scnr(i), cnr, quadratureOrder);
        roc{i} = pchip(grid, tail);
    end

    local.tables = struct('key', tableKey, 'shape', uniqueShape, ...
        'lambdaGrid', {lambdaGrid}, 'maxScale', maxScale);
    local.search = @evaluate_search;
    local.invert = @invert_logits;
    local.logit = @to_logit;
    local.gauss = @evaluate_gauss;
    local.adaptive = @evaluate_adaptive;

    function [p, q] = evaluate_search(x)
        x = checked_logits(x);
        p = logistic(x);
        q = zeros(size(p));
        for station = 1:n
            values = ppval(roc{station}, x(:, station));
            q(:, station) = min(max(values(:), 0), 1);
        end
    end

    function lambda = invert_logits(x)
        p = logistic(checked_logits(x));
        lambda = zeros(size(p));
        for station = 1:n
            lambda(:, station) = invert_tail(p(:, station), nu(station), ...
                cnr, quadratureOrder, maxScale(shapeIndex(station)));
        end
    end

    function x = to_logit(p)
        p = candidate_rows(p, n);
        validateattributes(p, {'numeric'}, {'real', 'finite', '>=', 0, '<=', 1});
        p = min(max(p, logistic(bounds(1))), logistic(bounds(2)));
        x = min(max(log(p) - log1p(-p), bounds(1)), bounds(2));
    end

    function [p, q] = evaluate_gauss(lambda)
        lambda = candidate_rows(lambda, n);
        p = zeros(size(lambda));
        q = zeros(size(lambda));
        for station = 1:n
            [~, p(:, station)] = m_kcdf_shnidman('Sw1', lambda(:, station), ...
                1, nu(station), 0, cnr, quadratureOrder);
            [~, q(:, station)] = m_kcdf_shnidman('Sw1', lambda(:, station), ...
                1, nu(station), scnr(station), cnr, quadratureOrder);
        end
    end

    function [p, q] = evaluate_adaptive(lambda)
        lambda = candidate_rows(lambda, n);
        validateattributes(lambda, {'numeric'}, {'real', 'nonnan', 'nonnegative'});
        p = zeros(size(lambda));
        q = zeros(size(lambda));
        for station = 1:n
            for candidate = 1:size(lambda, 1)
                y = lambda(candidate, station);
                p(candidate, station) = adaptive_tail(y, nu(station), 0, cnr);
                q(candidate, station) = adaptive_tail( ...
                    y, nu(station), scnr(station), cnr);
            end
        end
    end

    function x = checked_logits(x)
        x = candidate_rows(x, n);
        validateattributes(x, {'numeric'}, {'real', 'finite', ...
            '>=', bounds(1), '<=', bounds(2)}, mfilename, 'X');
    end
end

function y = invert_tail(p, shape, cnr, order, maxScale)
    % At the largest conditional scale, exp(-hi/maxScale) equals p.
    % The mixture tail is at most this exponential, giving a bracket.
    lo = zeros(size(p));
    hi = -maxScale*log(p);
    useCdf = p > 0.5;
    cdfTarget = 1 - p;
    for iteration = 1:56
        mid = (lo + hi)/2;
        [cdf, tail] = m_kcdf_shnidman('Sw1', mid, 1, shape, 0, cnr, order);
        belowRoot = tail > p;
        belowRoot(useCdf) = cdf(useCdf) < cdfTarget(useCdf);
        lo(belowRoot) = mid(belowRoot);
        hi(~belowRoot) = mid(~belowRoot);
    end
    y = (lo + hi)/2;
end

function p = adaptive_tail(lambda, shape, signal, cnr)
    if lambda == 0
        p = 1;
        return;
    end
    if isinf(lambda)
        p = 0;
        return;
    end
    if cnr == 0
        p = exp(-lambda/(1 + signal));
        return;
    end
    if shape < 1
        % Integrating over z=t^nu removes the singular Gamma weight at 0.
        integrand = @(z) transformed_integrand(z.^(1/shape), lambda, shape, signal, cnr);
        split = 1;
    else
        integrand = @(t) gamma_integrand(t, lambda, shape, signal, cnr);
        split = shape;
    end
    p = integral(integrand, 0, split, 'AbsTol', 1e-18, 'RelTol', 3e-11) ...
        + integral(integrand, split, Inf, 'AbsTol', 1e-18, 'RelTol', 3e-11);
    p = min(max(p, 0), 1);
end

function value = transformed_integrand(texture, lambda, shape, signal, cnr)
    scale = (1 + cnr*texture/shape)/(1 + cnr) + signal;
    value = exp(-texture - gammaln(shape + 1) - lambda./scale);
end

function value = gamma_integrand(texture, lambda, shape, signal, cnr)
    scale = (1 + cnr*texture/shape)/(1 + cnr) + signal;
    logDensity = (shape - 1)*log(max(texture, realmin)) - texture - gammaln(shape);
    value = exp(logDensity - lambda./scale);
end

function p = logistic(x)
    p = 1./(1 + exp(-x));
end

function x = candidate_rows(x, n)
    if isvector(x) && numel(x) == n
        x = reshape(x, 1, n);
    end
    if ~ismatrix(x) || size(x, 2) ~= n
        error('local_detection:Shape', ...
            'Use one row per candidate and one column per station.');
    end
end

function value = field_or(options, name, fallback)
    if isfield(options, name)
        value = options.(name);
    else
        value = fallback;
    end
end

function [q, tail] = m_kcdf_shnidman(target, y, N, nu, SIR, CNR, order)
%M_KCDF_SHNIDMAN Local CDF with K clutter and thermal noise.
% q = m_kcdf_shnidman(target,y,N,nu,SIR,CNR) preserves the supplied
% six-input interface and its 100/40/10-node quadrature policy.
% [q,tail] = m_kcdf_shnidman(...,order) overrides the number of nodes.
% y is the normalized energy threshold. SIR is SCNR (linear), and
% CNR is also linear. Set SIR=0 for the null hypothesis.
% tail returns the upper-tail probability directly to preserve rare events.

    validateattributes(y, {'numeric'}, {'real', 'nonnan'}, mfilename, 'y');
    validateattributes(N, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'integer', 'positive'}, mfilename, 'N');
    validateattributes(nu, {'numeric'}, ...
        {'scalar', 'real', 'positive'}, mfilename, 'nu');
    validateattributes(SIR, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'nonnegative'}, mfilename, 'SIR');
    validateattributes(CNR, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'nonnegative'}, mfilename, 'CNR');

    switch target
        case {'Swerling0','SW0','Sw0','sw0',0,'Swerling5','SW5','Sw5','sw5',5}
            k = Inf;
        case {'Swerling1','SW1','Sw1','sw1',1}
            k = 1;
        case {'Swerling2','SW2','Sw2','sw2',2}
            k = N;
        case {'Swerling3','SW3','Sw3','sw3',3}
            k = 2;
        case {'Swerling4','SW4','Sw4','sw4',4}
            k = 2*N;
        otherwise
            error('m_kcdf_shnidman:Target', 'Unsupported Swerling model.');
    end

    if nargin < 7 || isempty(order)
        if nu < 1
            order = 100;
        elseif nu < 2
            order = 40;
        else
            order = 10;
        end
    end
    validateattributes(order, {'numeric'}, ...
        {'scalar', 'real', 'finite', 'integer', 'positive'}, mfilename, 'order');

    y = max(0, double(y));
    SNR = SIR*(1 + CNR);
    [tail, q] = intpd_sg(order, y, N, k, SNR, CNR, nu);
end

function [tail, cdf] = intpd_sg(order, threshold, Np, k, SNR, CNR, nu)
%INTPD_SG Conditional detector probabilities averaged over Gamma texture.
% The signature and Swerling branches follow the original Shnidman-based
% MATLAB detector. SNR is relative to thermal noise. The one-pulse
% Swerling-I case used in the paper has an exact exponential tail
% conditional on the texture.

    if nu > 1e30
        SNR = SNR/(1 + CNR);
        CNR = 0;
    end
    if CNR == 0
        denominator = 1;
        weights = 1;
    else
        [nodes, weights] = k_texture_quadrature(order, nu);
        denominator = 1 + nodes*CNR/nu;
    end

    if Np == 1 && (SNR == 0 || k == 1)
        conditionalScale = (denominator + SNR)/(1 + CNR);
        argument = -threshold(:)./conditionalScale.';
        tail = exp(argument)*weights;
        cdf = 1 - tail;
        highTail = tail > 0.5;
        cdf(highTail) = -expm1(argument(highTail, :))*weights;
    else
        tail = zeros(numel(threshold), 1);
        for i = 1:numel(threshold)
            y = threshold(i);
            if y == 0
                tail(i) = 1;
            elseif ~isinf(y)
                yn = y*Np*(1 + CNR)./denominator;
                signalTerm = Np*SNR./denominator;
                if SNR == 0
                    conditionalTail = gammainc(yn, Np, 'upper');
                else
                    conditionalTail = zeros(size(denominator));
                    useChernoff = chernoff(Np, signalTerm, yn, k) < eps;
                    for j = 1:numel(conditionalTail)
                        if useChernoff(j)
                            conditionalTail(j) = signalTerm(j) + Np > yn(j);
                        elseif isinf(k)
                            conditionalTail(j) = pd1a(Np, signalTerm(j), yn(j));
                        else
                            conditionalTail(j) = pd2a(Np, signalTerm(j), yn(j), k);
                        end
                    end
                end
                tail(i) = weights.'*conditionalTail;
            end
        end
        cdf = 1 - tail;
    end
    tail = reshape(min(max(tail, 0), 1), size(threshold));
    cdf = reshape(min(max(cdf, 0), 1), size(threshold));
end

function cb = chernoff(N, x, y, k)
    %CHERNOFF Chernoff bound used by the Shnidman-series implementation.
    if isinf(k)
        b = N ./ (2 .* y);
        L = 1 - b - sqrt(b .^ 2 + x ./ y);
        cb = exp(-L .* y + x .* L ./ (1 - L) - N .* log(1 - L));
    else
        b = 1 - N ./ y + 1 ./ (1 + x ./ k);
        c = (1 - (N + x) ./ y) ./ (1 + x ./ k);
        L = b ./ 2 - sqrt(b .^ 2 ./ 4 - c);
        cb = exp(-L .* y - N .* log(1 - L) - k .* log(1 - x .* L ./ (k .* (1 - L))));
    end
end

function p = pd1a(nt, xt, y)
    %PD1A Detection probability for a nonfluctuating target using Marcum Q.
    %
    % This branch is not used by the Swerling-1 experiments reported in the
    % paper, but it is retained so the local Shnidman routine remains complete.

    nt = max(1, round(nt));
    xt = max(0, xt);
    y = max(0, y);

    a = sqrt(2 * xt);
    b = sqrt(2 * y);

    if exist('marcumq', 'file') ~= 2
        error(['pd1a requires MATLAB marcumq for nonfluctuating targets. ' ...
            'The paper experiments use Swerling 1 and do not call pd1a.']);
    end

    p = marcumq(a, b, nt);

    if ~isfinite(p)
        p = 0;
    end

    p = min(max(p, 0), 1);
end

function p = pd2a(nt, xt, y, zk)
    %PD2A Detection probability for gamma-fluctuating target (Shnidman category II).
    em = 690.0;
    sum_val = 0.0;
    v1 = xt / zk;
    f = 1.0 / (1.0 + v1);
    v = 1.0 - f;
    j = 0;
    arg = zk * log(f);
    xj = exp(arg);
    if arg < -300.0
        j = istart(zk, f, xt) + 1;
        zj = j;
        a = gammaln(zk + zj) - gammaln(zk) - gammaln(zj + 1.0) + zj * log(1.0 - f) + zk * log(f);
        xj = exp(a);
    end
    xjs = xj;
    if em < y
        m = ifunc(y);
        zm = m;
        c = gammaln(zm + 1.0);
        a = zm * log(y) - (y + c);
        ym = exp(a);
    else
        m = 0;
        ym = exp(-y);
    end
    while ((nt + j) > m)
        sum_val = sum_val + ym;
        m = m + 1;
        ym = ym * y / m;
    end
    zk1 = zk + j - 1.0;
    while ((m - nt) > j)
        j = j + 1;
        zj = j;
        zk1 = zk1 + 1.0;
        xj = zk1 * xj * v / zj;
        xjs = xjs + xj;
    end
    sum_val = sum_val + ym * (1.0 - xjs);
    sum1 = 0.0;
    while (sum1 < sum_val)
        m = m + 1;
        ym = ym * y / m;
        j = j + 1;
        zk1 = zk1 + 1.0;
        xj = zk1 * xj * v / j;
        xjs = xjs + xj;
        sum1 = sum_val;
        sum_val = sum_val + ym * (1.0 - xjs);
    end
    p = sum1;
end

function i = ifunc(x)
    %IFUNC Starting-index estimate used by Shnidman series.
    g = 550.8909;
    i = floor(x + 0.5 - sqrt(g * (2.0 * x - g)));
end

function m = istart(r, ap, y)
    %ISTART Starting point for the pd2a series.
    em = 690.0;
    temp = r * log(ap) - gammaln(r);
    m1 = 1;
    m2 = ifunc(y);
    while ((m2 - m1) > 8)
        mm = floor((m1 + m2) / 2);
        zm1 = mm + 1;
        a = temp + gammaln(r + mm) - gammaln(zm1) + log(1.0 - ap) * mm;
        if a < -em
            m1 = mm;
        else
            m2 = mm;
        end
    end
    m = m1;
    zm1 = m + 1;
    a = temp + gammaln(r + m) - gammaln(zm1) + log(1.0 - ap) * m;
    while a < -em
        m = m + 1;
        zm1 = m + 1;
        a = temp + gammaln(r + m) - gammaln(zm1) + log(1.0 - ap) * m;
    end
end

function [nodes, weights] = k_texture_quadrature(order, nu)
%K_TEXTURE_QUADRATURE Generalized Gauss-Laguerre rule for Gamma(nu,1).
% The Golub-Welsch recurrence is inherited from the MATLAB local detector.
% Squared first eigenvector components give the normalized Gamma weights.

    persistent keys rules
    if isempty(keys)
        keys = zeros(0, 2);
        rules = {};
    end
    match = find(keys(:, 1) == order & keys(:, 2) == nu, 1);
    if ~isempty(match)
        rule = rules{match};
        nodes = rule(:, 1);
        weights = rule(:, 2);
        return;
    end

    degree = (0:order-1).';
    diagonal = 2*degree + nu;
    offDiagonal = sqrt(degree(2:end).*(degree(2:end) + nu - 1));
    jacobi = diag(diagonal);
    if order > 1
        jacobi = jacobi + diag(offDiagonal, 1) + diag(offDiagonal, -1);
    end
    [vectors, values] = eig(jacobi);
    [nodes, orderIndex] = sort(diag(values));
    weights = vectors(1, orderIndex).'.^2;
    weights = weights/sum(weights);
    keys(end+1, :) = [order, nu];
    rules{end+1} = [nodes, weights];
end
