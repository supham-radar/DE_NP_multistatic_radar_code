function [probability,errorIndicator,prefixCount] = paper_fixed_probability(p,R,delta,budget,seed,shiftCount)
%PAPER_FIXED_PROBABILITY Integrate a fixed randomized fusion rule under one hypothesis.
%   p gives Pr(U_i=1), R is the latent correlation and DELTA contains the
%   decision weights in binary order or a plan from PAPER_RULE_PREFIXES.
%   BUDGET is the requested evaluations per rectangle per replicate.
%   The returned error indicator sums the weighted quadrature indicators.

    if nargin < 6 || isempty(shiftCount)
        shiftCount = 8;
    end
    p = double(p(:));
    n = numel(p);
    validateattributes(p,{'double'},{'finite','real','>=',0,'<=',1});
    validateattributes(R,{'numeric'},{'real','finite','size',[n n]});
    validateattributes(shiftCount,{'numeric'},{'scalar','integer','>=',2});
    validateattributes(budget,{'numeric'},{'scalar','integer','>=',shiftCount});
    validateattributes(seed,{'numeric'},{'scalar','integer','nonnegative','finite'});
    if isstruct(delta)
        plan = delta;
    else
        plan = paper_rule_prefixes(delta,n);
    end
    probability = plan.constant;
    errorIndicator = 0;
    prefixCount = numel(plan.weight);
    if prefixCount == 0
        return;
    end

    dimension = max(plan.length)-1;
    points = paper_sobol_points(floor(budget/shiftCount),dimension);
    previousState = rng;
    restoreState = onCleanup(@() rng(previousState)); %#ok<NASGU>
    rng(mod(double(seed),2^32),'twister');
    cuts = sqrt(2)*erfcinv(2*p(plan.order));
    ordered = R(plan.order,plan.order);
    for i = 1:prefixCount
        d = plan.length(i);
        signs = 1-2*double(plan.bits(i,1:d)).';
        corr = (signs*signs.').*ordered(1:d,1:d);
        bounds = signs.*cuts(1:d);
        shifts = rand(shiftCount,max(0,d-1));
        [rect,err] = paper_gaussian_rectangle(bounds,corr,points,shifts);
        probability = probability+plan.weight(i)*rect;
        errorIndicator = errorIndicator+plan.weight(i)*err;
    end
end
