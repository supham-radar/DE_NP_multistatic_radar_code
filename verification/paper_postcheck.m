function result = paper_postcheck(p,q,R0,R1,alpha0,options,delta)
%PAPER_POSTCHECK Refit and check randomized NP fusion at fixed local thresholds.
%   RESULT = PAPER_POSTCHECK(p,q,R0,R1,alpha0[,options]) uses adaptive
%   local tail probabilities p,q supplied by the caller. Separate matrices
%   describe the latent Gaussian variables under H0 and H1.
%   Pass DELTA to check a prescribed fusion rule without refitting.
%   Seed offsets apply only to the final checks and allow fresh audits.

    if nargin < 6 || isempty(options)
        options = struct();
    end
    isFixed = nargin >= 7 && ~isempty(delta);
    p = double(p(:).');
    q = double(q(:).');
    validateattributes(p,{'double'},{'nonempty','real','finite','>=',0,'<=',1});
    n = numel(p);
    validateattributes(q,{'double'},{'real','finite','>=',0,'<=',1,'numel',n});
    validateattributes(alpha0,{'numeric'},{'scalar','real','finite','>',0,'<',1});
    validate_correlation(R0,n);
    validate_correlation(R1,n);

    group = option(options,'group','');
    if isempty(group)
        isG1 = is_equicorrelated(R0) && is_equicorrelated(R1);
    elseif strcmpi(group,'G1')
        isG1 = true;
    elseif strcmpi(group,'G2')
        isG1 = false;
    else
        error('paper_postcheck:Group','Use G1 or G2 as the group.');
    end
    startAlpha = option(options,'alpha_work',0.999*alpha0);
    fitBudget = option(options,'fit_budget',2048);
    if isG1
        defaultCheckBudget = 12000;
    else
        defaultCheckBudget = 24000;
    end
    checkBudget = option(options,'check_budget',defaultCheckBudget);
    shifts = option(options,'shift_count',8);
    seedOffset = option(options,'seed_offset',0);
    retries = option(options,'max_recalibrations',2);
    validateattributes(startAlpha,{'numeric'},{'real','finite','scalar','>=',0,'<=',alpha0});
    validateattributes(shifts,{'numeric'},{'scalar','integer','>=',2});
    validateattributes(fitBudget,{'numeric'},{'scalar','integer','>=',shifts});
    validateattributes(checkBudget,{'numeric'},{'scalar','integer','>=',shifts});
    validateattributes(seedOffset,{'numeric'},{'scalar','integer','finite','nonnegative'});
    validateattributes(retries,{'numeric'},{'scalar','integer','finite','nonnegative'});

    designPd = NaN;
    designPfa = NaN;
    raw0 = NaN;
    raw1 = NaN;
    work = startAlpha;
    if isFixed
        retries = 0;
        designMethod = 'fixed_rule';
    elseif isG1
        m0 = fusion('gh',p,R0,256);
        m1 = fusion('gh',q,R1,256);
        raw0 = sum(m0);
        raw1 = sum(m1);
        designMethod = 'GH256';
    else
        [m0,raw0] = fit_masses(p,R0,fitBudget,2113,shifts);
        [m1,raw1] = fit_masses(q,R1,fitBudget,3191,shifts);
        designMethod = 'shifted_Sobol';
    end

    for attempt = 0:retries
        if ~isFixed
            [designPd,delta,designPfa] = fusion('np',m0,m1,work);
        end
        plan = paper_rule_prefixes(delta,n);
        offset = seedOffset+100003*attempt;
        [fa1,faErr1] = paper_fixed_probability(p,R0,plan,checkBudget,4927+offset,shifts);
        [fa2,faErr2] = paper_fixed_probability(p,R0,plan,checkBudget,9721+offset,shifts);
        pfaGuard = max(fa1,fa2) + max([faErr1,faErr2,abs(fa1-fa2)]);
        if attempt == 0
            initialGuard = pfaGuard;
        end
        if pfaGuard <= alpha0 || attempt == retries
            break;
        end
        excess = pfaGuard-alpha0;
        work = max(0,work-1.25*excess-0.0005*alpha0);
    end
    [pd1,pdErr1] = paper_fixed_probability(q,R1,plan,checkBudget,7529+offset,shifts);
    [pd2,pdErr2] = paper_fixed_probability(q,R1,plan,checkBudget,1237+offset,shifts);
    pfa = (fa1+fa2)/2;
    if isFixed
        work = NaN;
        startAlpha = NaN;
        fitBudget = 0;
    end
    result = struct('pfa',pfa,'pd',(pd1+pd2)/2,'pfa_guard',pfaGuard, ...
        'pfa_error',pfaGuard-pfa,'pd_error',max([pdErr1,pdErr2,abs(pd1-pd2)]), ...
        'pfa_replicates',[fa1 fa2],'pd_replicates',[pd1 pd2], ...
        'valid',pfaGuard<=alpha0,'prefix_count',numel(plan.weight), ...
        'pfa_local',p(:),'pd_local',q(:),'delta',delta(:), ...
        'design_pd',designPd,'design_pfa',designPfa,'design_mass_h0',raw0, ...
        'design_mass_h1',raw1,'design_method',designMethod, ...
        'design_budget',fitBudget,'check_budget',checkBudget, ...
        'requested_alpha_work',startAlpha,'design_alpha_work',work, ...
        'initial_pfa_guard',initialGuard,'recalibrations',attempt);
end

function value = option(options,name,defaultValue)
    if isfield(options,name) && ~isempty(options.(name))
        value = options.(name);
    else
        value = defaultValue;
    end
end

function validate_correlation(R,n)
    validateattributes(R,{'numeric'},{'real','finite','size',[n n]});
    if max(max(abs(R-R.'))) > 1e-13 || max(abs(diag(R)-1)) > 1e-13
        error('paper_postcheck:Correlation','Expected a symmetric correlation matrix.');
    end
    [~,flag] = chol(R);
    if flag ~= 0
        error('paper_postcheck:Correlation','Expected a positive-definite correlation matrix.');
    end
end

function flag = is_equicorrelated(R)
    n = size(R,1);
    r = R(~eye(n));
    flag = isempty(r) || (min(r) >= 0 && max(r)-min(r) < 1e-13);
end

function [mass,total] = fit_masses(p,R,budget,seed,shiftCount)
    n = numel(p);
    count = 2^n;
    cuts = sqrt(2)*erfcinv(2*p(:));
    points = paper_sobol_points(floor(budget/shiftCount),n-1);
    mass = zeros(count,1);
    previousState = rng;
    restoreState = onCleanup(@() rng(previousState)); %#ok<NASGU>
    rng(seed,'twister');
    for i = 1:count
        sign = 1-2*double(bitget(uint32(i-1),n:-1:1)).';
        corr = (sign*sign.').*R;
        [mass(i),~] = paper_gaussian_rectangle(sign.*cuts,corr,points,rand(shiftCount,n-1));
    end
    total = sum(mass);
    if ~isfinite(total) || total <= 0
        error('paper_postcheck:Mass','The computed joint probabilities have invalid mass.');
    end
    [largest,j] = max(mass);
    others = true(count,1);
    others(j) = false;
    otherMass = sum(mass(others));
    if largest > 0.8 && otherMass < 1
        % Preserve the absolute mass of the rare decision words.
        mass(j) = 1-otherMass;
    else
        mass = mass/total;
    end
    mass = mass.';
end
