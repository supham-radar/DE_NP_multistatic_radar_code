function varargout = design_model(action, varargin)
%DESIGN_MODEL Assemble the radar model for optimization and verification.
%   [L,F] = design_model('prepare',scenario,factor,settings) constructs the
%   local ROC and Gaussian-copula fusion engine. Factor multiplies the G2
%   Sobol integration budget. Settings may supply local and fusion options.
%
%   scores = design_model('objective',X,L,F,alphaWork) evaluates one NP
%   objective value per row of logit local false-alarm probabilities.
%
%   check = design_model('evaluate_design',x,scenario,L,verify) post-checks
%   a selected design in logit coordinates. Use 'evaluate_threshold' with
%   a vector of physical thresholds to evaluate that vector directly.

    switch lower(strtrim(action))
        case 'prepare'
            [varargout{1:nargout}] = prepare_case(varargin{:});
        case {'objective','evaluate_population'}
            varargout{1} = evaluate_population(varargin{:});
        case 'evaluate_design'
            varargout{1} = evaluate_design(varargin{:});
        case 'evaluate_threshold'
            varargout{1} = evaluate_threshold(varargin{:});
        otherwise
            error('design_model:UnknownAction','Unknown action: %s.',action);
    end
end

function [L,F] = prepare_case(scenario,factor,settings)
    if nargin < 2 || isempty(factor), factor = 1; end
    if nargin < 3 || isempty(settings), settings = struct(); end
    validateattributes(factor,{'numeric'},{'scalar','real','finite','positive'});
    level = log2(factor);
    assert(level == fix(level) && level >= 0, ...
        'The integration factor must be a power of two.');
    localOptions = option(settings,'local',struct());
    fusionOptions = option(settings,'fusion',struct());
    fusionOptions.null_power = option(fusionOptions,'null_power',10)+level;
    fusionOptions.signal_power = option(fusionOptions,'signal_power',11)+level;
    L = local_detection(scenario.nu,scenario.scnr,scenario.cnr_linear,localOptions);
    F = fusion('prepare',scenario.R0,scenario.R1,scenario.structure,fusionOptions);
end

function scores = evaluate_population(X,L,F,alphaWork)
    [p,q] = L.search(X);
    scores = fusion('score',F,p,q,alphaWork);
end

function check = evaluate_design(x,scenario,L,verify)
    if nargin < 4 || isempty(verify), verify = struct(); end
    check = evaluate_threshold(L.invert(x),scenario,L,verify);
    check.x = x;
end

function check = evaluate_threshold(lambda,scenario,L,verify)
    if nargin < 4 || isempty(verify), verify = struct(); end
    validateattributes(lambda,{'numeric'}, ...
        {'real','nonnegative','vector','numel',scenario.n});
    lambda = lambda(:).';
    [p,q] = L.adaptive(lambda);
    verify.group = option(verify,'group',scenario.structure);
    check = paper_postcheck(p,q,scenario.R0,scenario.R1,scenario.alpha,verify);
    check.x = L.logit(p);
    check.lambda = lambda;
    check.local_pfa = p;
    check.local_pd = q;
end

function value = option(options,name,fallback)
    value = fallback;
    if isfield(options,name) && ~isempty(options.(name))
        value = options.(name);
    end
end
