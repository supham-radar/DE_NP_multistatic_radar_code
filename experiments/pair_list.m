function pairs = pair_list(cfg)
%PAIR_LIST Configurations (scenario, alpha) of Table 1 selected by cfg.case_ids and cfg.alphas.
%   PAIRS is a cell array with one row per configuration: {scenario, alpha}.
%   Stages that work on the configurations of Table 1 (pd08, main) use it
%   instead of the product of all scenarios and all false-alarm levels.

    alphas = cfg.alpha_levels;                     % all levels unless a stage selected some
    if isfield(cfg,'alphas') && ~isempty(cfg.alphas), alphas = cfg.alphas; end
    keep = false(size(cfg.table1_pairs,1),1);
    for k = 1:numel(keep)
        name = cfg.table1_pairs{k,1};
        alpha = cfg.table1_pairs{k,2};
        inCase = any(strcmp(cfg.case_ids,name));
        inAlpha = any(abs(alphas(:).'-alpha) <= 1e-12*alpha);
        keep(k) = inCase && inAlpha;
    end
    pairs = cfg.table1_pairs(keep,:);
end
