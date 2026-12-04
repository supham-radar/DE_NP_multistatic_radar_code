function reference = cached_references(cfg,s)
%CACHED_REFERENCES Common-threshold designs (CT+K/N and CT+NP) of one scenario and alpha.
%   REFERENCE = CACHED_REFERENCES(CFG,S) returns the structure of calibrate_baselines for the
%   scenario S (already at its operating point). The result is saved in
%   <results_dir>/references/<scenario>_alpha_<alpha>_L<search_level>.mat and reused as long as the
%   scenario, the model settings and the smoke setting are unchanged, so that the solver
%   study (start of PBPO) and the mismatch study use the same designs.

    folder = fullfile(cfg.results_dir,'references');
    if ~isfolder(folder), mkdir(folder); end
    file = fullfile(folder,sprintf('%s_alpha_%.0e_L%d.mat',s.scenario,s.alpha,cfg.search_level));
    signature = struct('scenario',s,'model',cfg.model,'smoke',logical(cfg.smoke), ...
        'check_options',cfg.check_options,'alpha_work_factor',cfg.alpha_work_factor);
    if cfg.resume && isfile(file)
        prior = load(file,'signature','reference');
        if isequaln(prior.signature,signature)
            reference = prior.reference;
            fprintf('Reused the common-threshold designs of %s at alpha %.0e.\n', ...
                s.scenario,s.alpha);
            return
        end
    end
    [L,F] = design_model('prepare',s,1,cfg.model);
    check = cfg.check_options;
    check.group = s.structure;
    check.alpha_work = cfg.alpha_work_factor*s.alpha;
    options = struct('case_name',s.scenario,'count_only',false,'smoke',logical(cfg.smoke), ...
        'check_options',check,'alpha_work',check.alpha_work);
    reference = calibrate_baselines(L,F,s.R0,s.R1,s.alpha,options);
    save(file,'signature','reference','-v7');
end
