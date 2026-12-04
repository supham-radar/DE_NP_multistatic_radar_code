function pd = pilot_de_pd(cfg,caseName,alpha,refDb,tag)
%PILOT_DE_PD Mean checked PD of a few DE runs at one strongest-station SCNR.
%   The runs use cfg.pd08_pilot_seeds, which are not main seeds, and are
%   saved under <cfg.output_dir>/<tag>/ so that a repeated call reuses them.
%   Only runs that pass the independent false-alarm check enter the mean.

    pc = cfg;
    pc.case_ids = {caseName};
    pc.alphas = alpha;
    pc.methods = {'DE'};
    pc.seeds = cfg.pd08_pilot_seeds;
    pc.strongest_scnr_dB = refDb;
    pc.save_result = true;
    pc.resume = true;
    pc.output_dir = fullfile(cfg.output_dir,tag,caseName, ...
        sprintf('alpha_%.17g',alpha),sprintf('ref_%+.2f_dB',refDb));
    if ~isfolder(pc.output_dir), mkdir(pc.output_dir); end
    [~,records] = run_main_experiment(pc);
    checks = arrayfun(@(r) r.checked(end),records);
    accepted = logical([checks.valid]);
    if ~any(accepted) && isfield(cfg,'smoke') && cfg.smoke
        warning('Run_Paper:SmokePilot', ...
            'Smoke test: no pilot run passed the check for %s at %+.2f dB; all runs are used.', ...
            caseName,refDb);
        accepted = true(size(accepted));
    end
    assert(any(accepted),'pilot_de_pd:NoValidRun', ...
        'No pilot run passed the false-alarm check for %s at %+.2f dB.',caseName,refDb);
    pd = mean([checks(accepted).pd]);
end
