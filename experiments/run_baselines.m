function output = run_baselines(cfg)
%RUN_BASELINES Calibrate common thresholds or measure reference CPU time.

    destination = cfg.output_dir;
    timed = strcmp(cfg.mode,'timing');
    repetitions = 1;
    if timed, repetitions = numel(cfg.timing_seeds); end
    rows = cell(repetitions*numel(cfg.case_ids)*(2-timed),7);
    results = cell(numel(cfg.case_ids),repetitions);
    row = 0;
    for k = 1:numel(cfg.case_ids)
        s = scenario_gaussian_pair(cfg.config_file,cfg.case_ids{k},cfg.alpha0);
        s = apply_operating_point(s,cfg);
        [L,F] = design_model('prepare',s,1,cfg.model);
        check = cfg.check_options;
        check.group = s.structure;
        check.alpha_work = cfg.alpha_work_factor*s.alpha;
        opts = struct('case_name',s.scenario,'count_only',timed,'smoke',false, ...
            'check_options',check,'alpha_work',check.alpha_work);
        for trial = 1:repetitions
            fprintf('%s common-threshold calibration %d/%d.\n',s.scenario,trial,repetitions);
            R = calibrate_baselines(L,F,s.R0,s.R1,s.alpha,opts);
            results{k,trial} = R;
            b = R.counting;
            row = row+1;
            if timed
                rows(row,:) = {s.scenario,trial,b.cpu_seconds,b.pd,b.pfa,b.pfa_guard,b.valid};
            else
                rows(row,:) = {s.scenario,'common_threshold_kn',b.K,b.lambda_common, ...
                    b.pd,b.pfa,b.pfa_guard};
                row = row+1;
                b = R.common_np;
                rows(row,:) = {s.scenario,'common_threshold_np',NaN,b.lambda_common, ...
                    b.pd,b.pfa,b.pfa_guard};
                if ~R.counting.valid || ~R.common_np.valid
                    warning('Run_Paper:BaselinePFA', '%s baseline check did not pass.',s.scenario);
                end
            end
        end
    end
    if ~isfolder(destination), mkdir(destination); end
    save(fullfile(destination,'baseline_records.mat'),'results','-v7');
    if timed
        write_results_csv(fullfile(destination,'timing_counting_repeated.csv'), ...
            {'scenario','trial','cpu_seconds','pd','pfa','pfa_guard','valid'},rows);
    else
        valid = cellfun(@(r) [r.counting.valid;r.common_np.valid],results,'UniformOutput',false);
        rows = [rows,num2cell(vertcat(valid{:}))];
        write_results_csv(fullfile(destination,'baseline.csv'), ...
            {'scenario','method','K','lambda_common','pd','pfa','pfa_guard','valid'},rows);
    end
    output = struct('output_dir',destination,'n_scenarios',numel(cfg.case_ids), ...
        'n_measurements',size(rows,1));
end
