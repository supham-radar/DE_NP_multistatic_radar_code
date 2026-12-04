function [output,records] = run_main_experiment(cfg)
%RUN_MAIN_EXPERIMENT Paired searches (DE, PSO, CMAES, PBPO) with independent endpoint checks.
%   [OUTPUT,RECORDS] = RUN_MAIN_EXPERIMENT(CFG) runs, for every scenario in
%   cfg.case_ids, false-alarm level in cfg.alphas, search factor in cfg.factors
%   and seed in cfg.seeds, each method in cfg.methods ('DE', 'PSO', 'CMAES', 'PBPO') from the
%   same random initial population (PBPO starts from cfg.pbpo_start), and checks the design returned at every
%   checkpoint with paper_postcheck. One record per run is saved under
%   <cfg.output_dir>/runs and reused when its settings are identical.
%
%   The strongest-station SCNR of a scenario is, in this order, cfg.strongest_scnr_dB
%   (sweep and pilot runs), the operating point of cfg.operating_points
%   (see apply_operating_point), or the nominal value of the scenario file.
%   RECORDS is a struct array (settings, run, checked); OUTPUT is the export
%   summary when cfg.save_result is true, otherwise empty.

    records = struct([]);
    for caseIdx = 1:numel(cfg.case_ids)
        for alpha = cfg.alphas
            s = scenario_gaussian_pair(cfg.config_file, cfg.case_ids{caseIdx}, alpha);
            s = apply_operating_point(s,cfg);
            [L,standardFusion] = design_model('prepare',s,1,cfg.model);
            verify = check_options(cfg,s,alpha);
            for factor = cfg.factors
                F = standardFusion;
                if factor ~= 1
                    fusionOptions = cfg.model.fusion;
                    fusionOptions.null_power = fusionOptions.null_power+log2(factor);
                    fusionOptions.signal_power = fusionOptions.signal_power+log2(factor);
                    F = fusion('prepare',s.R0,s.R1,s.structure,fusionOptions);
                end
                objective = @(X) design_model('evaluate_population',X,L,F,verify.alpha_work);
                for seed = cfg.seeds
                    X0 = initial_population(s.n,seed,cfg);
                    hash = population_hash(X0);
                    for methodIdx = 1:numel(cfg.methods)
                        method = cfg.methods{methodIdx};
                        record = search_one(cfg,s,L,objective,verify,X0,hash,seed,method,factor);
                        if isempty(records), records = record; else, records(end+1) = record; end %#ok<AGROW>
                    end
                end
            end
        end
    end
    output = [];
    if cfg.save_result
        name = 'records.mat';
        if strcmp(cfg.mode,'main'), name = 'main_results.mat'; end
        save(fullfile(cfg.output_dir,name),'records','-v7');
        output = export_search(records,cfg);
    end
end

function verify = check_options(cfg,s,alpha)
%CHECK_OPTIONS Options of the independent endpoint check of one scenario.
    verify = cfg.check_options;
    verify.group = s.structure;
    verify.alpha_work = cfg.alpha_work_factor*alpha;
    if cfg.smoke
        if ~isfield(verify,'fit_budget'), verify.fit_budget = 1024; end
        if ~isfield(verify,'check_budget'), verify.check_budget = 4096; end
    end
end

function record = search_one(cfg,s,L,objective,verify,X0,hash,seed,method,factor)
%SEARCH_ONE One DE, PSO, CMAES or PBPO run and the checks of its checkpoints (or the saved record).
%   The settings recorded with a run identify it: a saved run is reused only if
%   they are identical. The fields recompute_anchors and random_init are
%   constants kept so that records of earlier editions remain valid.
    settings = struct('mode',cfg.mode,'scenario',s.scenario,'alpha',s.alpha, ...
        'n',s.n,'factor',factor,'generations',cfg.generations,'method',method, ...
        'seed',seed,'initial_population_sha256',hash, ...
        'check_options',verify,'recompute_anchors',false,'random_init',true);
    settings.model = struct('scnr',s.scnr,'nu',s.nu,'cnr_linear',s.cnr_linear, ...
        'R0',s.R0,'R1',s.R1,'integration',cfg.model, ...
        'de',cfg.de,'pso',cfg.pso,'cmaes',cfg.cmaes,'pbpo',cfg.pbpo, ...
        'rng_offsets',[cfg.de_rng_offset cfg.pso_rng_offset cfg.cmaes_rng_offset], ...
        'checkpoints',[cfg.main_checkpoints cfg.budget_checkpoints]);
    if strcmp(method,'PBPO')
        settings.model.pbpo_start = cfg.pbpo_start;
    end
    directory = fullfile(cfg.output_dir,'runs',s.scenario, ...
        sprintf('a%d',round(-log10(s.alpha))),sprintf('factor%d',factor));
    path = fullfile(directory,sprintf('%s_%02d.mat',method,seed));
    if cfg.save_result && cfg.resume && isfile(path)
        prior = load(path,'record');
        assert(isequaln(prior.record.settings,settings), ...
            'Settings differ from %s. Use resume=false or a different output directory.',path);
        record = prior.record;
        fprintf('Reused %s (%s, seed %d, alpha %.0e).\n',s.scenario,method,seed,s.alpha);
        return
    end

    checkpoints = cfg.generations;
    if strcmp(cfg.mode,'main') && s.alpha == cfg.alpha0
        checkpoints = cfg.main_checkpoints(cfg.main_checkpoints <= cfg.generations);
    elseif strcmp(cfg.mode,'budget')
        checkpoints = cfg.budget_checkpoints;
    end
    fprintf('%s %s seed %02d, alpha %.0e, %d generations, search factor %g\n', ...
        s.scenario,method,seed,s.alpha,cfg.generations,factor);
    switch method
        case 'DE'
            run = de_rand_1_bin(X0,objective,cfg.generations,seed,checkpoints,cfg);
        case 'PSO'
            run = pso_gbest(X0,objective,cfg.generations,seed,checkpoints,cfg);
        case 'CMAES'
            run = cmaes_ipop(X0,objective,cfg.generations,seed,cfg);
        case 'PBPO'
            assert(isfield(cfg,'pbpo_start') && numel(cfg.pbpo_start) == s.n, ...
                'PBPO needs cfg.pbpo_start (the CT+NP design in logit coordinates).');
            run = pbpo_line_search(cfg.pbpo_start,objective, ...
                size(X0,1)*(cfg.generations+1),size(X0,1),cfg);
        otherwise
            error('Run_Paper:Method','Unknown method %s.',method);
    end
    checked = struct([]);
    for k = 1:numel(run.checkpoint_generations)
        x = run.checkpoint_x(k,:);
        t = tic;
        startCpu = cputime;
        lambda = L.invert(x);
        [p,q] = L.adaptive(lambda);
        check = paper_postcheck(p,q,s.R0,s.R1,s.alpha,verify);
        if ~check.valid
            tight = verify;
            tight.fit_budget = 4096;
            tight.check_budget = 96000;
            check = paper_postcheck(p,q,s.R0,s.R1,s.alpha,tight);
        end
        check.x = x;
        check.lambda = lambda;
        check.local_pfa = p;
        check.local_pd = q;
        check.generation = run.checkpoint_generations(k);
        check.search_pd = run.checkpoint_scores(k);
        check.verify_cpu_seconds = cputime-startCpu;
        check.verify_seconds = toc(t);
        if isempty(checked), checked = check; else, checked(end+1) = check; end %#ok<AGROW>
        fprintf('  g=%d: PD %.8f, PFA %.9g, guard %.9g, pass %d\n', ...
            check.generation,check.pd,check.pfa,check.pfa_guard,check.valid);
        if ~check.valid
            warning('Run_Paper:PFA', 'Independent probability check did not pass for %s %s seed %d.', ...
                s.scenario,method,seed);
        end
    end
    record = struct('settings',settings,'run',run,'checked',checked);
    if cfg.save_result
        if ~exist(directory,'dir'), mkdir(directory); end
        temporary = [tempname(directory) '.mat'];
        save(temporary,'record','-v7');
        [ok,msg] = movefile(temporary,path,'f');
        assert(ok, '%s',msg);
    end
end

function id = population_hash(X)
%POPULATION_HASH SHA-256 of the initial population (identifies a DE/PSO pair).
    bytes = typecast(X(:),'uint8');
    if exist('OCTAVE_VERSION','builtin')
        id = hash('sha256',char(bytes(:).'));
    else
        digester = java.security.MessageDigest.getInstance('SHA-256');
        digester.update(typecast(bytes,'int8'));
        digest = typecast(digester.digest(),'uint8');
        id = lower(reshape(dec2hex(digest,2).',1,[]));
    end
end

function output = export_search(records,cfg)
%EXPORT_SEARCH Write search trajectories, endpoints, and summaries.
    destination = cfg.output_dir;
    names = {'scenario','structure','n','alpha','method','seed','generation', ...
        'pd','pfa','pfa_guard','pd_error','search_pd','nfe','initial_score', ...
        'accepted','initial_population_sha256','source'};
    checkpoints = cell(sum(arrayfun(@(r) numel(r.checked),records)),numel(names));
    finals = cell(numel(records),numel(names)+2);
    times = cell(numel(records),10);
    factors = cell(numel(records),12);
    row = 0;
    for k = 1:numel(records)
        s = records(k).settings;
        run = records(k).run;
        for c = records(k).checked
            row = row+1;
            checkpoints(row,:) = {s.scenario,s.scenario(end-1:end),s.n,s.alpha, ...
                s.method,s.seed,c.generation,c.pd,c.pfa,c.pfa_guard,c.pd_error, ...
                c.search_pd,cfg.population_factor*s.n*(c.generation+1),run.history(1),c.valid, ...
                s.initial_population_sha256,'recomputed_matlab'};
        end
        finals(k,:) = [checkpoints(row,:),{c.generation,c.search_pd}];
        times(k,:) = {s.scenario,s.method,s.seed,run.cpu_seconds,c.verify_cpu_seconds, ...
            run.wall_seconds,c.verify_seconds,c.pd,c.pfa_guard,c.valid};
        factors(k,:) = {s.scenario,s.alpha,s.factor,s.method,s.seed,c.generation, ...
            c.search_pd,c.pd,c.pfa,c.pfa_guard,c.pd_error,c.valid};
    end
    if strcmp(cfg.mode,'timing')
        write_results_csv(fullfile(destination,'timing_de.csv'), ...
            {'scenario','method','seed','search_cpu_seconds','verify_cpu_seconds', ...
             'search_seconds','verify_seconds','pd','pfa_guard','valid'},times);
    else
        write_results_csv(fullfile(destination,'checkpoints.csv'),names,checkpoints);
        write_results_csv(fullfile(destination,'runs.csv'),[names,{'generations','final_search_score'}],finals);
        write_summary(destination,records,cfg);
    end
    output = struct('output_dir',destination,'n_runs',numel(records), ...
        'n_checked',size(checkpoints,1),'n_accepted',sum([checkpoints{:,15}]));
end

function write_summary(destination,records,cfg)
    stats = cell(0,8);
    traces = cell(0,7);
    for scenario = cfg.case_ids
        for alpha = cfg.alphas
            for method = cfg.methods
                indices = arrayfun(@(r) strcmp(r.settings.scenario,scenario{1}) && ...
                    r.settings.alpha == alpha && strcmp(r.settings.method,method{1}), records);
                subset = records(indices);
                accepted = arrayfun(@(r) logical(r.checked(end).valid),subset);
                values = arrayfun(@(r) r.checked(end).pd, subset(accepted));
                variance = NaN;
                if numel(values) > 1, variance = var(values,0); end
                stats(end+1,:) = {scenario{1},alpha,method{1},numel(subset), ...
                    nnz(accepted),mean(values),variance,cfg.generations}; %#ok<AGROW>
                histories = arrayfun(@(r) reshape(r.run.history,1,[]), ...
                    subset,'UniformOutput',false);
                means = mean(vertcat(histories{:}),1);
                count = numel(subset);
                for g = 0:cfg.generations
                    traces(end+1,:) = {scenario{1},method{1},g,means(g+1), ...
                        count,numel(cfg.seeds),alpha}; %#ok<AGROW>
                end
            end
        end
    end
    write_results_csv(fullfile(destination,'summary.csv'), ...
        {'scenario','alpha','method','n_runs','n_accepted','pd_mean','pd_variance','generations'},stats);
    write_results_csv(fullfile(destination,'convergence.csv'), ...
        {'scenario','method','generation','objective_mean','paired_count','planned_count','alpha'},traces);
end
