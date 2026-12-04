function output = run_solver_study(cfg)
%RUN_SOLVER_STUDY Table 1: reliability of DE against PSO, CMA-ES and PBPO at equal budget.
%   For every configuration of Table 1 (scenario, alpha; see cfg.table1_pairs), at the
%   operating point of Run_Paper('pd08'):
%     DE, PSO, CMAES  run from the same random initial population, one run per seed
%                     (cfg.table1_seeds seeds in every configuration);
%     PBPO            one deterministic run that starts from the CT+NP design.
%   All solvers get the same number of evaluations 6N*(240+1) and the same objective. The final
%   design of every run is checked independently (paper_postcheck).
%   The best known PD of a configuration is the highest checked PD among the valid runs of
%   all four solvers; the gap of a solver is 100*(best known PD - mean checked PD of its
%   valid runs), in percentage points.
%   Output: table1.csv (one row per configuration), solver_runs.csv (one row per run).

    destination = cfg.output_dir;
    if ~isfolder(destination), mkdir(destination); end
    pairs = pair_list(cfg);
    assert(~isempty(pairs),'Run_Paper:NoPairs','No configuration of Table 1 matches the selection.');
    solvers = [cfg.table1_methods(:).',{'PBPO'}];

    runNames = {'scenario','alpha','scnr_max_db','method','seed','pd','pfa_guard','valid', ...
        'search_pd','nfe','cpu_seconds'};
    runRows = cell(0,numel(runNames));
    tableNames = {'scenario','alpha','scnr_max_db','best_known_pd','best_method'};
    for m = 1:numel(solvers)
        tableNames = [tableNames,{[solvers{m} '_pd_mean'],[solvers{m} '_gap_pp'], ...
            [solvers{m} '_pd_sd'],[solvers{m} '_n_valid']}]; %#ok<AGROW>
    end
    tableRows = cell(size(pairs,1),numel(tableNames));

    for k = 1:size(pairs,1)
        name = pairs{k,1};
        alpha = pairs{k,2};
        s = apply_operating_point(scenario_gaussian_pair(cfg.config_file,name,alpha),cfg);
        scnrMax = s.scnr_ref_db+max(s.offsets_db);
        folder = fullfile(destination,name,sprintf('alpha_%.0e',alpha));
        if ~isfolder(folder), mkdir(folder); end
        nSeeds = seed_count(cfg,name,alpha);
        fprintf('\n=== Table 1: %s, alpha %.0e, strongest-station SCNR %.2f dB, %d seeds ===\n', ...
            name,alpha,scnrMax,nSeeds);

        stochastic = cfg;
        stochastic.case_ids = {name};
        stochastic.alphas = alpha;
        stochastic.methods = cfg.table1_methods;
        stochastic.seeds = 1:nSeeds;
        stochastic.output_dir = folder;
        [~,records] = run_main_experiment(stochastic);

        start = ctnp_start(cfg,s);
        deterministic = stochastic;
        deterministic.methods = {'PBPO'};
        deterministic.seeds = 1;
        deterministic.pbpo_start = start;
        deterministic.output_dir = fullfile(folder,'pbpo');
        if ~isfolder(deterministic.output_dir), mkdir(deterministic.output_dir); end
        [~,pbpoRecords] = run_main_experiment(deterministic);
        records = [records,pbpoRecords]; %#ok<AGROW>

        count = numel(records);
        method = cell(1,count);
        pd = zeros(1,count);
        valid = false(1,count);
        for i = 1:count
            c = records(i).checked(end);
            method{i} = records(i).settings.method;
            pd(i) = c.pd;
            valid(i) = logical(c.valid) && isfinite(c.pd);
            runRows(end+1,:) = {name,alpha,scnrMax,method{i},records(i).settings.seed,c.pd, ...
                c.pfa_guard,double(valid(i)),c.search_pd,records(i).run.nfe, ...
                records(i).run.cpu_seconds}; %#ok<AGROW>
        end
        if ~all(valid)
            warning('Run_Paper:SolverCheck','%s, alpha %.0e: %d of %d runs did not pass the check.', ...
                name,alpha,nnz(~valid),count);
        end
        masked = pd;
        masked(~valid) = -Inf;
        [best,bestIndex] = max(masked);
        row = {name,alpha,scnrMax,best,method{bestIndex}};
        for m = 1:numel(solvers)
            use = strcmp(method,solvers{m}) & valid;
            values = pd(use);
            meanValue = NaN;
            gap = NaN;
            spread = NaN;
            if ~isempty(values)
                meanValue = mean(values);
                gap = 100*(best-meanValue);
            end
            if numel(values) > 1, spread = std(values,0); end
            row = [row,{meanValue,gap,spread,numel(values)}]; %#ok<AGROW>
        end
        tableRows(k,:) = row;
        write_results_csv(fullfile(destination,'table1.csv'),tableNames,tableRows(1:k,:));
        write_results_csv(fullfile(destination,'solver_runs.csv'),runNames,runRows);
        fprintf('%s, alpha %.0e: best known PD %.6f (%s)\n',name,alpha,best,method{bestIndex});
    end
    output = struct('output_dir',destination,'table_file',fullfile(destination,'table1.csv'), ...
        'runs_file',fullfile(destination,'solver_runs.csv'),'n_configurations',size(pairs,1));
end

function n = seed_count(cfg,~,~)
    % Same number of seeds in every configuration (G1 and G2, every alpha).
    if isfield(cfg,'seeds_user') && ~isempty(cfg.seeds_user)
        n = cfg.seeds_user;
    else
        n = cfg.table1_seeds;
    end
end

function x0 = ctnp_start(cfg,s)
%CTNP_START CT+NP design of a configuration in logit coordinates (start of PBPO).
    reference = cached_references(cfg,s);
    lambda = reference.common_np.lambda_common;
    [L,~] = design_model('prepare',s,1,cfg.model);
    [p,~] = L.gauss(repmat(lambda,1,s.n));
    x0 = L.logit(p);
end
