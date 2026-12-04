function output = run_scnr_experiment(cfg)
%RUN_SCNR_EXPERIMENT SCNR sweep: DE+NP, CT+NP and CT+K/N at shifted SCNR levels.
%   OUTPUT = RUN_SCNR_EXPERIMENT(CFG) shifts the SCNR of all stations of every
%   case in cfg.case_ids by the offsets of scnr_offsets (dB, relative to the
%   nominal SCNR) and, at each point, runs cfg.seeds independent DE searches and
%   computes the references with a common threshold:
%     CT+K/N  best K-out-of-N counting rule (common energy threshold),
%     CT+NP   common energy threshold with the randomized NP rule.
%   Structure G2: the K/N thresholds depend only on H0 and are calibrated once
%   per case (counting_calibration), then re-evaluated at every SCNR.
%   Structure G1: both references are recalibrated at every point (g1_references).
%   Completed DE runs and K/N calibrations are reused when their settings are
%   identical. Results: scnr.csv (one row per point) and scnr_results.mat in
%   cfg.output_dir. The SCNR at PD = 0.80 is computed from scnr.csv by sweep_crossings.

    destination = cfg.output_dir;
    if ~isfolder(destination), mkdir(destination); end
    csvFile = fullfile(destination,'scnr.csv');
    matFile = fullfile(destination,'scnr_results.mat');
    names = {'scenario','n','alpha0','scnr_offset_db','scnr_max_db', ...
        'generations','checked_seeds','de_pd_mean','de_pd_sd','de_pfa_guard_max', ...
        'counting_pd','counting_k','counting_lambda','counting_pfa_guard', ...
        'planned_seeds','source','counting_pfa','de_all_checked', ...
        'null_power','signal_power','screening_seed','null_replicates', ...
        'ctnp_pd','ctnp_lambda','ctnp_pfa_guard','ctnp_valid'};
    totalPoints = 0;
    for caseIdx = 1:numel(cfg.case_ids)
        totalPoints = totalPoints+numel(cfg.alphas)* ...
            numel(scnr_offsets(cfg,cfg.case_ids{caseIdx}(end-1:end)));
    end
    rows = cell(totalPoints,numel(names));
    points = cell(totalPoints,1);
    row = 0;
    for caseIdx = 1:numel(cfg.case_ids)
        for alpha = cfg.alphas(:).'
            nominal = scenario_gaussian_pair(cfg.config_file,cfg.case_ids{caseIdx},alpha);
            reference = [];
            verify = struct();
            if strcmpi(nominal.structure,'G2')
                [reference,verify] = counting_calibration(cfg,nominal);
            end
            for offset = scnr_offsets(cfg,nominal.structure)
                shifted = nominal;
                shifted.scnr_ref_db = nominal.scnr_ref_db+offset;
                shifted.scnr = 10.^((shifted.scnr_ref_db+shifted.offsets_db(:).')/10);
                assert(all(isfinite(shifted.scnr) & shifted.scnr > 0), ...
                    'Offset %+g dB gives unrepresentable SCNR values for %s.',offset,shifted.scenario);
                scnrMax = shifted.scnr_ref_db+max(shifted.offsets_db);
                row = row+1;
                fprintf('\n%s SCNR offset %+.6g dB, strongest station %.6g dB (%d/%d).\n', ...
                    shifted.scenario,offset,scnrMax,row,totalPoints);

                pointConfig = point_config(cfg,shifted,offset);
                if strcmpi(shifted.structure,'G1')
                    [baseline,commonNP] = g1_references(pointConfig,shifted);
                else
                    [baseline,commonNP] = g2_references(pointConfig,shifted,offset,reference,verify);
                end
                if ~isfolder(pointConfig.output_dir), mkdir(pointConfig.output_dir); end
                [summary,records] = run_main_experiment(pointConfig);
                assert(numel(records) == numel(cfg.seeds), ...
                    'Incomplete DE runs for %s at %+g dB.',shifted.scenario,offset);
                checks = arrayfun(@(r) r.checked(end),records);
                accepted = [checks.valid] & isfinite([checks.pd]) ...
                    & [checks.pd] >= 0 & [checks.pd] <= 1 ...
                    & 0 <= [checks.pfa] & [checks.pfa] <= [checks.pfa_guard] ...
                    & [checks.pfa_guard] <= alpha;
                pdMean = NaN;
                pdSD = NaN;
                guardMax = NaN;
                if any(accepted)
                    pd = [checks(accepted).pd];
                    pdMean = mean(pd);
                    guardMax = max([checks(accepted).pfa_guard]);
                    if numel(pd) > 1, pdSD = std(pd,0); end
                end
                if nnz(accepted) < numel(cfg.seeds)
                    warning('Run_Paper:SCNRUnchecked', ...
                        ['%s at %+g dB: %d/%d DE runs passed the endpoint check. ' ...
                         'The summary uses only accepted runs.'], ...
                        shifted.scenario,offset,nnz(accepted),numel(cfg.seeds));
                end

                screening = pointConfig.model.fusion;
                rows(row,:) = {shifted.scenario,shifted.n,alpha,offset,scnrMax, ...
                    cfg.generations,nnz(accepted),pdMean,pdSD,guardMax, ...
                    baseline.pd,baseline.K,baseline.lambda_common,baseline.pfa_guard, ...
                    numel(cfg.seeds),'recomputed_matlab',baseline.pfa,all(accepted), ...
                    screening.null_power,screening.signal_power,screening.screening_seed, ...
                    1+screening.replicate_null, ...
                    commonNP.pd,commonNP.lambda_common,commonNP.pfa_guard,commonNP.valid};
                points{row} = struct('scenario',shifted.scenario,'alpha0',alpha, ...
                    'scnr_offset_db',offset,'station_scnr_db', ...
                    shifted.scnr_ref_db+shifted.offsets_db(:).', ...
                    'counting',baseline,'common_np',commonNP, ...
                    'search',summary,'accepted_seeds',cfg.seeds(accepted), ...
                    'point_dir',pointConfig.output_dir);
                write_results_csv(csvFile,names,rows(1:row,:));
            end
        end
    end
    nRuns = sum([rows{:,15}]);
    nAccepted = sum([rows{:,7}]);
    output = struct('output_dir',destination,'csv_file',csvFile,'mat_file',matFile, ...
        'n_points',row,'n_runs',nRuns,'n_accepted',nAccepted);
    temporary = [tempname(destination) '.mat'];
    save(temporary,'names','rows','points','output','-v7');
    [ok,msg] = movefile(temporary,matFile,'f');
    assert(ok,'%s',msg);
    fprintf('SCNR: %d points, %d/%d accepted DE runs.\nSummary: %s\n', ...
        row,nAccepted,nRuns,csvFile);
end

function offsets = scnr_offsets(cfg,structure)
%SCNR_OFFSETS Offsets (row vector, dB) of one dependence structure.
%   G1 uses cfg.scnr_offsets_g1_db unless offsets were given as an option
%   (cfg.scnr_offsets_user), in which case all cases use cfg.scnr_offsets_db.
    offsets = cfg.scnr_offsets_db(:).';
    userGiven = isfield(cfg,'scnr_offsets_user') && cfg.scnr_offsets_user;
    if strcmpi(structure,'G1') && ~userGiven
        offsets = cfg.scnr_offsets_g1_db(:).';
    end
end

function point = point_config(cfg,scenario,offset)
%POINT_CONFIG Configuration of the DE searches at one SCNR point.
%   The points are stored under <output_dir>/points/<case>/<alpha>/<offset>. At
%   negative offsets (low PD) the H0 integral is replicated with a second
%   scrambling and a different screening seed; this removes a bias of the search
%   estimate. N5/G2 at -6 dB gets one extra Sobol level.
    point = cfg;
    point.case_ids = {scenario.scenario};
    point.alphas = scenario.alpha;
    point.mode = 'scnr';
    point.factors = 1;
    point.methods = {'DE'};
    point.save_result = true;
    point.strongest_scnr_dB = scenario.scnr_ref_db;
    point.output_dir = fullfile(cfg.output_dir,'points',scenario.scenario, ...
        alpha_folder(scenario.alpha),sprintf('offset_%+.17g_dB',offset));
    point.model.fusion.replicate_null = offset < 0;
    if offset < 0
        point.model.fusion.screening_seed = 913;
    end
    if strcmpi(scenario.structure,'G2') && scenario.n == 5 && offset == -6 && ~cfg.smoke
        point.model.fusion.null_power = max(point.model.fusion.null_power,12);
        point.model.fusion.signal_power = max(point.model.fusion.signal_power,12);
    end
end

function [baseline,commonNP] = g1_references(cfg,scenario)
%G1_REFERENCES CT+K/N and CT+NP of a G1 case at the shifted SCNR.
%   Same protocol as the baseline stage (calibrate_baselines with the
%   Gauss-Hermite integration of the equicorrelated copula), repeated at every SCNR.
    check = cfg.check_options;
    check.group = scenario.structure;
    check.alpha_work = cfg.alpha_work_factor*scenario.alpha;
    [L,F] = design_model('prepare',scenario,1,cfg.model);
    options = struct('case_name',scenario.scenario,'count_only',false,'smoke',cfg.smoke, ...
        'check_options',check,'alpha_work',check.alpha_work);
    reference = calibrate_baselines(L,F,scenario.R0,scenario.R1,scenario.alpha,options);
    baseline = reference.counting;
    commonNP = reference.common_np;
end

function [reference,verify] = counting_calibration(cfg,scenario)
%COUNTING_CALIBRATION Common threshold of every K/N rule of a G2 case, once per case.
%   The thresholds depend on H0 only, which an SCNR shift does not change. The
%   result is cached in <output_dir>/counting_calibration and recomputed if the
%   cached settings differ.
    verify = cfg.check_options;
    verify.group = scenario.structure;
    verify.alpha_work = cfg.alpha_work_factor*scenario.alpha;
    if ~isfield(verify,'check_budget') || isempty(verify.check_budget)
        verify.check_budget = 24000;
        if cfg.smoke, verify.check_budget = 1024; end
    end
    if ~isfield(verify,'shift_count') || isempty(verify.shift_count)
        verify.shift_count = 8;
        if cfg.smoke, verify.shift_count = 4; end
    end
    if ~isfield(verify,'seed_offset') || isempty(verify.seed_offset)
        verify.seed_offset = 0;
    end
    calibration = struct('case_name',scenario.scenario,'count_only',true, ...
        'smoke',cfg.smoke,'check_options',verify,'alpha_work',verify.alpha_work);
    signature = struct('scenario',scenario,'model',cfg.model,'options',calibration);
    folder = fullfile(cfg.output_dir,'counting_calibration',scenario.scenario, ...
        alpha_folder(scenario.alpha));
    file = fullfile(folder,'counting.mat');
    if cfg.resume && isfile(file)
        prior = load(file,'signature','reference');
        if isequaln(prior.signature,signature)
            reference = prior.reference;
            fprintf('Reused %s K/N calibration at alpha %.0e.\n',scenario.scenario,scenario.alpha);
            return
        end
        fprintf('Settings of the saved K/N calibration differ; recalibrating.\n');
    end

    fprintf('Calibrating %s K/N thresholds once at alpha %.0e.\n',scenario.scenario,scenario.alpha);
    settings = cfg.model;
    settings.local.gridSize = 3;      % only direct marginal evaluations are needed
    [local,model] = design_model('prepare',scenario,1,settings);
    reference = calibrate_baselines(local,model,scenario.R0,scenario.R1, ...
        scenario.alpha,calibration);
    mkdir_if_needed(folder);
    temporary = [tempname(folder) '.mat'];
    save(temporary,'signature','reference','-v7');
    [ok,msg] = movefile(temporary,file,'f');
    assert(ok,'%s',msg);
end

function [best,commonNP] = g2_references(cfg,scenario,offset,reference,verify)
%G2_REFERENCES CT+K/N and CT+NP of a G2 case at the shifted SCNR.
%   R0, the local H0 distributions and the counting rules of the calibrated K
%   do not change with the SCNR; only their PD does. At offset 0 the nominal
%   calibration is used as it is. Otherwise every feasible K/N rule is
%   re-evaluated at the shifted H1 (two independent shifted-Sobol replicates)
%   and the one with the largest PD is CT+K/N.
    best = reference.counting;
    settings = cfg.model;
    settings.local.gridSize = 3;
    [local,model] = design_model('prepare',scenario,1,settings);
    candidates = reference.counting_candidates;
    accepted = [candidates.valid] & [candidates.pfa_guard] <= scenario.alpha;
    candidates = candidates(accepted);
    assert(~isempty(candidates),'No feasible calibrated K/N rule for %s.',scenario.scenario);
    if offset ~= 0
        for k = 1:numel(candidates)
            original = candidates(k);
            rule = paper_rule_prefixes(original.delta,scenario.n);
            [~,q] = local.adaptive(repmat(original.lambda_common,1,scenario.n));
            [a,aError] = paper_fixed_probability(q,scenario.R1,rule, ...
                verify.check_budget,7529+verify.seed_offset,verify.shift_count);
            [b,bError] = paper_fixed_probability(q,scenario.R1,rule, ...
                verify.check_budget,1237+verify.seed_offset,verify.shift_count);
            candidates(k).pd = (a+b)/2;
            candidates(k).pd_local = q(:);
            candidates(k).pd_replicates = [a,b];
            candidates(k).pd_error = max([aError,bError,abs(a-b)]);
        end
        [~,order] = sort([candidates.pd],'descend');
        best = candidates(order(1));
    end
    commonNP = common_np_reference(cfg,scenario,local,model,candidates);
end

function result = common_np_reference(cfg,scenario,local,model,candidates)
%COMMON_NP_REFERENCE Common-threshold NP design at the current SCNR.
%   Mirrors the CT+NP procedure of calibrate_baselines (scalar screen,
%   local refinement of the best peaks, independent endpoint check) and
%   the endpoint protocol applied to the DE designs in run_main_experiment.
    n = scenario.n;
    alpha = scenario.alpha;
    assert(strcmpi(scenario.structure,'G2'),'common_np_reference supports G2 scenarios only.');
    check = cfg.check_options;
    check.group = scenario.structure;
    check.alpha_work = cfg.alpha_work_factor*alpha;
    work = check.alpha_work;

    knLambda = [candidates.lambda_common];
    [~,knOrder] = sort([candidates.pd],'descend');
    knLambda = knLambda(knOrder);
    centers = [median(local.invert(scenario.nominal_common_np_logits)),knLambda];
    low = 0.5*min(centers);
    high = 1.5*max(centers);
    grid = unique([exp(linspace(log(low),log(high),180)),centers]);
    scores = zeros(1,numel(grid));
    for first = 1:8:numel(grid)
        idx = first:min(first+7,numel(grid));
        [p,q] = local.gauss(repmat(reshape(grid(idx),[],1),1,n));
        scores(idx) = fusion('score',model,p,q,work);
    end
    peaks = select_peaks(grid,scores,6);
    lambdas = knLambda(1:min(numel(knLambda),3));
    for idx = peaks
        lo = grid(max(1,idx-2));
        hi = grid(min(numel(grid),idx+2));
        refined = fminbnd(@(x) -score_one(x),lo,hi, ...
            optimset('TolX',8e-6,'Display','off','MaxFunEvals',80));
        lambdas = [lambdas,grid(idx),refined]; %#ok<AGROW>
    end
    lambdas = [lambdas,knLambda(1)*[0.8 0.9 0.97 1.03 1.1 1.25 1.5]];
    lambdas = unique(lambdas,'stable');
    trials = verify_np(lambdas);
    feasible = verified_order(trials);
    if ~isempty(feasible)
        best = trials(feasible(1)).lambda_common;
        extraLambdas = setdiff(best*[0.955 0.985 0.994 1.006 1.015 1.045],lambdas,'stable');
        trials = [trials,verify_np(extraLambdas)];
        feasible = verified_order(trials);
    end
    if isempty(feasible)
        warning('Run_Paper:SCNRNoFeasibleNP', ...
            'No CT+NP design passed the check for %s at offset point.',scenario.scenario);
        result = struct('pd',NaN,'pfa',NaN,'pfa_guard',NaN,'valid',false, ...
            'lambda_common',NaN);
    else
        result = trials(feasible(1));
    end
    fprintf('CT+NP: lambda=%.7g, PD=%.8g, valid=%d\n', ...
        result.lambda_common,result.pd,result.valid);

    function value = score_one(x)
        [p0,q0] = local.gauss(repmat(x,1,n));
        value = fusion('score',model,p0,q0,work);
    end

    function rows = verify_np(values)
        cells = cell(1,numel(values));
        for j = 1:numel(values)
            thresholds = repmat(values(j),1,n);
            c = design_model('evaluate_threshold',thresholds,scenario,local,check);
            if ~c.valid
                tight = check;
                tight.fit_budget = 4096;
                tight.check_budget = 96000;
                c = design_model('evaluate_threshold',thresholds,scenario,local,tight);
            end
            c.lambda_common = values(j);
            cells{j} = struct('pd',c.pd,'pfa',c.pfa,'pfa_guard',c.pfa_guard, ...
                'valid',logical(c.valid),'lambda_common',values(j));
        end
        rows = [cells{:}];
        if isempty(cells)
            rows = struct('pd',{},'pfa',{},'pfa_guard',{},'valid',{},'lambda_common',{});
        end
    end
end

function order = verified_order(rows)
    if isempty(rows)
        order = [];
        return
    end
    flags = [rows.valid] & isfinite([rows.pd]) & isfinite([rows.pfa_guard]);
    order = find(flags);
    [~,sorted] = sort([rows(order).pd],'descend');
    order = order(sorted);
end

function indexes = select_peaks(grid,scores,maxPeaks)
    extrema = find(scores(2:end-1) >= scores(1:end-2) & ...
        scores(2:end-1) >= scores(3:end)) + 1;
    [~,best] = max(scores);
    eligible = unique([extrema,best]);
    [~,order] = sort(scores(eligible),'descend');
    indexes = [];
    for idx = eligible(order)
        if all(abs(grid(idx)-grid(indexes)) >= max(0.4,0.02*grid(idx)))
            indexes(end+1) = idx; %#ok<AGROW>
            if numel(indexes) == maxPeaks
                break
            end
        end
    end
end

function folder = alpha_folder(alpha)
    folder = sprintf('alpha_%.17g',alpha);
end

function mkdir_if_needed(path)
    if ~isfolder(path)
        [ok,msg] = mkdir(path);
        assert(ok,'%s',msg);
    end
end
