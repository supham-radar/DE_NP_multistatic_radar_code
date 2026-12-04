function output = run_random_experiment(cfg)
%RUN_RANDOM_EXPERIMENT Figure 5: SCNR needed at PD = 0.80 over random G1 scenarios.
%   For every number of stations in cfg.random.n_stations and cfg.random.n_scenarios random G1
%   scenarios (random_g1_scenario), the strongest-station SCNR needed for PD = 0.80 is found for
%       CT+NP    common threshold with the randomized NP rule (search-level PD),
%       CT+K/N   common threshold with the best K (search-level PD),
%       DE+NP    one DE run (seed cfg.random.de_seed, independently checked PD),
%   by secant steps in logit(PD) over the SCNR. The savings are
%       delta1 = s(CT+K/N) - s(CT+NP),  delta2 = s(CT+NP) - s(DE+NP),  delta_tot = delta1 + delta2.
%   For DE+NP the SCNR is taken by interpolating logit(PD) between the two trials that are closest
%   to 0.80. The local ROC tables are reused across the trials of a scenario. A finished scenario
%   is saved in <output_dir>/N<n>/scenario_<k>.mat and skipped when the stage is called again;
%   options scenario_first and scenario_last select a range (to split the work). Output:
%   random_N<n>.csv (one row per scenario).

    destination = cfg.output_dir;
    if ~isfolder(destination), mkdir(destination); end
    r = cfg.random;
    first = 1;
    last = r.n_scenarios;
    if isfield(cfg,'scenario_first') && ~isempty(cfg.scenario_first), first = cfg.scenario_first; end
    if isfield(cfg,'scenario_last') && ~isempty(cfg.scenario_last), last = cfg.scenario_last; end
    csvFiles = {};
    for n = r.n_stations(:).'
        folder = fullfile(destination,sprintf('N%d',n));
        if ~isfolder(folder), mkdir(folder); end
        for k = first:last
            file = fullfile(folder,sprintf('scenario_%04d.mat',k));
            if cfg.resume && isfile(file)
                fprintf('Reused N=%d scenario %d.\n',n,k);
                continue
            end
            started = tic;
            try
                row = one_scenario(cfg,n,k);
            catch err
                warning('Run_Paper:RandomScenario','N=%d scenario %d failed: %s',n,k,err.message);
                row = failed_row(cfg,n,k,err.message);
            end
            row.seconds = toc(started);
            save(file,'row','-v7');
            fprintf('N=%d scenario %d/%d: ok %d, delta1 %.3f, delta2 %.3f dB (%.0f s)\n', ...
                n,k,r.n_scenarios,row.ok,row.delta1,row.delta2,row.seconds);
        end
        csvFiles{end+1} = write_csv(destination,folder,n); %#ok<AGROW>
    end
    output = struct('output_dir',destination,'csv_files',{csvFiles});
end

function row = one_scenario(cfg,n,k)
    r = cfg.random;
    seed = r.seed_base + 1000*n + k;
    [s,meta] = random_g1_scenario(n,seed,cfg);
    alpha = s.alpha;
    work = cfg.alpha_work_factor*alpha;
    F = fusion('prepare',s.R0,s.R1,'G1',cfg.model.fusion);
    tables = [];
    verify = cfg.check_options;
    verify.group = 'G1';
    verify.alpha_work = work;

    % thresholds of the K/N rules: they depend on H0 only
    L0 = local_at(s.scnr_ref_db);
    lambdaK = zeros(1,n);
    for K = 1:n
        delta = double(F.counts(:) >= K);
        lambdaK(K) = bisect_tail(@(lam) false_alarm(L0,lam,delta),work);
    end

    npTrials = secant_logit(@(ref) ctnp_pd(local_at(ref)),r.start_db,0.8,r.tol_np, ...
        r.max_np,0.5);
    sNP = npTrials(end,1);
    okNP = abs(npTrials(end,2)-0.8) <= r.tol_np;

    bestK = 0;
    knTrials = secant_logit(@(ref) kn_pd(local_at(ref)),sNP+2,0.8,r.tol_kn,r.max_kn,0.5);
    sKN = knTrials(end,1);
    okKN = abs(knTrials(end,2)-0.8) <= r.tol_kn;
    kAtCrossing = bestK;

    deTrials = secant_logit(@(ref) de_pd(ref),sNP-1,0.8,r.tol_de,r.max_de,0.5);
    [~,order] = sort(abs(lgt(deTrials(:,2))-lgt(0.8)));
    pp = deTrials(order(1:min(2,numel(order))),:);
    if size(pp,1) == 2 && pp(1,1) ~= pp(2,1)
        sDE = pp(1,1) + (lgt(0.8)-lgt(pp(1,2)))*(pp(2,1)-pp(1,1))/(lgt(pp(2,2))-lgt(pp(1,2)));
    else
        sDE = pp(1,1);
    end
    okDE = abs(pp(1,2)-0.8) <= 0.02;

    row = struct('idx',k,'n',n,'seed',seed,'rho0',meta.rho0,'rho1',meta.rho1, ...
        'spread_db',meta.spread_db,'nu',s.nu,'offsets_db',s.offsets_db, ...
        'nu_strongest',s.nu(find(s.offsets_db == max(s.offsets_db),1)), ...
        's_ctnp',sNP,'s_kn',sKN,'k_best',kAtCrossing,'s_de',sDE, ...
        'delta1',sKN-sNP,'delta2',sNP-sDE,'delta_tot',sKN-sDE, ...
        'ok_np',okNP,'ok_kn',okKN,'ok_de',okDE,'ok',okNP && okKN && okDE, ...
        'trials',[size(npTrials,1),size(knTrials,1),size(deTrials,1)], ...
        'seconds',0,'message','');

    function L = local_at(ref)
        scnr = 10.^((ref + s.offsets_db)/10);
        options = cfg.model.local;
        if ~isempty(tables), options.tables = tables; end
        L = local_detection(s.nu,scnr,s.cnr_linear,options);
        tables = L.tables;
    end

    function value = false_alarm(L,lam,delta)
        [p0,~] = L.gauss(repmat(lam,1,n));
        m0 = fusion('mass',F,p0,0);
        value = m0*delta;
    end

    function pd = kn_pd(L)
        values = zeros(1,n);
        for K0 = 1:n
            [~,q] = L.gauss(repmat(lambdaK(K0),1,n));
            m1 = fusion('mass',F,q,1);
            values(K0) = m1*double(F.counts(:) >= K0);
        end
        [pd,bestK] = max(values);
    end

    function pd = ctnp_pd(L)
        grid = exp(linspace(log(0.3),log(1e5),400));
        scores = zeros(1,numel(grid));
        for g0 = 1:100:numel(grid)
            idx = g0:min(g0+99,numel(grid));
            [p,q] = L.gauss(repmat(grid(idx).',1,n));
            scores(idx) = fusion('score',F,p,q,work);
        end
        [best,i] = max(scores);
        lo = log(grid(max(1,i-2)));
        hi = log(grid(min(numel(grid),i+2)));
        t = fminbnd(@(x) -score_at(L,exp(x)),lo,hi,optimset('TolX',1e-9,'Display','off'));
        pd = max(best,score_at(L,exp(t)));
    end

    function value = score_at(L,lam)
        [p,q] = L.gauss(repmat(lam,1,n));
        value = fusion('score',F,p,q,work);
    end

    function pd = de_pd(ref)
        L = local_at(ref);
        X0 = initial_population(n,r.de_seed,cfg);
        objective = @(X) design_model('evaluate_population',X,L,F,work);
        run = de_rand_1_bin(X0,objective,cfg.generations,r.de_seed,cfg.generations,cfg);
        shifted = s;
        shifted.scnr_ref_db = ref;
        shifted.scnr = 10.^((ref + s.offsets_db)/10);
        check = design_model('evaluate_design',run.x,shifted,L,verify);
        pd = check.pd;
    end
end

function row = failed_row(cfg,n,k,message)
    r = cfg.random;
    seed = r.seed_base + 1000*n + k;
    [s,meta] = random_g1_scenario(n,seed,cfg);
    row = struct('idx',k,'n',n,'seed',seed,'rho0',meta.rho0,'rho1',meta.rho1, ...
        'spread_db',meta.spread_db,'nu',s.nu,'offsets_db',s.offsets_db, ...
        'nu_strongest',s.nu(find(s.offsets_db == max(s.offsets_db),1)), ...
        's_ctnp',NaN,'s_kn',NaN,'k_best',NaN,'s_de',NaN,'delta1',NaN,'delta2',NaN, ...
        'delta_tot',NaN,'ok_np',false,'ok_kn',false,'ok_de',false,'ok',false, ...
        'trials',[0 0 0],'seconds',0,'message',message);
end

function threshold = bisect_tail(probability,target)
%BISECT_TAIL Smallest threshold (to 2e-7 relative) with probability(threshold) <= target.
    right = 5;
    for i = 1:60
        if probability(right) <= target, break, end
        right = 2*right;
    end
    left = 0;
    for i = 1:60
        middle = 0.5*(left + right);
        if probability(middle) > target
            left = middle;
        else
            right = middle;
        end
        if right-left <= 2e-7*max(1,right), break, end
    end
    threshold = right;
end

function value = lgt(p)
    p = min(max(p,1e-6),1 - 1e-6);
    value = log(p./(1 - p));
end

function file = write_csv(destination,folder,n)
%WRITE_CSV Collect the saved scenarios of one station count in random_N<n>.csv.
    files = dir(fullfile(folder,'scenario_*.mat'));
    names = {'scenario_index','n','seed','ok','ok_np','ok_kn','ok_de','delta1_dB','delta2_dB', ...
        'delta_total_dB','s_kn_dB','s_np_dB','s_de_dB','k_best','rho0','rho1','spread_db', ...
        'nu_strongest','seconds'};
    for j = 1:n
        names{end+1} = sprintf('nu_%d',j); %#ok<AGROW>
    end
    for j = 1:n
        names{end+1} = sprintf('offset_db_%d',j); %#ok<AGROW>
    end
    rows = cell(numel(files),numel(names));
    for i = 1:numel(files)
        saved = load(fullfile(folder,files(i).name),'row');
        w = saved.row;
        rows(i,:) = [{w.idx,w.n,w.seed,double(w.ok),double(w.ok_np),double(w.ok_kn), ...
            double(w.ok_de),w.delta1,w.delta2,w.delta_tot,w.s_kn,w.s_ctnp,w.s_de, ...
            w.k_best,w.rho0,w.rho1,w.spread_db,w.nu_strongest,w.seconds}, ...
            num2cell(w.nu),num2cell(w.offsets_db)];
    end
    file = fullfile(destination,sprintf('random_N%d.csv',n));
    if ~isempty(rows)
        [~,order] = sort(cell2mat(rows(:,1)));
        write_results_csv(file,names,rows(order,:));
    end
end
