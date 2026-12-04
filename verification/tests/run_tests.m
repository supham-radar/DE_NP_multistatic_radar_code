function report = run_tests(cfg)
%RUN_TESTS Deterministic checks of the detector, copulas and fusion rules.

    if nargin < 1 || isempty(cfg)
        cfg = Config_Paper();
    end

    fprintf('Running publication-code tests...\n');
    file = cfg.config_file;
    report.local = check_local(file);
    report.copula_pair = check_copula_pair(file);
    report.np = check_np();
    report.postcheck = check_fixed_rule();
    report.operating_point = check_operating_point(cfg);
    report.pair_list = check_pair_list(cfg);
    report.secant = check_secant();
    report.sweep = check_sweep_crossings();
    report.random_scenario = check_random_scenario(cfg);
    report.solvers = check_solvers(cfg);
    fprintf('All publication-code tests passed.\n');
end

function passed = check_local(file)
    s = scenario_gaussian_pair(file, 'N5_G1', 1e-6);
    L = local_detection(s.nu,s.scnr,s.cnr_linear);
    x = [-15,-13,-11,-9,-7];
    [p,q] = L.search(x);
    lambda = L.invert(x);
    assert(all(isfinite(lambda) & lambda > 0), 'Expected finite positive thresholds.');
    [exactP,exactQ] = L.adaptive(lambda);
    assert(max(abs(p-exactP)) < 1e-9, 'Local false alarms failed the inversion check.');
    assert(max(abs(q-exactQ)) < 5e-7, 'ROC interpolation failed the adaptive check.');
    passed = true;
end

function passed = check_copula_pair(file)
    cases = {'N5_G1','N5_G2','N10_G1'};
    options = struct('null_power',7,'signal_power',7);
    for k = 1:numel(cases)
        s = scenario_gaussian_pair(file,cases{k},1e-6);
        F = fusion('prepare',s.R0,s.R1,s.structure,options);
        p = linspace(0.1,0.3,s.n);
        [m0,m1] = fusion('pair',F,p,p);
        assert(isequal(size(m0),[1,2^s.n]) && isequal(size(m0),size(m1)), ...
            'Unexpected decision-word count.');
        assert(all(isfinite([m0,m1])) && min([m0,m1]) >= 0 && ...
            max(abs([sum(m0),sum(m1)]-1)) < 1e-10, 'Invalid word probabilities.');
        assert(norm(m0-m1,1) > 1e-4, 'The two hypothesis copulas produced the same PMF.');
        if strcmp(s.structure,'G1')
            assert(max(abs(m0*double(F.words)-p)) < 1e-10 && ...
                max(abs(m1*double(F.words)-p)) < 1e-10, 'Incorrect Gaussian marginals.');
        end
    end
    passed = true;
end

function passed = check_np()
    F = fusion('prepare',eye(2),eye(2),'G1',struct());
    [m0,m1] = fusion('pair',F,[0.1,0.3],[0.4,0.6]);
    assert(max(abs(m0-[0.63,0.27,0.07,0.03])) < 1e-14 && ...
        max(abs(m1-[0.24,0.36,0.16,0.24])) < 1e-14, 'Independent limit mismatch.');
    [pd,delta,pfa] = fusion('np',m0,m1,0.05);
    assert(max(abs(delta-[0,0,2/7,1])) < 1e-14 && ...
        abs(pd-(0.24+0.16*2/7)) < 1e-14 && abs(pfa-0.05) < 1e-14, ...
        'Incorrect randomized NP rule.');
    passed = true;
end

function passed = check_fixed_rule()
    p = [0.04,0.3];
    q = [0.4,0.6];
    R0 = [1,0.2;0.2,1];
    R1 = [1,0.5;0.5,1];
    delta = [0,0,1,1];
    state = rng;
    result = paper_postcheck(p,q,R0,R1,0.05,struct('check_budget',64),delta);
    assert(isequal(state,rng), 'Postcheck changed the caller random stream.');
    assert(result.valid && result.prefix_count == 1 && ...
        abs(result.pfa-p(1)) < 1e-14 && abs(result.pd-q(1)) < 1e-14, ...
        'Fixed rule did not reproduce the first-station decision.');
    passed = true;
end

function passed = check_operating_point(cfg)
    s = scenario_gaussian_pair(cfg.config_file,'N5_G2',1e-6);
    same = apply_operating_point(s,struct());
    assert(isequal(same.scnr,s.scnr), 'Without an operating point the SCNR must not change.');
    table_in = table({'N5_G2';'N10_G2'},[1e-6;1e-6],[s.scnr_ref_db-2;0], ...
        'VariableNames',{'scenario','alpha','scnr_ref_db'});
    moved = apply_operating_point(s,struct('operating_points',table_in,'operating_file','test'));
    assert(abs(moved.scnr_ref_db-(s.scnr_ref_db-2)) < 1e-12 && ...
        max(abs(10*log10(moved.scnr./s.scnr)+2)) < 1e-9, ...
        'The operating point must shift all stations by the same amount.');
    explicit = apply_operating_point(s,struct('operating_points',table_in, ...
        'operating_file','test','strongest_scnr_dB',-5));
    assert(explicit.scnr_ref_db == -5, 'An explicit SCNR must take priority.');
    passed = true;
end

function passed = check_pair_list(cfg)
    pairs = pair_list(cfg);
    assert(size(pairs,1) == 7, 'Table 1 has seven configurations.');
    one = cfg;
    one.case_ids = {'N5_G1'};
    one.alphas = 1e-6;
    pairs = pair_list(one);
    assert(size(pairs,1) == 1 && strcmp(pairs{1,1},'N5_G1') && pairs{1,2} == 1e-6, ...
        'pair_list did not apply the selection.');
    passed = true;
end

function passed = check_secant()
    f = @(x) 1./(1 + exp(-0.6*(x - 5)));
    points = secant_logit(f,0,0.8,1e-6,20,0.5);
    expected = 5 + log(0.8/0.2)/0.6;
    assert(abs(points(end,1) - expected) < 1e-3 && abs(points(end,2) - 0.8) <= 1e-6, ...
        'The secant search did not find the crossing.');
    passed = true;
end

function passed = check_sweep_crossings()
    x = (-6:2:12).';
    ramp = @(z) min(max(z/10,0),1);      % PD = 0.80 at z = 8, exactly linear between grid points
    names = {'N5_G1','N5_G2','N10_G1'};
    counts = [5 5 10];
    for k = 1:3
        shift = 0.5*k;
        block = table(repmat(names(k),numel(x),1),repmat(counts(k),numel(x),1),x, ...
            ramp(x-(-1+shift)),ramp(x-(1+shift)),ramp(x-shift),repmat(2,numel(x),1), ...
            'VariableNames',{'scenario','n','scnr_max_db','de_pd_mean','counting_pd', ...
            'ctnp_pd','counting_k'});
        if k == 1, rows = block; else, rows = [rows;block]; end %#ok<AGROW>
    end
    c = sweep_crossings(rows,0.8);
    assert(height(c) == 3 && all(abs(c.delta1_dB+c.delta2_dB-c.delta_total_dB) < 1e-9), ...
        'The SCNR savings must add up.');
    assert(all(abs(c.scnr_CT_KN_dB-(9+0.5*(1:3).')) < 1e-9) && ...
        all(abs(c.delta1_dB-1) < 1e-9) && all(abs(c.delta2_dB-1) < 1e-9), ...
        'The crossing of PD = 0.80 is incorrect.');
    passed = true;
end

function passed = check_random_scenario(cfg)
    state = rng;
    [s,meta] = random_g1_scenario(5,12345,cfg);
    assert(isequal(state,rng), 'The random scenario changed the caller random stream.');
    again = random_g1_scenario(5,12345,cfg);
    assert(isequal(s.nu,again.nu) && isequal(s.R0,again.R0), 'The random scenario is not reproducible.');
    r = cfg.random;
    assert(all(s.nu >= r.nu_range(1) & s.nu <= r.nu_range(2)) && max(s.offsets_db) == 0 && ...
        min(s.offsets_db) >= -r.spread_max_db - 1e-12 && ...
        meta.rho1 >= r.rho1_min && meta.rho1 <= meta.rho0 && ...
        meta.rho0 >= r.rho0_range(1) && meta.rho0 <= r.rho0_range(2), ...
        'The random scenario is outside the prescribed ranges.');
    assert(all(eig(s.R0) > 0) && all(eig(s.R1) > 0) && isequal(size(s.R0),[5 5]), ...
        'The random correlation matrices must be positive definite.');
    passed = true;
end

function passed = check_solvers(cfg)
    target = [3 -2 5];
    objective = @(X) -sum((X - repmat(target,size(X,1),1)).^2,2);
    X0 = initial_population(3,1,cfg);
    out = cmaes_ipop(X0,objective,40,1,cfg);
    assert(out.nfe == size(X0,1)*41 && out.score > -0.1 && numel(out.history) == 41 && ...
        all(diff(out.history) >= 0), 'CMA-ES did not respect the budget or did not converge.');
    out = pbpo_line_search([0 0 0],objective,size(X0,1)*41,size(X0,1),cfg);
    assert(out.nfe <= size(X0,1)*41 && out.score > -1e-9 && numel(out.history) == 41, ...
        'PBPO did not find the optimum on its grid.');
    counter = eval_budget(@(X) sum(X,2),5,2);
    values = counter.evaluate((1:10).');
    assert(counter.count == 5 && all(isinf(values(6:end))) && counter.best == 5, ...
        'The evaluation counter must stop at its limit.');
    passed = true;
end
