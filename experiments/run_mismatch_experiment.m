function output = run_mismatch_experiment(cfg)
%RUN_MISMATCH_EXPERIMENT Figure 6: PD of fixed designs when the actual SCNR differs from the design SCNR.
%   For every scenario of cfg.mismatch_cases (alpha0, operating point of Run_Paper('pd08')):
%     DE+NP   cfg.mismatch_seeds independent DE runs (design at the operating point),
%     CT+K/N  common-threshold counting rule and CT+NP common-threshold NP rule
%             (cached_references).
%   The designs (thresholds and fusion rule) are kept unchanged and the SCNR of all stations
%   is shifted by cfg.mismatch_db; the SCNR differences between stations, the shape
%   parameters and the correlation matrices are fixed. PFA does not depend on the SCNR, so only PD is
%   re-evaluated, by the independent check paper_postcheck. Output: mismatch.csv with, for every
%   scenario, scheme and shift, the mean, standard deviation, minimum and maximum of PD
%   over the designs of the scheme.
%
%   Acceptance check (version 1.0.1). The common-threshold references of the G1 scenarios are
%   calibrated with the deterministic G1 check of calibrate_baselines, whereas this stage checks
%   every design with paper_postcheck. Before the SCNR is shifted, every design is therefore
%   checked with paper_postcheck at the design SCNR. If a common-threshold design does not meet
%   the acceptance criterion PFA guard <= alpha0 there, its common threshold is raised to the
%   smallest value that meets it (bisection), and this design is used at every shift. A DE+NP
%   design that does not meet the criterion stops the stage. The original and the used
%   thresholds and guards are written to mismatch_designs.csv.

    destination = cfg.output_dir;
    if ~isfolder(destination), mkdir(destination); end
    alpha0 = cfg.alpha0;
    shifts = cfg.mismatch_db(:).';
    names = {'scenario','alpha','design_scnr_max_db','shift_db','scheme','n_designs', ...
        'pd_mean','pd_sd','pd_min','pd_max','pfa_guard_over_alpha_max','all_valid'};
    rows = cell(0,numel(names));
    designNames = {'scenario','alpha','scheme','design','lambda_common_original', ...
        'lambda_common_used','threshold_increase_percent','pfa_guard_over_alpha_original', ...
        'pfa_guard_over_alpha_used','adjusted'};
    designRows = cell(0,numel(designNames));
    localOptions = cfg.model.local;
    localOptions.gridSize = 3;          % only the direct adaptive tails are needed
    for caseIdx = 1:numel(cfg.case_ids)
        name = cfg.case_ids{caseIdx};
        s = apply_operating_point(scenario_gaussian_pair(cfg.config_file,name,alpha0),cfg);
        designMax = s.scnr_ref_db+max(s.offsets_db);
        verify = cfg.check_options;
        verify.group = s.structure;
        verify.alpha_work = cfg.alpha_work_factor*alpha0;
        if cfg.smoke
            if ~isfield(verify,'fit_budget'), verify.fit_budget = 1024; end
            if ~isfield(verify,'check_budget'), verify.check_budget = 4096; end
        end
        fprintf('\n=== Mismatch: %s, design SCNR of the strongest station %.2f dB ===\n',name,designMax);

        search = cfg;
        search.case_ids = {name};
        search.alphas = alpha0;
        search.methods = {'DE'};
        search.seeds = cfg.mismatch_seeds;
        search.output_dir = fullfile(destination,'designs',name);
        if ~isfolder(search.output_dir), mkdir(search.output_dir); end
        [~,records] = run_main_experiment(search);
        reference = cached_references(cfg,s);
        designs = collect_designs(s,records,reference);
        [designs,checkRows] = enforce_acceptance(name,s,designs,localOptions,alpha0,verify);
        designRows = [designRows; checkRows]; %#ok<AGROW>
        write_results_csv(fullfile(destination,'mismatch_designs.csv'),designNames,designRows);
        schemes = unique({designs.scheme},'stable');

        for shift = shifts
            t = s;
            t.scnr_ref_db = s.scnr_ref_db+shift;
            t.scnr = 10.^((t.scnr_ref_db+t.offsets_db(:).')/10);
            local = local_detection(t.nu,t.scnr,t.cnr_linear,localOptions);
            for k = 1:numel(schemes)
                members = designs(strcmp({designs.scheme},schemes{k}));
                values = zeros(1,numel(members));
                guards = zeros(1,numel(members));
                valid = false(1,numel(members));
                for j = 1:numel(members)
                    [p,q] = local.adaptive(members(j).lambda);
                    result = paper_postcheck(p,q,s.R0,s.R1,alpha0,verify,members(j).delta);
                    values(j) = result.pd;
                    guards(j) = result.pfa_guard;
                    valid(j) = result.valid;
                end
                spread = NaN;
                if numel(values) > 1, spread = std(values,0); end
                rows(end+1,:) = {name,alpha0,designMax,shift,schemes{k},numel(values), ...
                    mean(values),spread,min(values),max(values),max(guards)/alpha0, ...
                    double(all(valid))}; %#ok<AGROW>
                fprintf('%s shift %+5.1f dB  %-7s PD %.4f (%d design(s))\n', ...
                    name,shift,schemes{k},mean(values),numel(values));
            end
        end
        write_results_csv(fullfile(destination,'mismatch.csv'),names,rows);
    end
    output = struct('output_dir',destination,'csv_file',fullfile(destination,'mismatch.csv'), ...
        'n_rows',size(rows,1));
end

function [designs,rows] = enforce_acceptance(name,s,designs,localOptions,alpha0,verify)
%ENFORCE_ACCEPTANCE Check every design with paper_postcheck at the design SCNR.
%   PFA does not depend on the SCNR, so a design that passes here passes at every shift.
%   A common-threshold design that fails gets the smallest common threshold that passes.
    local = local_detection(s.nu,s.scnr,s.cnr_linear,localOptions);
    rows = cell(numel(designs),10);
    for j = 1:numel(designs)
        d = designs(j);
        guard0 = design_guard(local,s,alpha0,verify,d.lambda,d.delta);
        isCommon = ~strcmp(d.scheme,'DE+NP');
        lambda0 = NaN;
        used = NaN;
        guard1 = guard0;
        if isCommon
            lambda0 = d.lambda(1);
            used = lambda0;
        end
        adjusted = false;
        if guard0 > alpha0
            if ~isCommon
                error('run_mismatch_experiment:DesignCheck', ...
                    '%s: a DE+NP design does not pass the check (guard/alpha %.6f).', ...
                    name,guard0/alpha0);
            end
            [used,guard1] = raise_common_threshold(local,s,alpha0,verify,lambda0,d.delta);
            designs(j).lambda = repmat(used,1,s.n);
            adjusted = true;
            fprintf(['%s %s: guard/alpha %.6f at the calibrated threshold %.9g; ', ...
                'threshold raised by %.4f %% to %.9g, guard/alpha %.6f.\n'], ...
                name,d.scheme,guard0/alpha0,lambda0,100*(used/lambda0-1),used,guard1/alpha0);
        end
        rows(j,:) = {name,alpha0,d.scheme,j,lambda0,used,100*(used/lambda0-1), ...
            guard0/alpha0,guard1/alpha0,double(adjusted)};
    end
end

function [lambda,guard] = raise_common_threshold(local,s,alpha0,verify,lambda0,delta)
%RAISE_COMMON_THRESHOLD Smallest common threshold above lambda0 whose check passes.
    low = lambda0;
    step = 1e-4;
    high = NaN;
    for i = 1:30
        trial = lambda0*(1+step);
        if design_guard(local,s,alpha0,verify,repmat(trial,1,s.n),delta) <= alpha0
            high = trial;
            break
        end
        low = trial;
        step = 2*step;
    end
    assert(isfinite(high),'run_mismatch_experiment:Threshold', ...
        'No common threshold that passes the check was found for %s.',s.scenario);
    for i = 1:40
        if high-low <= 1e-8*high
            break
        end
        mid = 0.5*(low+high);
        if design_guard(local,s,alpha0,verify,repmat(mid,1,s.n),delta) <= alpha0
            high = mid;
        else
            low = mid;
        end
    end
    lambda = high;
    guard = design_guard(local,s,alpha0,verify,repmat(lambda,1,s.n),delta);
end

function guard = design_guard(local,s,alpha0,verify,lambda,delta)
%DESIGN_GUARD PFA guard of a fixed design (thresholds and fusion rule) by paper_postcheck.
    [p,q] = local.adaptive(lambda);
    result = paper_postcheck(p,q,s.R0,s.R1,alpha0,verify,delta);
    guard = result.pfa_guard;
end

function designs = collect_designs(s,records,reference)
%COLLECT_DESIGNS Thresholds and fusion rules of the designs of one scenario.
    designs = struct('scheme',{},'lambda',{},'delta',{});
    assert(~isempty(records),'Run_Paper:MismatchDesigns','No DE designs for %s.',s.scenario);
    for i = 1:numel(records)
        c = records(i).checked(end);
        designs(end+1) = struct('scheme','DE+NP','lambda',c.lambda(:).','delta',c.delta(:)); %#ok<AGROW>
    end
    designs(end+1) = struct('scheme','CT+K/N','lambda',repmat(reference.counting.lambda_common,1,s.n), ...
        'delta',reference.counting.delta(:));
    designs(end+1) = struct('scheme','CT+NP','lambda',repmat(reference.common_np.lambda_common,1,s.n), ...
        'delta',reference.common_np.delta(:));
end
