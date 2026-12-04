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

    destination = cfg.output_dir;
    if ~isfolder(destination), mkdir(destination); end
    alpha0 = cfg.alpha0;
    shifts = cfg.mismatch_db(:).';
    names = {'scenario','alpha','design_scnr_max_db','shift_db','scheme','n_designs', ...
        'pd_mean','pd_sd','pd_min','pd_max','pfa_guard_over_alpha_max','all_valid'};
    rows = cell(0,numel(names));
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
