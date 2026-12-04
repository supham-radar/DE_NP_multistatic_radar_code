function output = run_audit(solverDir,outputDir,configFile)
%RUN_AUDIT Re-check selected final designs of the solver study with fresh integration points.
%   OUTPUT = RUN_AUDIT(SOLVERDIR,OUTPUTDIR,CONFIGFILE) reads the saved runs of Run_Paper('solvers')
%   and, for every scenario, false-alarm level and solver, picks the run with the largest
%   difference between the checked PD of its two integration halves, plus the run with the smallest
%   margin of the false-alarm guard. The fusion rule of these designs is kept and PD and
%   PFA are integrated again with new scrambling seeds and a larger point budget.
%   Output: endpoint_audit.csv and audit_summary.csv.

    files = [dir(fullfile(solverDir,'*','alpha_*','runs','*','a*','factor*','*.mat')); ...
             dir(fullfile(solverDir,'*','alpha_*','pbpo','runs','*','a*','factor*','*.mat'))];
    assert(~isempty(files),'Run_Paper:AuditNoRuns','No saved runs in %s. Run the solver study first.',solverDir);
    records = cell(1,numel(files));
    for k = 1:numel(files)
        item = load(fullfile(files(k).folder,files(k).name),'record');
        records{k} = item.record;
    end
    records = [records{:}];
    s = [records.settings];
    final = arrayfun(@(r) r.checked(end),records);
    candidates = [];
    for scenario = unique({s.scenario},'stable')
        for alpha = unique([s.alpha])
            for method = unique({s.method},'stable')
                match = find(strcmp({s.scenario},scenario{1}) & ...
                    abs([s.alpha]-alpha) <= 1e-12*alpha & strcmp({s.method},method{1}));
                if isempty(match), continue; end
                [~,i] = max([final(match).pd_error]);
                candidates(end+1) = match(i); %#ok<AGROW>
            end
        end
    end
    [~,i] = max(([final.pfa_guard]-[final.pfa])./[s.alpha]);
    candidates(end+1) = i;
    candidates = unique(candidates,'stable');
    rows = cell(numel(candidates),13);
    for k = 1:numel(candidates)
        i = candidates(k);
        a = s(i);
        b = final(i);
        model = scenario_gaussian_pair(configFile,a.scenario,a.alpha);
        opts = struct('group',model.structure,'check_budget',96000, ...
            'seed_offset',700001+10007*k);
        checked = paper_postcheck(b.local_pfa,b.local_pd,model.R0,model.R1, ...
            a.alpha,opts,b.delta);
        rows(k,:) = {a.scenario,a.alpha,a.method,a.seed,b.pd,checked.pd, ...
            checked.pd-b.pd,b.pfa,checked.pfa,checked.pfa-b.pfa, ...
            checked.pfa_guard,checked.pd_error,double(checked.valid)};
        fprintf('Audit %s alpha %.0e %s seed %d: change of PD %+.3g, pass %d\n', ...
            a.scenario,a.alpha,a.method,a.seed,checked.pd-b.pd,checked.valid);
    end
    if ~exist(outputDir,'dir'), mkdir(outputDir); end
    write_results_csv(fullfile(outputDir,'endpoint_audit.csv'), ...
        {'scenario','alpha','method','seed','archived_pd','audit_pd','pd_change', ...
         'archived_pfa','audit_pfa','pfa_change','audit_pfa_guard','audit_pd_error','valid'},rows);
    changes = cell2mat(rows(:,7));
    valid = cell2mat(rows(:,13));
    write_results_csv(fullfile(outputDir,'audit_summary.csv'), ...
        {'n_audited','n_valid','max_abs_pd_change','max_pfa_guard_over_alpha'}, ...
        {size(rows,1),sum(valid),max(abs(changes)), ...
         max(cell2mat(rows(:,11))./cell2mat(rows(:,2)))});
    output = struct('output_dir',outputDir,'n_audited',size(rows,1),'n_accepted',sum(valid));
end
