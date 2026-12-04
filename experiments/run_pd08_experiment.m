function output = run_pd08_experiment(cfg,options)
%RUN_PD08_EXPERIMENT Find the SCNR at which DE+NP reaches PD = cfg.pd08_target.
%   For every configuration of Table 1 (scenario, false-alarm level), a few DE runs (pilot seeds that
%   are not main seeds) are repeated at trial values of the strongest-station
%   SCNR until the independently checked mean PD is within cfg.pd08_tolerance
%   of the target. The result is operating_points.csv. The other modes read it
%   automatically, so that the solver comparison, the
%   baselines and the figures all refer to the same operating point.
%   Starting point: the DE crossing of <results_dir>/scnr/scnr.csv if the sweep
%   exists, otherwise a default offset from the nominal SCNR. Options: case_id, alpha.

    destination = cfg.output_dir;
    if ~isfolder(destination), mkdir(destination); end
    csvFile = fullfile(destination,'operating_points.csv');
    sweep = [];
    sweepFile = fullfile(cfg.results_dir,'scnr','scnr.csv');
    if isfile(sweepFile)
        sweep = readtable(sweepFile);
        fprintf('Starting points from the SCNR sweep %s\n',sweepFile);
    end
    names = {'scenario','alpha','scnr_ref_db','scnr_max_db','nominal_scnr_max_db', ...
        'offset_from_nominal_db','pilot_pd','pilot_seeds','target_pd','iterations','converged'};
    rows = cell(0,numel(names));
    pairs = pair_list(cfg);
    for pairIdx = 1:size(pairs,1)
        alpha = pairs{pairIdx,2};
        nominal = scenario_gaussian_pair(cfg.config_file,pairs{pairIdx,1},alpha);
        nominalMax = nominal.scnr_ref_db+max(nominal.offsets_db);
        start = initial_reference(cfg,nominal,alpha,sweep);
        fprintf('\n%s, alpha %.0e: calibrating PD = %.2f, start %.2f dB.\n', ...
            nominal.scenario,alpha,cfg.pd08_target,start);
        [ref,pd,iterations,converged] = calibrate_point(cfg,nominal.scenario,alpha,start);
        maxDb = ref+max(nominal.offsets_db);
        rows(end+1,:) = {nominal.scenario,alpha,ref,maxDb,nominalMax,maxDb-nominalMax, ...
            pd,numel(cfg.pd08_pilot_seeds),cfg.pd08_target,iterations,double(converged)}; %#ok<AGROW>
        write_results_csv(csvFile,names,rows);
        fprintf('%s, alpha %.0e: strongest-station SCNR %.2f dB (%+.2f dB from nominal), PD %.4f.\n', ...
            nominal.scenario,alpha,maxDb,maxDb-nominalMax,pd);
    end
    output = struct('output_dir',destination,'operating_file',csvFile, ...
        'n_points',size(rows,1),'n_converged',sum(cell2mat(rows(:,end))));
    fprintf('\nOperating points: %s\n',csvFile);
end

function start = initial_reference(cfg,nominal,alpha,sweep)
    nominalMax = nominal.scnr_ref_db+max(nominal.offsets_db);
    startMax = NaN;
    if ~isempty(sweep)
        pick = strcmp(cellstr(string(sweep.scenario)),nominal.scenario) & ...
            abs(sweep.alpha0-1e-6) <= 1e-12;
        group = sortrows(sweep(pick,:),'scnr_max_db');
        if height(group) >= 2
            startMax = crossing(group.scnr_max_db,group.de_pd_mean,cfg.pd08_target);
        end
    end
    if isnan(startMax)
        if strcmpi(nominal.structure,'G1')
            startMax = nominalMax-1.0;
        else
            startMax = nominalMax-3.5;
        end
    end
    % A smaller false-alarm limit needs more SCNR (about 0.6 dB per decade).
    startMax = startMax+0.6*log10(1e-6/alpha);
    start = startMax-max(nominal.offsets_db);
end

function [ref,pd,iterations,converged] = calibrate_point(cfg,caseName,alpha,start)
    target = cfg.pd08_target;
    tolerance = cfg.pd08_tolerance;
    slope = 0.5;                 % first guess of d logit(PD) / d SCNR, per dB
    refs = zeros(1,0);
    pds = zeros(1,0);
    ref = round(start,2);
    for iteration = 1:cfg.pd08_max_iterations
        value = pilot_de_pd(cfg,caseName,alpha,ref,'pilot');
        refs(end+1) = ref; %#ok<AGROW>
        pds(end+1) = value; %#ok<AGROW>
        fprintf('  pilot %d: reference %.2f dB, PD %.4f\n',iteration,ref,value);
        if abs(value-target) <= tolerance, break; end
        if numel(refs) >= 2
            ds = refs(end)-refs(end-1);
            dl = lgt(pds(end))-lgt(pds(end-1));
            if abs(ds) > 0.01 && dl/ds > 0.1
                slope = dl/ds;
            end
        end
        step = (lgt(target)-lgt(value))/slope;
        step = max(min(step,3),-3);
        next = round(ref+step,2);
        if any(abs(refs-next) < 0.005)
            break                % the search repeats a point; keep the best one
        end
        ref = next;
    end
    [~,best] = min(abs(pds-target));
    ref = refs(best);
    pd = pds(best);
    iterations = numel(refs);
    converged = abs(pd-target) <= tolerance;
    if ~converged
        warning('Run_Paper:PD08NotConverged', ...
            '%s, alpha %.0e: closest PD %.4f at %.2f dB (target %.2f, tolerance %.3f).', ...
            caseName,alpha,pd,ref,target,tolerance);
    end
end

function y = lgt(p)
    p = min(max(p,1e-4),1-1e-4);
    y = log(p./(1-p));
end

function value = crossing(scnr,pd,target)
    value = NaN;
    for k = 1:numel(pd)
        if pd(k) == target
            value = scnr(k);
            return
        end
        if k < numel(pd) && isfinite(pd(k)) && isfinite(pd(k+1)) && pd(k) < target && pd(k+1) > target
            fraction = (target-pd(k))/(pd(k+1)-pd(k));
            value = scnr(k)+fraction*(scnr(k+1)-scnr(k));
            return
        end
    end
end
