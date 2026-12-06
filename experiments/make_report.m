function output = make_report(cfg,destination)
%MAKE_REPORT Collect the tables and figure data of the paper from the saved results.
%   OUTPUT = MAKE_REPORT(CFG,DESTINATION) reads the result folders of the stages that were run
%   and writes into DESTINATION (default <results_dir>/report) small CSV files
%       table1_solvers.csv          Table 1: gap of every solver to the best known PD
%       table2_crossings.csv        Table 2: s_max at PD = 0.80, Delta1, Delta2, Delta_total
%       fig5_random_summary.csv     Figure 5: statistics over the random scenarios
%       table3_timing.csv           Table 3: CPU time, mean and standard deviation
%   and copies the data files behind the figures (scnr.csv, mismatch.csv, random_N*.csv,
%   convergence curves, ...). Stages whose results are missing are skipped with a message.
%   The folder DESTINATION is what is sent back for the update of the paper. Quick-look
%   figures (PDF) are drawn when MATLAB figures are available.

    if nargin < 2 || isempty(destination), destination = fullfile(cfg.results_dir,'report'); end
    if ~isfolder(destination), mkdir(destination); end
    root = cfg.results_dir;
    written = {};

    % operating points and solver study
    written = copy_if(fullfile(root,'pd08','operating_points.csv'),destination,'operating_points.csv',written);
    written = copy_if(fullfile(root,'solvers','table1.csv'),destination,'table1_solvers.csv',written);
    written = copy_if(fullfile(root,'solvers','solver_runs.csv'),destination,'solver_runs.csv',written);
    written = copy_if(fullfile(root,'exhaustive','exhaustive.csv'),destination,'exhaustive.csv',written);
    pairs = dir(fullfile(root,'solvers','*','alpha_*','convergence.csv'));
    for k = 1:numel(pairs)
        [~,alphaName] = fileparts(pairs(k).folder);
        [~,caseName] = fileparts(fileparts(pairs(k).folder));
        written = copy_if(fullfile(pairs(k).folder,pairs(k).name),destination, ...
            sprintf('convergence_%s_%s.csv',caseName,alphaName),written);
    end
    written = copy_if(fullfile(root,'budget','summary.csv'),destination,'budget_summary.csv',written);
    written = copy_if(fullfile(root,'budget','convergence.csv'),destination,'budget_convergence.csv',written);
    written = copy_if(fullfile(root,'budget','checkpoints.csv'),destination,'budget_checkpoints.csv',written);

    % SCNR sweep: Table 2 and Figure 4
    sweepFile = fullfile(root,'scnr','scnr.csv');
    if isfile(sweepFile)
        written = copy_if(sweepFile,destination,'scnr.csv',written);
        crossings = sweep_crossings(sweepFile,cfg.pd08_target);
        write_results_csv(fullfile(destination,'table2_crossings.csv'), ...
            crossings.Properties.VariableNames,table2cell(crossings));
        written{end+1} = 'table2_crossings.csv';
        disp(crossings);
    else
        fprintf('make_report: no SCNR sweep found (%s).\n',sweepFile);
    end

    % random scenarios: Figure 5
    summary = cell(0,13);
    for n = cfg.random.n_stations(:).'
        file = fullfile(root,'random',sprintf('random_N%d.csv',n));
        if ~isfile(file), continue, end
        written = copy_if(file,destination,sprintf('random_N%d.csv',n),written);
        data = readtable(file);
        ok = data.ok == 1;
        d1 = data.delta1_dB(ok);
        d2 = data.delta2_dB(ok);
        total = data.delta_total_dB(ok);
        summary(end+1,:) = {n,height(data),nnz(ok),median(d1),quantile_(d1,0.25), ...
            quantile_(d1,0.75),median(d2),quantile_(d2,0.25),quantile_(d2,0.75), ...
            median(total),mean(d2 < 0), ...
            spearman(d2,data.nu_strongest(ok)),spearman(d2,data.rho0(ok))}; %#ok<AGROW>
    end
    if ~isempty(summary)
        write_results_csv(fullfile(destination,'fig5_random_summary.csv'), ...
            {'n','scenarios','accepted','delta1_median','delta1_q25','delta1_q75', ...
             'delta2_median','delta2_q25','delta2_q75','delta_total_median', ...
             'fraction_delta2_negative','spearman_delta2_nu_strongest','spearman_delta2_rho0'},summary);
        written{end+1} = 'fig5_random_summary.csv';
    end

    % mismatch: Figure 6
    written = copy_if(fullfile(root,'mismatch','mismatch.csv'),destination,'mismatch.csv',written);
    written = copy_if(fullfile(root,'mismatch','mismatch_designs.csv'),destination, ...
        'mismatch_designs.csv',written);

    % timing: Table 3
    timingDE = fullfile(root,'timing','timing_de.csv');
    timingKN = fullfile(root,'timing','timing_counting_repeated.csv');
    if isfile(timingDE) && isfile(timingKN)
        de = readtable(timingDE);
        kn = readtable(timingKN);
        scenarios = unique(cellstr(string(de.scenario)),'stable');
        rows = cell(numel(scenarios),7);
        for k = 1:numel(scenarios)
            a = de(strcmp(cellstr(string(de.scenario)),scenarios{k}),:);
            b = kn(strcmp(cellstr(string(kn.scenario)),scenarios{k}),:);
            total = a.search_cpu_seconds + a.verify_cpu_seconds;
            rows(k,:) = {scenarios{k},mean(b.cpu_seconds),sd_(b.cpu_seconds), ...
                mean(total),sd_(total),numel(b.cpu_seconds),numel(total)};
        end
        write_results_csv(fullfile(destination,'table3_timing.csv'), ...
            {'scenario','kn_cpu_mean_s','kn_cpu_sd_s','de_cpu_mean_s','de_cpu_sd_s','kn_runs','de_runs'},rows);
        written{end+1} = 'table3_timing.csv';
        written = copy_if(fullfile(root,'timing','timing_platform.json'),destination,'timing_platform.json',written);
    end
    written = copy_if(fullfile(root,'audit','audit_summary.csv'),destination,'audit_summary.csv',written);

    figures = {};
    try
        figures = quick_figures(destination,sweepFile,cfg);
    catch err
        warning('Run_Paper:Figures','Quick-look figures were not drawn: %s',err.message);
    end
    fprintf('\nReport folder: %s\n',destination);
    fprintf('  %s\n',written{:});
    output = struct('report_dir',destination,'files',{written},'figures',{figures});
end

function written = copy_if(source,destination,name,written)
    if isfile(source)
        copyfile(source,fullfile(destination,name));
        written{end+1} = name;
    end
end

function value = sd_(x)
    value = 0;
    if numel(x) > 1, value = std(x,0); end
end

function value = quantile_(x,p)
%QUANTILE_ Linear-interpolation quantile (no toolbox needed).
    x = sort(x(:));
    if isempty(x), value = NaN; return, end
    position = 1 + (numel(x)-1)*p;
    lower = floor(position);
    upper = ceil(position);
    value = x(lower) + (position-lower)*(x(upper)-x(lower));
end

function rho = spearman(x,y)
%SPEARMAN Spearman rank correlation (average ranks for ties).
    x = x(:); y = y(:);
    if numel(x) < 3, rho = NaN; return, end
    rx = ranks(x); ry = ranks(y);
    rx = rx-mean(rx); ry = ry-mean(ry);
    rho = (rx.'*ry)/sqrt((rx.'*rx)*(ry.'*ry));
end

function r = ranks(x)
    [sorted,order] = sort(x);
    r = zeros(size(x));
    k = 1;
    while k <= numel(x)
        j = k;
        while j < numel(x) && sorted(j+1) == sorted(k), j = j+1; end
        r(order(k:j)) = (k+j)/2;
        k = j+1;
    end
end

function files = quick_figures(destination,sweepFile,cfg)
%QUICK_FIGURES Quick-look PDF plots of Figures 4 to 6 (the figures of the paper are drawn from the CSV files).
    files = {};
    if ~usejava('jvm') && ~exist('OCTAVE_VERSION','builtin'), return, end
    if isfile(sweepFile)
        rows = readtable(sweepFile);
        names = cellstr(string(rows.scenario));
        cases = unique(names,'stable');
        f = figure('Visible','off','Position',[100 100 360*numel(cases) 300]);
        for k = 1:numel(cases)
            g = sortrows(rows(strcmp(names,cases{k}),:),'scnr_max_db');
            subplot(1,numel(cases),k); hold on;
            plot(g.scnr_max_db,g.counting_pd,'s-',g.scnr_max_db,g.ctnp_pd,'^-',g.scnr_max_db,g.de_pd_mean,'o-');
            plot(xlim,[cfg.pd08_target cfg.pd08_target],'k:');
            title(strrep(cases{k},'_','\_')); xlabel('s_{max} (dB)'); ylabel('P_D');
            if k == 1, legend({'CT+K/N','CT+NP','DE+NP'},'Location','southeast'); end
            grid on;
        end
        files{end+1} = save_figure(f,fullfile(destination,'quick_fig4_pd_scnr.pdf'));
    end
    file = fullfile(destination,'mismatch.csv');
    if isfile(file)
        rows = readtable(file);
        names = cellstr(string(rows.scenario));
        cases = unique(names,'stable');
        schemes = unique(cellstr(string(rows.scheme)),'stable');
        f = figure('Visible','off','Position',[100 100 360*numel(cases) 300]);
        for k = 1:numel(cases)
            subplot(1,numel(cases),k); hold on;
            for j = 1:numel(schemes)
                g = rows(strcmp(names,cases{k}) & strcmp(cellstr(string(rows.scheme)),schemes{j}),:);
                plot(g.shift_db,g.pd_mean,'o-');
            end
            title(strrep(cases{k},'_','\_')); xlabel('\delta (dB)'); ylabel('P_D'); grid on;
            if k == 1, legend(strrep(schemes,'_','\_'),'Location','southeast'); end
        end
        files{end+1} = save_figure(f,fullfile(destination,'quick_fig6_mismatch.pdf'));
    end
    f5 = dir(fullfile(destination,'random_N*.csv'));
    if ~isempty(f5)
        f = figure('Visible','off','Position',[100 100 360*numel(f5) 300]);
        for k = 1:numel(f5)
            data = readtable(fullfile(destination,f5(k).name));
            data = data(data.ok == 1,:);
            subplot(1,numel(f5),k); hold on;
            x1 = sort(data.delta1_dB); x2 = sort(data.delta2_dB);
            plot(x1,(1:numel(x1))/numel(x1),'-',x2,(1:numel(x2))/numel(x2),'-');
            title(strrep(f5(k).name,'_','\_')); xlabel('\Delta (dB)'); ylabel('ECDF'); grid on;
            if k == 1, legend({'\Delta_1','\Delta_2'},'Location','southeast'); end
        end
        files{end+1} = save_figure(f,fullfile(destination,'quick_fig5_random.pdf'));
    end
end

function file = save_figure(f,file)
    set(f,'PaperPositionMode','auto');
    print(f,file,'-dpdf');
    close(f);
end
