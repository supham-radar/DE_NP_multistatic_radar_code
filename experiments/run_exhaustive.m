function output = run_exhaustive(cfg)
%RUN_EXHAUSTIVE Exhaustive search of the local thresholds, N = 5, G1, at the operating point.
%   Reference for Table 1: the search objective of the solvers (NP fusion refitted at 0.999*alpha0)
%   is evaluated on a regular grid of the whole search box and then refined, so that the
%   maximum found does not depend on a randomized solver.
%     Stage 1  coarse grid: cfg.exhaustive.coarse_points values per station (14^5 = 537824 points)
%     Stage 2  fine grid of cfg.exhaustive.fine_points values per station, +-1 coarse spacing
%              around each of the cfg.exhaustive.top_cells best coarse points
%     Stage 3  Nelder-Mead polish (fminsearch) of the cfg.exhaustive.polish_cells best fine cells
%   The best design is checked independently (paper_postcheck). Output: exhaustive.csv, exhaustive.mat.

    ex = cfg.exhaustive;
    name = cfg.exhaustive_case;
    alpha = cfg.alpha0;
    s = apply_operating_point(scenario_gaussian_pair(cfg.config_file,name,alpha),cfg);
    assert(s.n <= 6,'run_exhaustive:Size','The exhaustive grid is meant for N <= 6.');
    [L,F] = design_model('prepare',s,1,cfg.model);
    work = cfg.alpha_work_factor*alpha;
    verify = cfg.check_options;
    verify.group = s.structure;
    verify.alpha_work = work;
    objective = @(X) design_model('evaluate_population',X,L,F,work);
    n = s.n;
    lower = cfg.x_lower;
    upper = cfg.x_upper;
    destination = cfg.output_dir;
    if ~isfolder(destination), mkdir(destination); end
    started = tic;

    coarse = linspace(lower,upper,ex.coarse_points);
    spacing = coarse(2)-coarse(1);
    grid = grid_points(coarse,n);
    fprintf('Stage 1: %d coarse grid points.\n',size(grid,1));
    f1 = evaluate_chunks(objective,grid);
    [~,order] = sort(f1,'descend');
    top = order(1:min(ex.top_cells,numel(order)));
    stage1 = struct('points',size(grid,1),'best',f1(order(1)),'x',grid(order(1),:), ...
        'seconds',toc(started));
    fprintf('  best coarse PD %.8f (%.0f s)\n',stage1.best,stage1.seconds);

    steps = linspace(-spacing,spacing,ex.fine_points);
    offsets = grid_points(steps,n);
    cellBest = zeros(numel(top),1);
    cellX = zeros(numel(top),n);
    fprintf('Stage 2: %d cells of %d points.\n',numel(top),size(offsets,1));
    for t = 1:numel(top)
        X = min(max(repmat(grid(top(t),:),size(offsets,1),1)+offsets,lower),upper);
        f = evaluate_chunks(objective,X);
        [cellBest(t),j] = max(f);
        cellX(t,:) = X(j,:);
    end
    [sortedBest,order2] = sort(cellBest,'descend');
    stage2 = struct('points',numel(top)*size(offsets,1),'best',sortedBest(1), ...
        'x',cellX(order2(1),:),'seconds',toc(started));
    fprintf('  best fine PD %.8f (%.0f s)\n',stage2.best,stage2.seconds);

    polishCount = min(ex.polish_cells,numel(order2));
    polishedPd = zeros(polishCount,1);
    polishedX = zeros(polishCount,n);
    clipRow = @(v) min(max(reshape(v,1,[]),lower),upper);
    for t = 1:polishCount
        negative = @(v) -objective(clipRow(v));
        v = fminsearch(negative,cellX(order2(t),:),optimset('MaxFunEvals',3000, ...
            'MaxIter',3000,'TolX',1e-4,'TolFun',1e-13,'Display','off'));
        polishedX(t,:) = clipRow(v);
        polishedPd(t) = objective(polishedX(t,:));
    end
    [bestPd,bestIndex] = max(polishedPd);
    bestX = polishedX(bestIndex,:);
    stage3 = struct('best',bestPd,'x',bestX,'top',polishedPd,'seconds',toc(started));
    fprintf('Stage 3: best polished PD %.8f (%.0f s)\n',bestPd,stage3.seconds);

    check = design_model('evaluate_design',bestX,s,L,verify);
    fprintf('Independent check of the best design: PD %.8f, PFA guard %.4g, valid %d\n', ...
        check.pd,check.pfa_guard,check.valid);

    row = {name,alpha,s.scnr_ref_db+max(s.offsets_db),stage1.points,stage1.best, ...
        stage2.points,stage2.best,bestPd,check.pd,check.pfa_guard,double(check.valid), ...
        stage3.seconds};
    write_results_csv(fullfile(destination,'exhaustive.csv'), ...
        {'scenario','alpha','scnr_max_db','coarse_points','coarse_best_pd','fine_points', ...
         'fine_best_pd','polished_best_pd_search','polished_best_pd_checked','pfa_guard', ...
         'valid','seconds'},row);
    save(fullfile(destination,'exhaustive.mat'),'stage1','stage2','stage3','check','s','-v7');
    output = struct('output_dir',destination,'best_search_pd',bestPd,'best_checked_pd',check.pd);
end

function points = grid_points(values,n)
%GRID_POINTS All combinations of VALUES for N coordinates, one point per row.
    axes_ = cell(1,n);
    [axes_{:}] = ndgrid(values);
    points = zeros(numel(axes_{1}),n);
    for k = 1:n
        points(:,k) = axes_{k}(:);
    end
end

function f = evaluate_chunks(objective,X)
%EVALUATE_CHUNKS Evaluate the objective on the rows of X in blocks of 20000 rows.
    chunk = 20000;
    f = zeros(size(X,1),1);
    for first = 1:chunk:size(X,1)
        last = min(first+chunk-1,size(X,1));
        values = objective(X(first:last,:));
        f(first:last) = values(:);
    end
end
