function table_out = scnr_refine_candidates(sweepDir,thresholdPp)
%SCNR_REFINE_CANDIDATES Flag SCNR points whose search estimate exceeds the check.
%   T = SCNR_REFINE_CANDIDATES(SWEEPDIR) reads the saved runs of a completed
%   SCNR sweep (the folder that holds scnr.csv and the points subfolder).
%   For each point it reports the mean over seeds of
%       100*(estimated PD at the end of the search - independently verified PD)
%   in percentage points, and flags the point when this mean exceeds
%   THRESHOLDPP (default 1). The criterion looks only at the search estimate and
%   the check of the same designs; it does not use the comparison with CT+NP.
%   Flagged points should be rerun with a finer search grid, see README (V4.2).

    if nargin < 2 || isempty(thresholdPp), thresholdPp = 1; end
    if nargin < 1 || isempty(sweepDir)
        cfg = Config_Paper();
        sweepDir = fullfile(cfg.results_dir,'scnr');
    end
    files = dir(fullfile(sweepDir,'points','*','*','*','records.mat'));
    assert(~isempty(files),'No saved SCNR points under %s.',sweepDir);

    rows = cell(numel(files),6);
    for k = 1:numel(files)
        folder = files(k).folder;
        parts = strsplit(folder,filesep);
        offsetText = regexp(parts{end},'offset_([+-][0-9.eE+-]*)_dB','tokens','once');
        scenario = parts{end-2};
        saved = load(fullfile(folder,'records.mat'),'records');
        records = saved.records;
        estimated = zeros(1,numel(records));
        verified = zeros(1,numel(records));
        for j = 1:numel(records)
            estimated(j) = records(j).run.score;
            check = records(j).checked(end);
            verified(j) = check.pd;
        end
        gap = 100*mean(estimated-verified);
        rows(k,:) = {scenario,str2double(offsetText{1}),numel(records),gap, ...
            100*mean(verified),gap > thresholdPp};
    end
    table_out = cell2table(rows,'VariableNames', ...
        {'scenario','scnr_offset_db','seeds','mean_estimate_minus_check_pp', ...
         'mean_verified_pd_pct','refine'});
    table_out = sortrows(table_out,{'scenario','scnr_offset_db'});
    disp(table_out);
    writetable(table_out,fullfile(sweepDir,'scnr_gap_diagnostic.csv'));

    flagged = table_out(table_out.refine,:);
    if isempty(flagged)
        fprintf('No point exceeds %.3g percentage points.\n',thresholdPp);
        return
    end
    fprintf('\nPoints above %.3g percentage points; rerun with search_level = 3:\n',thresholdPp);
    cases = unique(flagged.scenario,'stable');
    for c = 1:numel(cases)
        offsets = flagged.scnr_offset_db(strcmp(flagged.scenario,cases{c}));
        fprintf(['  Run_Paper(''scnr'',struct(''case_id'',''%s'',''scnr_offsets_db'',%s,' ...
            '''search_level'',3,''plot'',false));\n'],cases{c},mat2str(offsets(:).'));
    end
end
