function table_out = sweep_crossings(source, target)
%SWEEP_CROSSINGS Strongest-station SCNR at which each method reaches PD = target.
%   T = SWEEP_CROSSINGS(SOURCE) reads the sweep table of Run_Paper('scnr') (a table, or
%   the path of scnr.csv) and, for every scenario, finds by linear interpolation of PD
%   between adjacent sweep points (no extrapolation) the SCNR needed by CT+K/N, CT+NP
%   and DE+NP (mean of the DE runs). TARGET is 0.80 unless given. The savings are
%       delta1 = s(CT+K/N) - s(CT+NP),  delta2 = s(CT+NP) - s(DE+NP),  delta_tot = delta1 + delta2
%   in dB (positive = less SCNR needed). A crossing outside the sweep is NaN.

    if nargin < 2 || isempty(target), target = 0.80; end
    rows = source;
    if ~istable(rows), rows = readtable(source); end
    names = cellstr(string(rows.scenario));
    cases = unique(names,'stable');
    out = cell(numel(cases),9);
    for k = 1:numel(cases)
        group = sortrows(rows(strcmp(names,cases{k}),:),'scnr_max_db');
        x = group.scnr_max_db;
        sKN = crossing(x,group.counting_pd,target);
        sNP = crossing(x,group.ctnp_pd,target);
        sDE = crossing(x,group.de_pd_mean,target);
        kBest = NaN;
        if ismember('counting_k',group.Properties.VariableNames)
            index = find(isfinite(group.counting_pd) & group.counting_pd >= target,1);
            if ~isempty(index), kBest = group.counting_k(index); end
        end
        out(k,:) = {cases{k},sKN,sNP,sDE,sKN-sNP,sNP-sDE,sKN-sDE,height(group),kBest};
    end
    table_out = cell2table(out,'VariableNames',{'scenario','scnr_CT_KN_dB','scnr_CT_NP_dB', ...
        'scnr_DE_NP_dB','delta1_dB','delta2_dB','delta_total_dB','n_points','k_at_crossing'});
end

function value = crossing(x,y,target)
    value = NaN;
    for k = 1:numel(y)-1
        if isfinite(y(k)) && isfinite(y(k+1)) && y(k) < target && target <= y(k+1)
            value = x(k) + (target-y(k))*(x(k+1)-x(k))/(y(k+1)-y(k));
            return
        end
    end
end
