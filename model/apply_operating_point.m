function s = apply_operating_point(s,cfg)
%APPLY_OPERATING_POINT Set the strongest-station SCNR of a scenario.
%   S = APPLY_OPERATING_POINT(S,CFG) overrides S.scnr_ref_db and S.scnr.
%   Priority: an explicit cfg.strongest_scnr_dB (used by the SCNR sweep and
%   the pilot runs), then the table cfg.operating_points with the variables
%   scenario, alpha and scnr_ref_db (written by Run_Paper('pd08')). Without
%   either, the nominal SCNR of model/paper_cases.json is kept.

    if isfield(cfg,'strongest_scnr_dB') && ~isempty(cfg.strongest_scnr_dB)
        s.scnr_ref_db = cfg.strongest_scnr_dB;
    elseif isfield(cfg,'operating_points') && ~isempty(cfg.operating_points)
        table_in = cfg.operating_points;
        names = cellstr(string(table_in.scenario));
        hit = strcmp(names,s.scenario) & abs(table_in.alpha-s.alpha) <= 1e-9*s.alpha;
        assert(nnz(hit) == 1, 'apply_operating_point:Missing', ...
            'No unique operating point for %s at alpha %.0e in %s.', ...
            s.scenario,s.alpha,cfg.operating_file);
        s.scnr_ref_db = table_in.scnr_ref_db(hit);
    else
        return
    end
    s.scnr = 10.^((s.scnr_ref_db+s.offsets_db(:).')/10);
end
