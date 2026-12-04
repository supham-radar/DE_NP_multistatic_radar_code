function scenario = scenario_gaussian_pair(configFile, caseName, alpha)
%SCENARIO_GAUSSIAN_PAIR Read the physical parameters of one scenario.
%   S = SCENARIO_GAUSSIAN_PAIR(CONFIGFILE, CASENAME, ALPHA) returns the entry
%   CASENAME of the JSON file CONFIGFILE (model/paper_cases.json) for the
%   false-alarm level ALPHA, which must be one of the levels listed there.
%
%   Fields of S
%     scenario, structure   case name (for example 'N10_G2') and 'G1' or 'G2'
%     n                     number of stations
%     nu                    1-by-n K-distribution shape parameters
%     offsets_db            SCNR of each station relative to the reference station (dB)
%     scnr_ref_db           SCNR of the reference station (dB)
%     scnr                  1-by-n linear SCNR of the stations
%     cnr_linear            clutter-to-noise ratio (linear)
%     R0, R1                n-by-n correlation matrices of the Gaussian copula under H0 and H1
%     alpha                 false-alarm probability of the fusion centre
%     nominal_common_np_logits   (G2 only) local false-alarm logits of the CT+NP design at
%                           the nominal SCNR; the SCNR sweep centres its scalar threshold
%                           screen on this point.

    model = jsondecode(fileread(configFile));
    index = find(strcmp({model.scenarios.scenario}, caseName), 1);
    assert(~isempty(index), 'Unknown scenario %s.', caseName);
    scenario = model.scenarios(index);
    levels = scenario.alpha_levels;
    match = find(abs([levels.alpha] - alpha) <= 1e-13*alpha, 1);
    assert(~isempty(match), 'The false-alarm level %g is unavailable for %s.', alpha, caseName);
    scenario = rmfield(scenario, 'alpha_levels');
    scenario.alpha = levels(match).alpha;
    if isfield(levels, 'nominal_common_np_logits')
        scenario.nominal_common_np_logits = levels(match).nominal_common_np_logits(:).';
    end
    scenario.nu = scenario.nu(:).';
    scenario.offsets_db = scenario.offsets_db(:).';
    scenario.scnr = 10.^((scenario.scnr_ref_db + scenario.offsets_db)/10);
    assert(numel(scenario.nu) == scenario.n && numel(scenario.offsets_db) == scenario.n, ...
        'Incorrect scenario dimensions.');
end
