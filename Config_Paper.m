function cfg = Config_Paper()
    %CONFIG_PAPER Numerical and physical settings of the study.
    % Edit this file for budgets and seeds, and model/paper_cases.json for the
    % station parameters and correlation matrices. All stages of one study must
    % use the settings of this file (or the same options) and one results folder.
    % The meaning of every setting is explained in README.md.

    %% Scenarios and false-alarm levels
    cfg.root = fileparts(mfilename('fullpath'));
    cfg.config_file = fullfile(cfg.root, 'model', 'paper_cases.json');
    cfg.case_ids = {'N5_G1','N10_G1','N5_G2'};   % G1: one-factor copula, G2: non-uniform copula
    cfg.alpha0 = 1e-6;                           % main false-alarm level
    cfg.alpha_levels = [1e-5 1e-6 1e-7];
    cfg.alpha_work_factor = 0.999;               % NP rule is refitted at 0.999*alpha

    %% Local detector and search integration
    cfg.x_lower = -32;                           % bounds of the search variable (logit of local PFA)
    cfg.x_upper = 20;
    cfg.model.local.logitBounds = [cfg.x_lower cfg.x_upper];
    cfg.model.local.gridSize = 4097;
    cfg.model.local.quadratureOrder = 200;
    cfg.model.fusion.null_power = 10;            % G2: 2^10 Sobol points under H0
    cfg.model.fusion.signal_power = 11;          % G2: 2^11 Sobol points under H1
    cfg.model.fusion.screening_seed = 671;
    % Extra Sobol levels of the G2 search integrals (points x 2^search_level); 0 is the
    % standard grid. Applies to every stage except the SCNR sweep.
    cfg.search_level = 0;
    cfg.check_options = struct();

    %% Solvers (Table 1)
    cfg.population_factor = 6;                   % population size 6N
    cfg.generations = 240;                       % budget of every solver: 6N*(240+1) evaluations
    cfg.de = struct('F',0.7,'CR',0.5);
    cfg.pso = struct('w',0.5,'c1',2.0,'c2',2.0,'vmax_fraction',0.4);
    cfg.cmaes = struct('sigma0',13,'lambda_factor',1);   % IPOP, first population 6N
    cfg.pbpo = struct('window',8,'points',33,'min_window',1e-3);
    cfg.de_rng_offset = 100000;
    cfg.pso_rng_offset = 200000;
    cfg.cmaes_rng_offset = 500000;
    cfg.main_checkpoints = [60 120 240];
    % Configurations of Table 1: scenario and false-alarm level.
    cfg.table1_pairs = {'N5_G1',1e-5; 'N5_G1',1e-6; 'N5_G1',1e-7; ...
                        'N10_G1',1e-5; 'N10_G1',1e-6; 'N10_G1',1e-7; ...
                        'N5_G2',1e-6};
    cfg.table1_seeds = 20;                       % seeds of DE, PSO and CMA-ES in every configuration of Table 1
    cfg.table1_methods = {'DE','PSO','CMAES'};   % PBPO (from CT+NP) is added by the stage

    %% Exhaustive search (N5, G1, alpha0)
    cfg.exhaustive_case = 'N5_G1';
    cfg.exhaustive = struct('coarse_points',14,'fine_points',7,'top_cells',300,'polish_cells',20);

    %% Larger budget (N10, G1, alpha0): checkpoints at 240 and 960 generations
    cfg.budget_case = 'N10_G1';
    cfg.budget_alphas = 1e-6;
    cfg.budget_checkpoints = [240 960];
    cfg.budget_seeds = 1:6;

    %% SCNR sweep (Table 2, Figure 4)
    cfg.sweep_seeds = 1:20;                      % DE runs per sweep point
    cfg.scnr_case_ids = {'N5_G1','N10_G1','N5_G2'};
    cfg.scnr_offsets_db = -6:2:6;                % G2: offsets (dB) from the nominal SCNR
    cfg.scnr_offsets_g1_db = -6:2:8;             % G1

    %% Operating point PD = 0.80 (stage pd08)
    cfg.pd08_target = 0.80;                      % PD at which the solvers are compared
    cfg.pd08_tolerance = 0.01;                   % accepted |PD - target| of the pilot mean
    cfg.pd08_pilot_seeds = 101:103;              % DE seeds of the calibration; not evaluation seeds
    cfg.pd08_max_iterations = 6;

    %% Random G1 scenarios (Figure 5)
    cfg.random.n_stations = [5 10];
    cfg.random.n_scenarios = 150;                % per number of stations
    cfg.random.seed_base = 20260;                % scenario k of N stations uses seed_base + 1000*N + k
    cfg.random.nu_range = [0.5 100];             % log-uniform shape parameters
    cfg.random.spread_max_db = 12;               % SCNR spread between stations: U[0,12] dB
    cfg.random.rho0_range = [0.3 0.9];           % rho1 is U[0.1, rho0]
    cfg.random.rho1_min = 0.1;
    cfg.random.cnr_linear = 10;
    cfg.random.alpha = 1e-6;
    cfg.random.start_db = 19.0;                  % first trial of the strongest-station SCNR
    cfg.random.de_seed = 101;                    % DE run used at every trial SCNR
    cfg.random.tol_np = 2e-4;                    % |PD - 0.8| accepted for CT+NP and CT+K/N
    cfg.random.tol_kn = 2e-4;
    cfg.random.tol_de = 4e-3;                    % accepted |PD - 0.8| of the DE trial (secant stops)
    cfg.random.max_np = 12;
    cfg.random.max_kn = 14;
    cfg.random.max_de = 8;

    %% SCNR mismatch (Figure 6)
    cfg.mismatch_cases = {'N5_G1','N10_G1','N5_G2'};
    cfg.mismatch_db = -6:1.5:6;                  % actual SCNR minus design SCNR (dB)
    cfg.mismatch_seeds = 1:3;                    % DE designs

    %% Timing (Table 3)
    cfg.timing_seeds = 1:3;

    %% Persistent data and checkpoints
    % Everything is written inside the code folder (next to Run_Paper.m),
    % wherever MATLAB is started from, unless results_dir is given.
    cfg.data_root = cfg.root;
    cfg.dataset_id = 'v5';
    cfg.results_dir = fullfile(cfg.data_root,'results',cfg.dataset_id);
    cfg.figures_dir = fullfile(cfg.results_dir,'report');
    cfg.resume_existing_results = true;
end
