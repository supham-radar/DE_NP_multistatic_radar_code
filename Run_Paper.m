function output = Run_Paper(mode, options)
    %RUN_PAPER Entry point of the MATLAB study. See README.md.
    %   Run_Paper('test')                 numerical self-tests of the code (minutes)
    %   Run_Paper('smoke')                every stage with tiny budgets, about 1 hour: checks that the
    %                                     whole pipeline runs on this computer (results in results/<id>/smoke)
    %   Run_Paper('full')                 the whole study, stage after stage
    %   Run_Paper('full',struct('stages',{{'solvers','budget'}}))   part of it
    %   Run_Paper(stage,opts)             one stage
    %   Stages, in the order of 'full':
    %     scnr        Table 2, Figure 4   SCNR sweep (DE+NP, CT+NP, CT+K/N)
    %     pd08        operating points    strongest-station SCNR at which DE+NP reaches PD = 0.80
    %     solvers     Table 1             DE, PSO, CMA-ES and PBPO at equal budget
    %     exhaustive  Table 1             exhaustive search of the thresholds, N = 5, G1
    %     budget      Section 4.2         DE with a four times larger budget (N = 10, G1)
    %     random      Figure 5            random G1 scenarios, N = 5 and 10
    %     mismatch    Figure 6            fixed designs under an SCNR mismatch
    %     timing      Table 3             CPU time of the design
    %     audit       checks              fresh integration of selected final designs
    %     report                          tables and figure data in <results_dir>/report
    %   Also: baseline (common-threshold designs only), load, data.

    if nargin < 1 || isempty(mode), mode = 'data'; end
    if nargin < 2 || isempty(options), options = struct(); end
    validateattributes(options, {'struct'}, {'scalar'}, mfilename, 'options');
    mode = lower(strtrim(char(mode)));

    root = fileparts(mfilename('fullpath'));
    addpath(root,fullfile(root,'model'),fullfile(root,'optimization'), ...
        fullfile(root,'experiments'),fullfile(root,'verification'));
    cfg = Config_Paper();
    cfg.results_dir = char(option(options,'results_dir',cfg.results_dir));
    cfg.is_smoke = false;
    allStages = {'scnr','pd08','solvers','exhaustive','budget','random','mismatch', ...
        'timing','audit','report'};

    switch mode
        case 'data'
            cfg.figures_dir = fullfile(cfg.results_dir,'report');
            output = struct('data_root',cfg.data_root,'dataset_id',cfg.dataset_id, ...
                'results_dir',cfg.results_dir,'figures_dir',cfg.figures_dir);
            fprintf('Results: %s\nReport: %s\n',cfg.results_dir,cfg.figures_dir);
        case 'load'
            if isfield(options,'file') && ~isempty(options.file)
                output = load(options.file);
            else
                experiment = validatestring(option(options,'experiment','budget'), ...
                    {'budget','baseline','timing','scnr'});
                source = option(options,'output_dir',fullfile(cfg.results_dir,experiment));
                output = load_results(char(source),experiment);
            end
        case 'test'
            testDir = fullfile(root,'verification','tests');
            addpath(testDir);
            restorePath = onCleanup(@() rmpath(testDir)); %#ok<NASGU>
            output = run_tests(cfg);
        case 'smoke'
            cfg = smoke_settings(cfg);
            filtered = {'output_dir','case_id','alpha','seeds','generations','scnr_offsets_db'};
            assert(~any(isfield(options,filtered)),'Run_Paper(''smoke'') takes no filtering options.');
            output = run_stages(cfg,allStages,options);
            fprintf('\nSmoke test finished. Results of the trial run: %s\n',cfg.results_dir);
        case {'full','all'}
            filtered = {'output_dir','case_id','alpha','seeds','generations','scnr_offsets_db'};
            assert(~any(isfield(options,filtered)), ...
                'Use results_dir (and stages) with full. Use individual stages for filtered runs.');
            stages = cellstr(option(options,'stages',allStages));
            for i = 1:numel(stages)
                validatestring(stages{i},allStages,mfilename,'stages');
            end
            if isfield(options,'stages'), options = rmfield(options,'stages'); end
            output = run_stages(cfg,stages,options);
        otherwise
            if ~any(strcmp(mode,[allStages,{'baseline'}]))
                error('Run_Paper:UnknownMode','Unknown mode: %s. See README.md for the modes.',mode);
            end
            output = run_stage(mode,cfg,options);
    end
end

function output = run_stages(cfg,stages,options)
    output = struct();
    for i = 1:numel(stages)
        fprintf('\n=== Stage %d/%d: %s ===\n',i,numel(stages),stages{i});
        output.(stages{i}) = run_stage(stages{i},cfg,options);
    end
end

function output = run_stage(stage,cfg,options)
    cfg.figures_dir = fullfile(cfg.results_dir,'report');
    switch stage
        case 'audit'
            destination = char(option(options,'output_dir',fullfile(cfg.results_dir,'audit')));
            output = run_audit(fullfile(cfg.results_dir,'solvers'),destination,cfg.config_file);
        case 'report'
            output = make_report(cfg,char(option(options,'output_dir',cfg.figures_dir)));
        otherwise
            cfg = experiment_options(cfg,stage,options);
            switch stage
                case 'scnr'
                    output = run_scnr_experiment(cfg);
                case 'pd08'
                    output = run_pd08_experiment(cfg,options);
                case 'solvers'
                    output = run_solver_study(cfg);
                case 'exhaustive'
                    output = run_exhaustive(cfg);
                case 'budget'
                    output = run_main_experiment(cfg);
                case 'random'
                    output = run_random_experiment(cfg);
                case 'mismatch'
                    output = run_mismatch_experiment(cfg);
                case 'baseline'
                    output = run_baselines(cfg);
                case 'timing'
                    output = run_timing(cfg);
            end
    end
end

function output = run_timing(cfg)
%RUN_TIMING CPU time of the DE+NP design and of the CT+K/N calibration on one thread (Table 3).
    threadLimit = NaN;
    if ~exist('OCTAVE_VERSION','builtin')
        oldThreads = maxNumCompThreads(1);
        restoreThreads = onCleanup(@() maxNumCompThreads(oldThreads)); %#ok<NASGU>
        threadLimit = maxNumCompThreads;
    end
    platform = collect_system_info();
    platform.dataset_id = cfg.dataset_id;
    platform.mode = cfg.mode;
    platform.scenarios = cfg.case_ids;
    platform.alpha0 = cfg.alpha0;
    platform.generations = cfg.generations;
    platform.de_seeds = cfg.seeds;
    platform.counting_repetitions = numel(cfg.timing_seeds);
    platform.workers = 1;
    platform.matlab_thread_limit = threadLimit;
    platform.cpu_clock = 'cputime';
    platform.wall_clock = 'tic/toc';
    platform.started_local = datestr(now,31);
    platform.completed_local = '';
    platform.status = 'in_progress';
    output.platform_file = save_timing_platform(cfg.output_dir,platform);
    output.search = run_main_experiment(cfg);
    timed = cfg;
    timed.case_ids = cfg.case_ids;
    output.reference = run_baselines(timed);
    platform.completed_local = datestr(now,31);
    platform.status = 'complete';
    save_timing_platform(cfg.output_dir,platform);
    fprintf('Timing platform: %s\n',output.platform_file);
end

function cfg = smoke_settings(cfg)
%SMOKE_SETTINGS Tiny budgets for Run_Paper('smoke'): the whole pipeline in about an hour.
%   The numbers it produces are NOT results of the paper.
    cfg.is_smoke = true;
    cfg.results_dir = fullfile(cfg.results_dir,'smoke');
    cfg.case_ids = {'N5_G1','N5_G2'};
    cfg.alpha_levels = cfg.alpha0;
    cfg.generations = 2;
    cfg.model.fusion.null_power = 7;
    cfg.model.fusion.signal_power = 8;
    cfg.table1_pairs = {'N5_G1',cfg.alpha0; 'N5_G2',cfg.alpha0};
    cfg.table1_seeds = 2;
    cfg.exhaustive = struct('coarse_points',4,'fine_points',3,'top_cells',5,'polish_cells',2);
    cfg.budget_case = 'N5_G1';
    cfg.budget_checkpoints = [2 4];
    cfg.budget_seeds = 1:2;
    cfg.sweep_seeds = 1:2;
    cfg.scnr_case_ids = {'N5_G1','N5_G2'};
    cfg.scnr_offsets_db = [-2 0];
    cfg.scnr_offsets_g1_db = [-2 0];
    cfg.pd08_pilot_seeds = 101:102;
    cfg.pd08_max_iterations = 2;
    cfg.random.n_stations = 5;
    cfg.random.n_scenarios = 2;
    cfg.random.max_np = 4;
    cfg.random.max_kn = 4;
    cfg.random.max_de = 3;
    cfg.mismatch_cases = {'N5_G1','N5_G2'};
    cfg.mismatch_db = [-3 0 3];
    cfg.mismatch_seeds = 1;
    cfg.timing_seeds = 1:2;
end

function path = save_timing_platform(destination,platform)
    if ~isfolder(destination)
        [ok,msg] = mkdir(destination);
        assert(ok,'%s',msg);
    end
    path = fullfile(destination,'timing_platform.json');
    temporary = [tempname(destination),'.json'];
    [file,msg] = fopen(temporary,'wb');
    assert(file >= 0,'Cannot write timing platform file: %s',msg);
    closeFile = onCleanup(@() fclose(file));
    contents = unicode2native([jsonencode(platform),newline],'UTF-8');
    count = fwrite(file,contents,'uint8');
    clear closeFile
    assert(count == numel(contents),'Cannot finish writing %s.',temporary);
    [ok,msg] = movefile(temporary,path,'f');
    assert(ok,'%s',msg);
end

function cfg = experiment_options(cfg,mode,options)
%EXPERIMENT_OPTIONS Settings of one stage: scenarios, false-alarm levels, seeds, methods, folders.
    cfg.mode = mode;
    cfg.output_dir = char(option(options,'output_dir',fullfile(cfg.results_dir,mode)));
    cfg.alphas = cfg.alpha0;
    cfg.seeds = 1;
    cfg.seeds_user = [];
    cfg.factors = 1;
    cfg.methods = {'DE'};
    cfg.resume = cfg.resume_existing_results;      % saved runs with identical settings are reused
    cfg.save_result = true;
    cfg.pbpo_start = [];
    cfg.smoke = cfg.is_smoke;
    cfg.scenario_first = [];
    cfg.scenario_last = [];
    cfg = operating_point_setup(cfg,mode);
    cfg.check_options = option(options,'check_options',cfg.check_options);
    tableAlphas = unique(cell2mat(cfg.table1_pairs(:,2))).';
    switch mode
        case 'pd08'
            cfg.alphas = tableAlphas;
            cfg.seeds = cfg.pd08_pilot_seeds;
        case 'solvers'
            cfg.alphas = tableAlphas;
            cfg.methods = cfg.table1_methods;
        case 'exhaustive'
            cfg.case_ids = {cfg.exhaustive_case};
        case 'budget'
            cfg.case_ids = {cfg.budget_case};
            cfg.alphas = cfg.budget_alphas;
            cfg.generations = max(cfg.budget_checkpoints);
            cfg.seeds = cfg.budget_seeds;
        case 'random'
            cfg.scenario_first = option(options,'scenario_first',[]);
            cfg.scenario_last = option(options,'scenario_last',[]);
            if isfield(options,'n_scenarios') && ~isempty(options.n_scenarios)
                cfg.random.n_scenarios = options.n_scenarios;
            end
            if isfield(options,'stations') && ~isempty(options.stations)
                cfg.random.n_stations = options.stations;
            end
        case 'mismatch'
            cfg.case_ids = cfg.mismatch_cases;
            cfg.seeds = cfg.mismatch_seeds;
        case 'timing'
            modeOption = option(options,'timing_mode','all');
            validatestring(modeOption,{'all'},mfilename,'timing_mode');
            cfg.seeds = cfg.timing_seeds;
            cfg.resume = false;
        case 'scnr'
            cfg.case_ids = cfg.scnr_case_ids;
            cfg.seeds = cfg.sweep_seeds;
            cfg.generations = option(options,'generations',cfg.generations);
            cfg.scnr_offsets_user = isfield(options,'scnr_offsets_db') && ~isempty(options.scnr_offsets_db);
            cfg.scnr_offsets_db = option(options,'scnr_offsets_db',cfg.scnr_offsets_db);
            validateattributes(cfg.scnr_offsets_db,{'numeric'},{'vector','nonempty','real','finite'}, ...
                mfilename,'scnr_offsets_db');
            cfg.scnr_offsets_db = unique(double(cfg.scnr_offsets_db(:).'));
    end
    % Search kernel: the Sobol points of the G2 search integrals are multiplied by
    % 2^search_level. cfg.search_level (Config_Paper.m) applies to every stage
    % except the SCNR sweep, which uses the standard grid unless the option
    % search_level is given (refined sweep points).
    defaultLevel = cfg.search_level;
    if strcmp(mode,'scnr'), defaultLevel = 0; end
    cfg.search_level = option(options,'search_level',defaultLevel);
    validateattributes(cfg.search_level,{'numeric'},{'scalar','integer','>=',0,'<=',4}, ...
        mfilename,'search_level');
    cfg.model.fusion.null_power = cfg.model.fusion.null_power+cfg.search_level;
    cfg.model.fusion.signal_power = cfg.model.fusion.signal_power+cfg.search_level;
    if isfield(options,'case_id')
        cfg.case_ids = {validatestring(options.case_id,cfg.case_ids,mfilename,'case_id')};
    end
    if isfield(options,'alpha')
        validateattributes(options.alpha,{'numeric'},{'scalar','real','finite','positive'});
        [gap,index] = min(abs(cfg.alphas-options.alpha));
        assert(gap <= 1e-12*options.alpha,'The alpha level is unavailable for this stage.');
        cfg.alphas = cfg.alphas(index);
    end
    if isfield(options,'seeds') && ~any(strcmp(mode,{'timing','baseline'}))
        validateattributes(options.seeds,{'numeric'},{'scalar','integer','>=',1,'<=',100});
        cfg.seeds = 1:options.seeds;
        cfg.seeds_user = options.seeds;
    end
    if isfield(options,'generations') && ~strcmp(mode,'scnr')
        cfg.generations = options.generations;
    end
    validateattributes(cfg.generations,{'numeric'},{'scalar','integer','nonnegative','finite'});
    validateattributes(cfg.resume,{'logical'},{'scalar'});
    validateattributes(cfg.check_options,{'struct'},{'scalar'});
    if strcmp(mode,'scnr') && ...
            (~isfield(options,'output_dir') || isempty(options.output_dir)) && ...
            any(isfield(options,{'case_id','scnr_offsets_db','seeds','generations','check_options','search_level'}))
        cfg.output_dir = custom_scnr_directory(cfg);
    end
end

function cfg = operating_point_setup(cfg,mode)
%OPERATING_POINT_SETUP Strongest-station SCNR at PD = 0.80 of every scenario and alpha.
%   The stages after pd08 read <results_dir>/pd08/operating_points.csv, which
%   Run_Paper('pd08') writes. The SCNR sweep, the pd08 calibration and the random
%   scenarios set the SCNR themselves.
    cfg.operating_points = [];
    cfg.operating_file = '';
    if any(strcmp(mode,{'pd08','scnr','random'})), return, end
    candidate = fullfile(cfg.results_dir,'pd08','operating_points.csv');
    if isfile(candidate)
        cfg.operating_file = candidate;
        cfg.operating_points = readtable(candidate);
        fprintf('Operating points: %s\n',candidate);
    else
        error('Run_Paper:NoOperatingPoint', ...
            'No operating points found. Run Run_Paper(''pd08'') first; it writes %s.',candidate);
    end
end

function destination = custom_scnr_directory(cfg)
    % A filtered sweep owns its summary and checkpoints.
    settings = struct('cases',{cfg.case_ids},'alpha',cfg.alphas, ...
        'offsets',cfg.scnr_offsets_db,'seeds',cfg.seeds, ...
        'generations',cfg.generations,'verification',orderfields(cfg.check_options));
    if any(cellfun(@(c) strcmp(c(end-1:end),'G1'),cfg.case_ids))
        settings.offsets_g1 = cfg.scnr_offsets_g1_db;
    end
    if isfield(cfg,'search_level') && cfg.search_level > 0
        settings.search_level = cfg.search_level;
    end
    encoded = jsonencode(settings);
    if exist('OCTAVE_VERSION','builtin')
        id = hash('sha256',encoded);
    else
        digester = java.security.MessageDigest.getInstance('SHA-256');
        digester.update(typecast(unicode2native(encoded,'UTF-8'),'int8'));
        digest = typecast(digester.digest(),'uint8');
        id = lower(reshape(dec2hex(digest,2).',1,[]));
    end
    destination = fullfile(cfg.results_dir,[cfg.mode '_custom'],id(1:16));
end

function value = option(options,name,fallback)
    value = fallback;
    if isfield(options,name) && ~isempty(options.(name)), value = options.(name); end
end
