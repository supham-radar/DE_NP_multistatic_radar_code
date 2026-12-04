function output = load_results(source, experiment)
%LOAD_RESULTS Read saved MAT checkpoints without starting a search.

    if ~isfolder(source)
        error('Run_Paper:MissingResults', 'Results folder does not exist: %s',source);
    end
    if any(strcmp(experiment,{'scnr','scnr_quick'}))
        file = fullfile(source,'scnr_results.mat');
        if ~isfile(file)
            error('Run_Paper:MissingResults', ...
                'No completed SCNR sweep in %s. Completed points are saved in scnr.csv.',source);
        end
        saved = load(file,'output','names','rows','points');
        output = saved.output;
        output.csv_file = fullfile(source,'scnr.csv');
        output.mat_file = file;
        output.output_dir = source;
        output.columns = saved.names;
        output.rows = saved.rows;
        output.points = saved.points;
        return
    end
    output = struct('experiment',experiment,'output_dir',source, ...
        'records',struct([]),'references',{{}});
    if ~strcmp(experiment,'baseline')
        output.records = read_search_records(source);
    end
    if any(strcmp(experiment,{'baseline','timing'}))
        file = fullfile(source,'baseline_records.mat');
        if isfile(file)
            saved = load(file,'results');
            output.references = saved.results;
        end
    end
    if isempty(output.records) && isempty(output.references)
        error('Run_Paper:MissingResults', 'No saved records were found in %s.',source);
    end
    output.n_runs = numel(output.records);
    output.n_reference_runs = nnz(~cellfun('isempty',output.references));
    fprintf('Loaded %d search runs and %d reference runs from %s.\n', ...
        output.n_runs,output.n_reference_runs,source);
end

function records = read_search_records(source)
    % Read committed run files first. They may be newer than the summary.
    paths = dir(fullfile(source,'runs','*','a*','factor*','*.mat'));
    isRun = ~cellfun('isempty',regexp({paths.name}, ...
        '^(DE|PSO|CMAES|PBPO)_\d+\.mat$','once'));
    paths = paths(isRun);
    if isempty(paths)
        records = struct([]);
        file = fullfile(source,'main_results.mat');
        if ~isfile(file), file = fullfile(source,'records.mat'); end
        if isfile(file)
            saved = load(file,'records');
            records = saved.records;
        end
        return
    end
    rows = cell(1,numel(paths));
    for k = 1:numel(paths)
        item = load(fullfile(paths(k).folder,paths(k).name),'record');
        rows{k} = item.record;
    end
    records = [rows{:}];
end
