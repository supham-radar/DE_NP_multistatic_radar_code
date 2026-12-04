function write_results_csv(path, names, rows)
%WRITE_RESULTS_CSV Write a full-precision CSV for MATLAB report generation.
    temporary = [tempname(fileparts(path)) '.csv'];
    f = fopen(temporary,'w');
    assert(f >= 0, 'Unable to open %s.', temporary);
    closeFile = onCleanup(@() fclose(f));
    fprintf(f, '%s\n', strjoin(names, ','));
    for i = 1:size(rows,1)
        fields = cell(1,numel(names));
        for j = 1:numel(names)
            x = rows{i,j};
            if ischar(x)
                fields{j} = ['"' strrep(x,'"','""') '"'];
            else
                fields{j} = sprintf('%.17g', double(x));
            end
        end
        fprintf(f, '%s\n', strjoin(fields, ','));
    end
    clear closeFile
    [ok,msg] = movefile(temporary,path,'f');
    assert(ok, '%s', msg);
end
