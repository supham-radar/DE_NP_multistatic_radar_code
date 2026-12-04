function info = collect_system_info()
%COLLECT_SYSTEM_INFO Read hardware and MATLAB metadata for timing reports.
% Unavailable hardware values are empty text or NaN (JSON null).

    info = struct('matlab_version',version, 'matlab_release','', ...
        'computer',computer, 'os','', 'cpu_model','', 'cpu_max_mhz',NaN, ...
        'physical_cores',NaN, 'logical_processors',NaN, ...
        'ram_bytes',NaN, 'ram_gib',NaN);
    try
        info.matlab_release = version('-release');
    catch
        % MATLAB-compatible runtimes may omit the release identifier.
    end
    try
        info.os = system_dependent('getos');
    catch
        % The operating-system queries below can supply the description.
    end

    if ispc
        info = collect_windows(info);
    elseif ismac
        info.cpu_model = read_command('sysctl -n machdep.cpu.brand_string');
        info.cpu_max_mhz = positive_number(read_command('sysctl -n hw.cpufrequency_max')) / 1e6;
        info.physical_cores = positive_number(read_command('sysctl -n hw.physicalcpu'));
        info.logical_processors = positive_number(read_command('sysctl -n hw.logicalcpu'));
        info.ram_bytes = positive_number(read_command('sysctl -n hw.memsize'));
        if isempty(info.os), info.os = ['macOS ' read_command('sw_vers -productVersion')]; end
    elseif isunix
        info.cpu_model = read_command( ...
            'sed -n ''s/^model name[[:space:]]*:[[:space:]]*//p'' /proc/cpuinfo 2>/dev/null | head -n 1');
        if isempty(info.cpu_model)
            info.cpu_model = read_command( ...
                'LC_ALL=C lscpu 2>/dev/null | sed -n ''s/^Model name:[[:space:]]*//p'' | head -n 1');
        end
        info.cpu_max_mhz = positive_number(read_command( ...
            'LC_ALL=C lscpu 2>/dev/null | sed -n ''s/^CPU max MHz:[[:space:]]*//p'' | head -n 1'));
        info.physical_cores = positive_number(read_command( ...
            'lscpu -p=Core,Socket 2>/dev/null | grep -E ''^[0-9]+,[0-9]+$'' | sort -u | wc -l'));
        info.logical_processors = positive_number(read_command('getconf _NPROCESSORS_ONLN'));
        info.ram_bytes = 1024 * positive_number(read_command( ...
            'awk ''/^MemTotal:/ {print $2; exit}'' /proc/meminfo'));
        if isempty(info.os), info.os = read_command('uname -sr'); end
    end
    info.ram_gib = info.ram_bytes / 2^30;
end

function info = collect_windows(info)
    % Select CPU, memory, and Windows fields for the timing report.
    command = ['powershell -NoLogo -NoProfile -NonInteractive -Command "' ...
        '$ErrorActionPreference = ''Stop''; ' ...
        '$cpu = @(Get-CimInstance -ClassName Win32_Processor); ' ...
        '$os = Get-CimInstance -ClassName Win32_OperatingSystem; ' ...
        '$machine = Get-CimInstance -ClassName Win32_ComputerSystem; ' ...
        '[pscustomobject]@{ ' ...
        'cpu_model = (($cpu | Select-Object -ExpandProperty Name -Unique) -join ''; ''); ' ...
        'cpu_max_mhz = ($cpu | Measure-Object -Property MaxClockSpeed -Maximum).Maximum; ' ...
        'physical_cores = ($cpu | Measure-Object -Property NumberOfCores -Sum).Sum; ' ...
        'logical_processors = ($cpu | Measure-Object -Property NumberOfLogicalProcessors -Sum).Sum; ' ...
        'ram_bytes = $machine.TotalPhysicalMemory; ' ...
        'os = ($os.Caption + '' '' + $os.Version) ' ...
        '} | ConvertTo-Json -Compress"'];
    out = read_command(command);
    if isempty(out), return; end
    try
        hardware = jsondecode(out);
    catch
        return
    end
    if ~isstruct(hardware) || ~isscalar(hardware), return; end
    if isfield(hardware,'cpu_model') && ischar(hardware.cpu_model)
        info.cpu_model = strtrim(hardware.cpu_model);
    end
    if isfield(hardware,'os') && ischar(hardware.os) && ~isempty(strtrim(hardware.os))
        info.os = strtrim(hardware.os);
    end
    fields = {'cpu_max_mhz','physical_cores','logical_processors','ram_bytes'};
    for k = 1:numel(fields)
        field = fields{k};
        if isfield(hardware,field)
            info.(field) = positive_number(hardware.(field));
        end
    end
end

function text = read_command(command)
    text = '';
    try
        [status,out] = system(command);
        if status == 0, text = strtrim(out); end
    catch
        % Timing can still be recorded if a platform tool is unavailable.
    end
end

function value = positive_number(value)
    if ischar(value), value = str2double(value); end
    if ~isnumeric(value) || ~isreal(value) || ~isscalar(value) || ~isfinite(value) || value <= 0
        value = NaN;
    end
end
