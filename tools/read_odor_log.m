function [stim, info] = read_odor_log(filename, fs, opts)
%READ_ODOR_LOG  Read the odor-system log and return its trials and
%   stimulation windows, by default in absolute frames of one continuous
%   acquisition.
%
%   [stim, info] = read_odor_log(filename, fs)
%   [stim, info] = read_odor_log(filename, fs, 'ini', inifile, 'quiet', true)
%
%   The log (<subjectID>_odor.csv) has one row per phase, e.g.
%       Framecount,V1,...,V8,Phase duration,timestamp,ini file
%       0,0,0,0,0,0,0,0,1,30,20:09:07,odorexp007.ini     <- trial 1, baseline
%       230,1,0,0,0,0,0,0,0,20,20:09:37,                 <- odor (valve 1)
%       384,0,0,0,0,0,0,0,1,60,20:09:57,                 <- after-valve time
%       844,0,0,0,0,0,0,0,1,10,20:10:57,                 <- time after trial
%       1,0,0,0,0,0,0,0,1,30,20:11:07,                   <- trial 2 (counter reset)
%   Framecount is the ScanImage frame count at the phase start, counted from
%   the start of the current (virtual) trial; it resets at every trial.
%   A new trial starts wherever Framecount decreases.
%
%   Absolute frames are built cumulatively from the logged frame counts.
%   The only phase whose frame length is not logged is the last phase of
%   each trial (no later count in that trial): its length is inferred as
%   round(Phase duration * fs).
%
%   With 'continuous' false (one independently triggered movie file per
%   trial) nothing is accumulated or inferred: frames are relative to the
%   start of each trial's own file, and unlogged phase ends are NaN.
%
% INPUTS
%   filename : path of the odor log (csv)
%   fs       : imaging framerate [Hz]
%   opts.ini : path of the odor-system ini file. Default: the file named
%              in the log's 'ini file' column, looked up next to the log.
%              Only used for consistency checks (and the default valve).
%   opts.continuous : trials follow each other in one acquisition (default
%              true), see above
%   opts.quiet : do not issue warnings (they are still returned in
%              info.issues)
%
% OUTPUTS
%   stim : table, one row per virtual trial, with absolute 1-based frame
%          indices into the concatenation of all movie chunks
%            trialnum      virtual trial number (1..n)
%            odor_channel  number of the odor valve opened in the trial
%                          (NaN if no odor valve opens)
%            frame_onset   first frame of the odor-valve phase
%            frame_offset  last frame of the odor-valve phase
%            trial_start   first frame of the trial
%            trial_end     last frame of the trial
%            start_time    timestamp of the trial start (as logged)
%   info : struct with fields
%            total_frames  frames spanned by all trials (= stim.trial_end(end))
%            fs_log        framerate implied by the logged frame counts and
%                          phase durations [Hz]
%            default_valve valve open outside of stimulation (carrier)
%            phases        table, one row per logged phase, with absolute
%                          start/end frames
%            ini           parsed ini (struct of char values, [] if none)
%            ini_file      path of the ini file used ('' if none)
%            issues        cell array of consistency warnings

arguments
    filename char
    fs (1,1) double {mustBePositive}
    opts.ini char = ''
    opts.continuous (1,1) logical = true
    opts.quiet logical = false
end

issues = {};

%% read the log (all columns as text, converted below)
io = detectImportOptions(filename, 'FileType','text', 'Delimiter',',', ...
    'VariableNamingRule','preserve');
io = setvartype(io, 'char');
T = readtable(filename, io);
names = T.Properties.VariableNames;
if height(T) == 0
    error('read_odor_log:empty', 'The odor log has no rows: %s', filename);
end

fc  = toNum(T{:, findcol('^frame\s*count$', true)}, 'Framecount');
dur = toNum(T{:, findcol('^phase\s*duration', true)}, 'Phase duration');

isvalve = ~cellfun(@isempty, regexp(names, '^V\d+$', 'once'));
if ~any(isvalve)
    error('read_odor_log:format', 'No valve columns (V1, V2, ...) in %s', filename);
end
valvenum = cellfun(@(n) str2double(n(2:end)), names(isvalve));
V = toNum(T{:, isvalve}, 'valve state');
if any(V(:) ~= 0 & V(:) ~= 1)
    error('read_odor_log:format', 'Valve states must be 0 or 1 in %s', filename);
end
V = logical(V);

tcol = findcol('^time\s*stamp$', false);
if isempty(tcol); timestamps = repmat({''}, height(T), 1);
else; timestamps = T{:, tcol}; end

%% ini file (optional)
ini = []; ini_file = opts.ini;
if isempty(ini_file)
    icol = findcol('^ini', false);
    if ~isempty(icol)
        entries = strtrim(T{:, icol});
        entries = entries(~cellfun(@isempty, entries));
        if ~isempty(entries)
            ini_file = fullfile(fileparts(filename), entries{1});
        end
    end
end
if ~isempty(ini_file)
    if isfile(ini_file)
        ini = readIni(ini_file);
    else
        issue('ini file %s not found: protocol consistency is not checked.', ini_file);
        ini_file = '';
    end
end

%% default (carrier) valve
default_valve = [];
if ~isempty(ini) && isfield(ini, 'Default_valve')
    default_valve = str2double(ini.Default_valve);
end
if isempty(default_valve) || isnan(default_valve)
    open1 = valvenum(V(1,:));
    if ~isscalar(open1)
        error('read_odor_log:defaultValve', ['Cannot infer the default valve: the first ' ...
            'row of %s does not have exactly one open valve, and no ini gives it.'], filename);
    end
    default_valve = open1;
end
isodor = valvenum ~= default_valve;

%% split into virtual trials (the frame counter resets at each trial)
newtrial = [true; diff(fc) < 0];
trial = cumsum(newtrial);
ntrials = trial(end);

% absolute (0-based) frame at which each phase starts
nrows = height(T);
phase_start0 = nan(nrows,1);
phase_len = nan(nrows,1);
S = 0; % 0-based absolute frame of the trial's frame-counter zero
[trial_start, trial_end, frame_onset, frame_offset, odor_channel] = deal(nan(ntrials,1));
start_time = cell(ntrials,1);
for k = 1:ntrials
    r = find(trial == k);
    if ~opts.continuous; S = 0; end % each trial starts its own file
    phase_start0(r) = S + fc(r);
    phase_len(r(1:end-1)) = diff(fc(r));
    if opts.continuous
        phase_len(r(end)) = round(dur(r(end)) * fs); % not logged: inferred
    end
    trial_start(k) = S + 1;
    S = S + fc(r(end)) + phase_len(r(end));
    trial_end(k) = S;
    start_time{k} = timestamps{r(1)};

    % stimulation window: the phase(s) in which an odor valve is open
    sr = r(any(V(r, isodor), 2));
    if isempty(sr)
        issue('Trial %d: no odor valve opens.', k);
        continue
    end
    if numel(sr) > 1
        issue('Trial %d: %d phases with an open odor valve; the first one is used.', k, numel(sr));
        sr = sr(1);
    end
    open = valvenum(V(sr,:) & isodor);
    if ~isscalar(open)
        error('read_odor_log:valves', 'Trial %d: several odor valves open at once (%s).', ...
            k, mat2str(open));
    end
    odor_channel(k) = open;
    frame_onset(k)  = phase_start0(sr) + 1;
    frame_offset(k) = phase_start0(sr) + phase_len(sr);
end

stim = table((1:ntrials)', odor_channel, frame_onset, frame_offset, ...
    trial_start, trial_end, start_time, 'VariableNames', ...
    {'trialnum','odor_channel','frame_onset','frame_offset', ...
    'trial_start','trial_end','start_time'});

phases = table(trial, phase_start0+1, phase_start0+phase_len, dur, V, ...
    'VariableNames', {'trial','frame_start','frame_end','duration_s','valves'});

%% consistency checks
% framerate implied by the logged phases (those whose length is logged)
logged = ~[newtrial(2:end); true];
fs_log = NaN;
if any(logged) && sum(dur(logged)) > 0
    fs_log = sum(phase_len(logged)) / sum(dur(logged));
    if abs(fs_log - fs) / fs > 0.01
        issue(['Logged frame counts imply %.3f Hz, but the framerate is %.3f Hz: the ' ...
            'inferred (unlogged) phase lengths will be off.'], fs_log, fs);
    end
end
% logged phase lengths vs logged durations
dev = abs(phase_len(logged) - dur(logged)*fs);
if any(dev > 2)
    rl = find(logged);
    issue('Phases whose logged frame count deviates >2 frames from duration*fs: rows %s.', ...
        mat2str(rl(dev > 2)' + 1)); % +1: csv header line
end
% protocol in the ini vs the log
if ~isempty(ini)
    if isfield(ini, 'Valve_order_list')
        order = str2double(strsplit(ini.Valve_order_list, ';'));
        order = order(~isnan(order));
        n = min(numel(order), ntrials);
        if numel(order) ~= ntrials
            issue('The ini lists %d trials, the log has %d.', numel(order), ntrials);
        end
        if ~isequaln(order(1:n)', odor_channel(1:n))
            issue('Valve order in the log (%s) differs from the ini (%s).', ...
                mat2str(odor_channel'), mat2str(order));
        end
    end
    if isfield(ini, 'Time_after_trials')
        tat = str2double(strsplit(ini.Time_after_trials, ';'));
        lastdur = dur([find(newtrial(2:end)); nrows]);
        n = min(numel(tat), ntrials);
        if any(abs(tat(1:n)' - lastdur(1:n)) > 0)
            issue('Duration of the last phase of each trial differs from "Time after trials" in the ini.');
        end
    end
end

info.total_frames = trial_end(end);
info.fs_log = fs_log;
info.default_valve = default_valve;
info.phases = phases;
info.ini = ini;
info.ini_file = ini_file;
info.issues = issues;

%% ------------------------------------------------------------------------

    function c = findcol(pattern, required)
        c = find(~cellfun(@isempty, regexpi(strtrim(names), pattern, 'once')), 1);
        if isempty(c) && required
            error('read_odor_log:format', 'No column matching "%s" in %s (columns: %s)', ...
                pattern, filename, strjoin(names, ', '));
        end
    end

    function x = toNum(c, what)
        x = str2double(c);
        if any(isnan(x(:)))
            error('read_odor_log:format', 'Non-numeric %s values in %s', what, filename);
        end
    end

    function issue(fmt, varargin)
        msg = sprintf(fmt, varargin{:});
        issues{end+1} = msg;
        if ~opts.quiet; warning('read_odor_log:check', '%s', msg); end
    end
end

function ini = readIni(f)
% minimal ini reader: 'key = "value"' lines -> struct of char values
% (keys made valid field names, e.g. 'Valve order list' -> Valve_order_list)
ini = struct();
L = splitlines(fileread(f));
for i = 1:numel(L)
    tok = regexp(L{i}, '^\s*([^=\[;#][^=]*?)\s*=\s*"?([^"]*)"?\s*$', 'tokens', 'once');
    if isempty(tok); continue; end
    key = matlab.lang.makeValidName(regexprep(strtrim(tok{1}), '\s+', '_'));
    ini.(key) = strtrim(tok{2});
end
end
