function [isbadframe, selection] = runBadPeriodInference(datadir, opts)
%RUNBADPERIODINFERENCE  frameQC on all trials of a folder + bad period selection GUI.
%
%   [isbadframe, selection] = runBadPeriodInference(datadir)
%   [isbadframe, selection] = runBadPeriodInference(datadir, Name, Value, ...)
%
%   1. Finds the movies in datadir matching 'pattern' (default: the
%      original .tif/.tiff stacks, e.g. datadir = <S>/orig_trials):
%        .tif / .tiff stacks, loaded with Movie(filename). As in
%                     Subject.Tiff2Movie, their pre-existing bad periods are
%                     the rows of prior_csv whose column 1 is the trial
%                     POSITION (rank of the trial number parsed from the
%                     file name). Stacks without a parsable trial number are
%                     skipped, like in Subject.filelist;
%        .mat         files containing a variable 'movie' (Movie object),
%                     loaded as saved (movie.badperiods is kept).
%      Other files are skipped.
%   2. By default, rigidly registers each movie (shifts from CLAHE frames,
%      applied to raw, see bpi_rigidRegister), so that frames that are only
%      rigidly displaced are not labeled bad. Then runs frameQC on each of
%      them in a parfor loop and writes <qc_dir>/<movie file name><flag>.mat
%      (with the rigid shifts in variable 'rigidreg'). Files that already
%      exist are only read, unless force_overwrite is true or they were
%      computed with a different rigid_registration setting; for .tif
%      stacks, their pre-existing bad periods are updated from prior_csv.
%   3. Opens badPeriodSelector on all frameQC outputs (concatenated
%      trials), to set the threshold and to view and manually edit the
%      resulting bad periods. 'Save and Close' writes ONE common output file (outfile)
%      and the bad periods as <subject>_badperiods.csv (csvfile).
%
% NAME-VALUE OPTIONS
%   rigid_registration : rigid registration before frameQC (default true).
%                     Uses reference_img if given (recommended: the
%                     subject's raw reference, Subject.reference_img), else
%                     each movie's time average.
%   csvfile         : bad periods CSV, same format as <subject>_badperiods.csv
%                     in orig_trials ("trial,start,end", trial = POSITION
%                     1..N by trial number among the movies in datadir, so
%                     datadir must hold all trials of the subject).
%                     Default <datadir>/<subject_id>_badperiods.csv; an
%                     existing file is backed up first (so with
%                     datadir = orig_trials, the file read by Subject is
%                     replaced, and the old one kept as *.bak.csv).
%   write_csv       : write csvfile on 'Save and Close' (default true).
%   prior_csv       : bad periods CSV giving the pre-existing bad periods of
%                     .tif stacks (default: csvfile, read before it is
%                     replaced). Missing file = no pre-existing bad periods.
%   subject_id      : used for the default csvfile name (default: name of
%                     the parent folder of datadir, i.e. <S> in <S>/orig_trials).
%   smoothing       : temporal movmean window passed to frameQC (default 1).
%   force_overwrite : recompute frameQC outputs that already exist (default false).
%   qc_dir          : folder for the frameQC outputs (default <datadir>/frameQC).
%   outfile         : common output file (default <datadir>/badPeriodSelection.mat).
%   pattern         : file pattern(s) for the movies, char or cellstr
%                     (default {'*.tif','*.tiff'}; '*.mat' for Movie files).
%                     Movies must have unique file names (without extension),
%                     since this name determines the frameQC output file.
%   flag            : frameQC filename suffix (default '_frameQC').
%   use_parallel    : use parfor workers (default true). With false, or if
%                     the Parallel Computing Toolbox is unavailable, the
%                     loop runs serially.
%   reference_img, metrics, border_px, spatial_bin, gradient_sigma,
%   min_valid_frac  : passed to frameQC (see frameQC).
%   inner_tolerance : bad periods separated by fewer than this many good
%                     frames are bridged (default 10).
%   refractory_period : frames added at the end of each bad period, after
%                     bridging (default 2).
%   min_accepted_overlap : frames with less than this fraction (0-1) of the
%                     reference in view after the rigid registration are bad
%                     (default 0.8). No effect with rigid_registration = false.
%                     These three are initial values, adjustable in the GUI.
%   max_display, metric, threshold : passed to badPeriodSelector.
%
% OUTPUTS
%   see badPeriodSelector. Empty if the GUI is closed without saving.
%
% Note: each worker holds one full movie (as double) plus its similarity
% matrices in memory. Reduce the number of workers or use spatial_bin if
% memory is limited.
%
% See also FRAMEQC, BADPERIODSELECTOR.
arguments
    datadir char
    opts.rigid_registration (1,1) logical = true
    opts.csvfile char = ''
    opts.write_csv (1,1) logical = true
    opts.prior_csv char = ''
    opts.subject_id char = ''
    opts.smoothing (1,1) double {mustBeInteger, mustBePositive} = 1
    opts.force_overwrite (1,1) logical = false
    opts.qc_dir char = ''
    opts.outfile char = ''
    opts.pattern = {'*.tif', '*.tiff'}
    opts.flag char = '_frameQC'
    opts.use_parallel (1,1) logical = true
    opts.reference_img double = []
    opts.metrics = bpi_metricNames()
    opts.border_px (1,1) double {mustBeInteger, mustBeNonnegative} = 0
    opts.spatial_bin (1,1) double {mustBeInteger, mustBePositive} = 1
    opts.gradient_sigma (1,1) double {mustBeNonnegative} = 1
    opts.min_valid_frac (1,1) double = 0.5
    opts.max_display (1,1) double {mustBeInteger, mustBePositive} = 2500
    opts.metric char = ''
    opts.threshold double = []
    opts.inner_tolerance (1,1) double {mustBeInteger, mustBeNonnegative} = 10
    opts.refractory_period (1,1) double {mustBeInteger, mustBeNonnegative} = 2
    opts.min_accepted_overlap (1,1) double {mustBeInRange(opts.min_accepted_overlap, 0, 1)} = 0.8
end

if ~isfolder(datadir)
    error('runBadPeriodInference:noDir', 'Folder not found: %s', datadir);
end
qcdir = opts.qc_dir;
if isempty(qcdir)
    qcdir = fullfile(datadir, 'frameQC');
end
if ~isfolder(qcdir)
    mkdir(qcdir);
end
outfile = opts.outfile;
if isempty(outfile)
    outfile = fullfile(datadir, 'badPeriodSelection.mat');
end
csvfile = opts.csvfile;
if isempty(csvfile)
    sid = opts.subject_id;
    if isempty(sid)
        d = dir(datadir);   % d(1).folder: absolute path of datadir
        [~, sid] = fileparts(fileparts(d(1).folder));
    end
    if isempty(sid); sid = 'subject'; end
    csvfile = fullfile(datadir, [sid '_badperiods.csv']);
end
metrics = cellstr(string(opts.metrics(:)'));

% ------------------------------------------------------- find movies
patterns = cellstr(string(opts.pattern(:)'));
movfiles = {};
for j = 1:numel(patterns)
    d = dir(fullfile(datadir, patterns{j}));
    d = d(~[d.isdir]);
    movfiles = [movfiles; arrayfun(@(s) fullfile(s.folder, s.name), d(:), 'UniformOutput', false)]; %#ok<AGROW>
end
movfiles = unique(movfiles);     % sorted, without duplicates from overlapping patterns
isUsable = false(numel(movfiles), 1);
for i = 1:numel(movfiles)
    switch movieFileType(movfiles{i})
        case 'mat'
            try
                w = whos('-file', movfiles{i});
                isUsable(i) = any(strcmp({w.name}, 'movie'));
            catch
                isUsable(i) = false;
            end
        case 'tif'
            isUsable(i) = true;
    end
end
if any(~isUsable)
    fprintf('Skipping %d file(s) that are neither .mat with a ''movie'' variable nor .tif/.tiff.\n', ...
        nnz(~isUsable));
end
movfiles = movfiles(isUsable);

% unique file names (they determine the frameQC output files)
[~, stems] = cellfun(@fileparts, movfiles, 'UniformOutput', false);
[ustems, ~, ic] = unique(stems);
dup = accumarray(ic, 1) > 1;
if any(dup)
    error('runBadPeriodInference:duplicateNames', ...
        ['Several movies share the same file name (e.g. a .mat and a .tif of the same trial): %s.\n' ...
         'Restrict ''pattern'' so that each trial is matched once.'], strjoin(ustems(dup), ', '));
end

% trial positions (rank of the trial number), as in Subject.filelist
pos = bpi_trialPositions(movfiles);
istif = strcmp(cellfun(@movieFileType, movfiles, 'UniformOutput', false), 'tif');
noTrial = istif & isnan(pos);
if any(noTrial)
    [~, n] = cellfun(@fileparts, movfiles(noTrial), 'UniformOutput', false);
    fprintf('Skipping %d .tif file(s) without a parsable trial number: %s\n', ...
        nnz(noTrial), strjoin(n, ', '));
    movfiles = movfiles(~noTrial);
    stems = stems(~noTrial);
    pos = pos(~noTrial);
    istif = istif(~noTrial);
end
if isempty(movfiles)
    error('runBadPeriodInference:noMovies', ...
        'No movies (.mat with a ''movie'' variable, or .tif/.tiff) in %s matching %s.', ...
        datadir, strjoin(patterns, ', '));
end
nmov = numel(movfiles);

% pre-existing bad periods of the .tif stacks (.mat movies carry their own)
priorcsv = opts.prior_csv;
if isempty(priorcsv); priorcsv = csvfile; end
prior = bpi_readBadperiodsCSV(priorcsv);
if any(istif)
    fprintf('Pre-existing bad periods of the .tif stacks: %d period(s) from %s\n', ...
        size(prior, 1), priorcsv);
end
priorbp = cell(nmov, 1);
for i = find(istif)'
    bp = prior(prior(:, 1) == pos(i), :);
    if ~isempty(bp); priorbp{i} = bp; end
end

qcfiles = cellfun(@(st) fullfile(qcdir, [st opts.flag '.mat']), stems, 'UniformOutput', false);

% ------------------------------------------- decide what to (re)compute
todo = true(nmov, 1);
if ~opts.force_overwrite
    for i = 1:nmov
        if ~isfile(qcfiles{i}); continue; end
        try
            s = load(qcfiles{i}, 'qc');
            % a different registration means different input movies: recompute
            w = whos('-file', qcfiles{i});
            if any(strcmp({w.name}, 'rigidreg')) ~= opts.rigid_registration
                fprintf('frameQC file computed with rigid_registration = %d, recomputing: %s\n', ...
                    ~opts.rigid_registration, qcfiles{i});
                continue
            end
            if istif(i)
                updatePriorBadperiods(qcfiles{i}, s.qc, priorbp{i});
            end
            todo(i) = false;
            diffs = paramDifferences(s.qc, opts, metrics);
            if ~isempty(diffs)
                warning('runBadPeriodInference:paramMismatch', ...
                    'Existing %s was computed with different settings (%s). Using it anyway; set force_overwrite=true to recompute.', ...
                    qcfiles{i}, strjoin(diffs, ', '));
            end
        catch
            fprintf('Unreadable frameQC file, recomputing: %s\n', qcfiles{i});
        end
    end
end
fprintf('runBadPeriodInference: %d movie(s), %d to compute, %d existing frameQC file(s) reused.\n', ...
    nmov, nnz(todo), nnz(~todo));

% ---------------------------------------------------------- frameQC
qcargs = {'reference_img', opts.reference_img, 'metrics', metrics, ...
    'border_px', opts.border_px, 'spatial_bin', opts.spatial_bin, ...
    'gradient_sigma', opts.gradient_sigma, 'min_valid_frac', opts.min_valid_frac, ...
    'flag', opts.flag, 'outdir', qcdir, 'save_output', true};
sm = opts.smoothing;
rig = opts.rigid_registration;
refimg = opts.reference_img;
idx = find(todo);
ntodo = numel(idx);
tmov = movfiles(idx);
tstem = stems(idx);
tbp = priorbp(idx);
errs = cell(ntodo, 1);

nworkers = 0;     % 0 = serial execution of the parfor loop
if opts.use_parallel && ntodo > 1
    try
        pplog('pool'); % quiet mode: start it without console output
        pool = gcp();
        if ~isempty(pool)
            nworkers = pool.NumWorkers;
        end
    catch ME
        fprintf('No parallel pool available (%s): running serially.\n', ME.message);
    end
end

q = pplog('isquiet') && ntodo > 0; dq = [];
if q
    pplog('start', ntodo, 'frameQC');
    if nworkers > 0; dq = pplog('queue'); end
end
parfor (i = 1:ntodo, nworkers)
    errs{i} = qcOneFileLogged(q, dq, tmov{i}, tstem{i}, sm, qcargs, rig, refimg, tbp{i});
end
if q; pplog('done'); end

failed = false(nmov, 1);
for j = 1:ntodo
    if ~isempty(errs{j})
        failed(idx(j)) = true;
        warning('runBadPeriodInference:qcFailed', 'frameQC failed: %s', errs{j});
    end
end

usable = ~failed & cellfun(@isfile, qcfiles);
if ~any(usable)
    error('runBadPeriodInference:noQC', 'No frameQC output available.');
end
if any(~usable)
    warning('runBadPeriodInference:excluded', '%d trial(s) excluded from the selection (frameQC failed).', ...
        nnz(~usable));
end

% -------------------------------------------------------------- GUI
[isbadframe, selection] = badPeriodSelector(qcfiles(usable), 'outfile', outfile, ...
    'flag', opts.flag, 'max_display', opts.max_display, ...
    'metric', opts.metric, 'threshold', opts.threshold, ...
    'inner_tolerance', opts.inner_tolerance, 'refractory_period', opts.refractory_period, ...
    'min_accepted_overlap', opts.min_accepted_overlap);

% ------------------------------------------------------------- CSV
if opts.write_csv && ~isempty(selection)
    bpi_writeBadperiodsCSV(selection, movfiles, csvfile);
    % Subject.Tiff2Movie skips existing trial .mat files, which hold their
    % own copy of the bad periods
    [p, n] = cellfun(@fileparts, movfiles(istif), 'UniformOutput', false);
    nold = nnz(cellfun(@(a, b) isfile(fullfile(a, [b '.mat'])), p, n));
    if nold > 0
        warning('runBadPeriodInference:oldMat', ...
            ['%d trial .mat file(s) already exist next to the .tif stacks, with their own copy of the bad ' ...
             'periods. Delete them before creating the subject, or changes made here are ignored.'], nold);
    end
end
end


%% ===================================================== local functions
function err = qcOneFileLogged(q, dq, varargin)
% qcOneFile; in quiet mode its console output is captured and the progress
% bar advanced (dq: queue to the client, [] if the loop runs serially)
pplog('worker', q, dq); % also resets a worker left in quiet mode
err = pplog('run', @() qcOneFile(varargin{:}));
if ~isempty(dq)
    send(dq, 1);
elseif q
    pplog('tick');
end
end

function err = qcOneFile(movfile, stem, smoothing, qcargs, rigid, refimg, priorbp)
% (rigidly register and) run frameQC on one movie file; returns '' on
% success, else the error text. priorbp: pre-existing bad periods of a .tif
err = '';
try
    switch movieFileType(movfile)
        case 'mat'
            % load the saved object: Movie(<.mat>) would drop movie.badperiods
            s = robust_io('load', movfile, 'movie');
            movie = s.movie;
            s = []; %#ok<NASGU>  free memory
        case 'tif'
            movie = Movie(movfile);
            movie.badperiods = priorbp;
        otherwise
            error('runBadPeriodInference:fileType', 'Unsupported movie file type.');
    end
    extra = struct();
    if rigid
        [movie, extra.rigidreg] = bpi_rigidRegister(movie, refimg);
    end
    % one single save (no '-append' to the v7.3 file, which fails on some
    % file systems with "appears to be corrupt")
    frameQC(movie, smoothing, qcargs{:}, 'source_file', movfile, 'fname', stem, ...
        'extra_vars', extra);
catch ME
    err = sprintf('%s: %s', movfile, ME.message);
end
end

function t = movieFileType(f)
% 'mat', 'tif' or '' (unsupported), from the file extension (case-insensitive)
[~, ~, ext] = fileparts(f);
switch lower(ext)
    case '.mat'
        t = 'mat';
    case {'.tif', '.tiff'}
        t = 'tif';
    otherwise
        t = '';
end
end

function updatePriorBadperiods(qcfile, qc, bp)
% replace the pre-existing bad periods of a reused frameQC file if prior_csv
% changed (they do not affect the similarity metrics)
old = [];
if isfield(qc, 'badperiods'); old = qc.badperiods; end
if isempty(old); old = []; end
if isequal(old, bp); return; end
qc.badperiods = bp;
qc.isbadframe_preexisting = bpi_periodsToMask(bp, qc.nfr);
% rewrite the whole file: '-append' to a v7.3 file is unreliable
s = robust_io('load', qcfile);
s.qc = qc;
robust_io('save', qcfile, s, '-v7.3');
fprintf('Pre-existing bad periods updated from the CSV: %s\n', qcfile);
end

function diffs = paramDifferences(qc, opts, metrics)
% names of the settings that differ between an existing qc and the request
diffs = {};
if ~isfield(qc, 'params') || ~isfield(qc, 'metrics')
    diffs = {'unknown settings'};
    return
end
p = qc.params;
names = {'smoothing', 'border_px', 'spatial_bin', 'gradient_sigma', 'min_valid_frac'};
for i = 1:numel(names)
    if ~isfield(p, names{i}) || ~isequal(p.(names{i}), opts.(names{i}))
        diffs{end+1} = names{i}; %#ok<AGROW>
    end
end
if ~isfield(p, 'reference_supplied') || p.reference_supplied ~= ~isempty(opts.reference_img)
    diffs{end+1} = 'reference_img';
end
if ~all(ismember(metrics, cellstr(qc.metrics)))
    diffs{end+1} = 'metrics';
end
end
