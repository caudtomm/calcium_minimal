function [ok, report] = checkPreprocessingInputs(subjectID, drive, datafolder, opts)
%CHECKPREPROCESSINGINPUTS  Upfront check of a subject folder before running
%   the PreprocessingWorkflow on a new subject (Preprocessing.createSubject
%   route). Verifies that every file the pipeline reads from disk is
%   present, named as expected and parseable the same way the pipeline
%   parses it, so that problems surface now and not hours into a run.
%
%   [ok, report] = checkPreprocessingInputs(subjectID, drive, datafolder)
%   [ok, report] = checkPreprocessingInputs(..., 'quick', true)
%
%   Arguments are the same as for Preprocessing.createSubject.
%
% NAME-VALUE OPTIONS
%   quick              : read TIFF headers of the first trial only, instead
%                        of all trials (default false). Frame counts and
%                        frame sizes of the other trials are then not
%                        verified.
%   throw              : raise an error if any ERROR-level check fails
%                        (default false).
%   expected_framerate : framerate [Hz] that read_stim_series assumes when
%                        converting the (hardcoded) stimulus timing to
%                        frames (default 7.67). Legacy layout only.
%
%   In continuous acquisitions, quick does not apply to frame counts: they
%   are read for all chunks, to place the virtual trials of the odor log.
%
% OUTPUTS
%   ok     : true if no ERROR-level check failed (WARNINGs are allowed).
%   report : struct array with fields level ('ERROR'|'WARN'|'OK'), item,
%            message. Also printed to the command window.
%
% EXPECTED LAYOUT  (<S> = subjectID, <N0> = lowest trial number, %05d)
%   <drive>/<datafolder>/<S>/
%     orig_trials/
%     either CONTINUOUS acquisition (new odor system; see detectAcquisitionMode)
%       <S>_<acq#>_<chunk#>.tif       consecutive chunks of one acquisition
%       <S>_odor.csv                  odor-system log (virtual trials); if
%                                     absent: acquisition without stimulation
%       <S>_odor_stimtypes.csv        valve -> stimulus name map
%       <ini named in the log>        odor-system protocol (opt., cross-check)
%       <S>_badperiods.csv            [chunk_idx, start_fr, end_fr] (opt.)
%     or one file per trial (independently triggered; LEGACY LabVIEW system)
%       <S>_<trial#>_<chunk#>.tif     one file per trial, ScanImage TIFF
%       <S>_<N0>                      stimulus series (LabVIEW, no ext.)
%       <S>_<N0>_stimtypes.csv        channel -> stimulus name map
%                                     (or, if the new odor system triggered
%                                     the ScanImage loop, <S>_odor.csv and
%                                     <S>_odor_stimtypes.csv as above)
%       <S>_badperiods.csv            [trial_idx, start_fr, end_fr] (opt.)
%     in both cases
%       PMToff_metadata.json          PMT-off frames (for traces)
%       noLight_metadata.json         no-light frames (for traces)
%     references/rawtrials/
%       metadata.json                 Name, Trial_relativenum, Frame_range
%       <reference image>.tif|.mat    single-frame image (or Snippet MAT)
%     references/PMToff/, references/noLight/   (opt.) only used if the
%                                     json has Internal_reference = false
%       <movie>.mat|.tif              background snippet, used in full; if
%                                     absent: Frame_range of the common
%                                     background movie in <datafolder>

arguments
    subjectID char
    drive char = 'W:'
    datafolder char = 'scratch\gfriedri\caudtomm\testground'
    opts.quick logical = false
    opts.throw logical = false
    opts.expected_framerate double = 7.67
end

% hardcoded in Preprocessing.loadBackgroundSnippet: used for PMToff / noLight
% when the corresponding json has Internal_reference = false and there is no
% movie in references/PMToff or references/noLight
DEFAULT_BG_MOVIE = 'TC_240218_TC0028_240213beh1b2_sxpDp_odorexp004_RPB3144501500AG_00035_00001.tif';

report = struct('level',{},'item',{},'message',{});

% --- paths, built like Locations does (without touching its persistent drive)
loc = Locations; % only used for the default folder names
general_datapath = fullfiletol(drive, datafolder);
subject_datapath = fullfiletol(general_datapath, subjectID);
origdir = fullfiletol(subject_datapath, loc.orig_trials);
refdir = fullfiletol(subject_datapath, loc.references.raw);
ext = loc.datafile_ext;

fprintf('\nChecking subject folder:\n  %s\n\n', subject_datapath);

%% 1. subject folder ------------------------------------------------------
if ~isfolder(subject_datapath)
    add('ERROR','subject folder', 'Not found: %s (check drive / datafolder / subjectID).', subject_datapath);
    finish(); return
end
add('OK','subject folder','Found.');

if isfile(fullfiletol(subject_datapath,'fish1.mat'))
    add('WARN','fish1.mat', ['Already exists in the subject folder: the Subject ' ...
        'constructor will ask before overwriting it.']);
end
if isfile(fullfiletol(subject_datapath,'pcaica.mat')) || isfile(fullfiletol(subject_datapath,'pcaica_w.mat'))
    add('WARN','pcaica*.mat', ['Found in the subject folder: subtractIC will REUSE this ' ...
        'decomposition instead of recomputing it on the new registration output.']);
end
outdirs = {loc.rawtrials, loc.histeqtrials, loc.rawtrials_opticflowwarp_fromhisteq, ...
    loc.histeqtrials_opticflowwarp, loc.rawtrials_opticflowwarp_fromhisteq_corrected, ...
    loc.rawtrials_opticflowwarp_fromhisteq_corrected_noIC, loc.references.histeq};
existing = outdirs(cellfun(@(d) isfolder(fullfiletol(subject_datapath,d)), outdirs));
if ~isempty(existing)
    add('WARN','output folders', 'Already exist and will be overwritten: %s', strjoin(existing,', '));
end

%% 2. trial movies ----------------------------------------------------------
if ~isfolder(origdir)
    add('ERROR','orig_trials', 'Folder not found: %s', origdir);
    finish(); return
end

allfiles = dir(origdir); allfiles = allfiles(~[allfiles.isdir]);
allnames = {allfiles.name};
files = dir(fullfiletol(origdir, ['*.',ext]));
names = {files.name};

% near-miss extensions (case sensitive on Linux, .tiff never matched on purpose)
nearmiss = allnames(~cellfun(@(n) endsWith(n,['.',ext]), allnames) & ...
    cellfun(@(n) endsWith(lower(n),{'.tif','.tiff'}), allnames));
if ~isempty(nearmiss)
    add('WARN','trial files', 'Files with a TIFF-like but different extension are ignored: %s', strjoin(nearmiss,', '));
end

if isempty(names)
    add('ERROR','trial files', 'No *.%s files in %s.', ext, origdir);
    finish(); return
end

% parse trial (acquisition) and chunk numbers exactly like Subject.setFileList
n = nan(numel(names),1); chunk = zeros(numel(names),1); fspecs = cell(numel(names),1);
for i = 1:numel(names)
    fspecs{i} = getFileNameSpecs(names{i});
    t = fspecs{i}.trial_num;
    if isnumeric(t) && isscalar(t)
        n(i) = t;
        c = str2double(regexp(fspecs{i}.extra, '^\d+', 'match', 'once'));
        if ~isnan(c); chunk(i) = c; end
    end
end
if any(isnan(n))
    add('WARN','movie file names', ['Trial/acquisition number not parseable (expected ' ...
        'owner_date_line_subject_region_stimtype_method_<acq#>_<chunk#>.%s); ' ...
        'these files are ignored: %s'], ext, strjoin(names(isnan(n)),', '));
end
keep = ~isnan(n);
names = names(keep); fspecs = fspecs(keep); n = n(keep); chunk = chunk(keep);
if isempty(names)
    add('ERROR','movie files', 'No movie file with a parseable name.');
    finish(); return
end
[~, idx] = sortrows([n, chunk]); names = names(idx); fspecs = fspecs(idx); n = n(idx); chunk = chunk(idx);
N = numel(names);
min_trialnum = min(n);

% how files relate to trials (same rule as the Subject constructor)
[mode, stimfile, mapfile] = detectAcquisitionMode(origdir, subjectID, min_trialnum, n);
iscont = strcmp(mode, 'continuous');
isodorlog = endsWith(stimfile, '_odor.csv');

if iscont
    add('OK','movie files', '%d chunks of one continuous acquisition (acquisition #%s, chunks %d..%d).', ...
        N, mat2str(unique(n)'), chunk(1), chunk(end));
    if numel(unique(n)) > 1
        add('WARN','acquisition numbers', ['Files come from several ScanImage acquisitions (%s), ' ...
            'but are treated as consecutive chunks of ONE continuous acquisition (in this ' ...
            'order). Any gap between acquisitions shifts all later trial frames.'], mat2str(unique(n)'));
    end
    if size(unique([n chunk],'rows'),1) < N
        add('ERROR','chunk numbers', 'Duplicate acquisition/chunk number pairs: the chunk order is ambiguous.');
    elseif any(diff(chunk(n == n(1))) ~= 1)
        add('WARN','chunk numbers', ['Chunk numbers are not contiguous (%s): a missing chunk ' ...
            'shifts all later trial frames.'], mat2str(chunk'));
    end
else
    add('OK','trial files', '%d trials found (trial numbers %d..%d).', N, n(1), n(end));
    if numel(unique(n)) < N
        dup = unique(n(diff(n)==0));
        add('ERROR','trial numbers', ['Duplicate trial numbers (%s): each trial must be ' ...
            'ONE file (e.g. ScanImage split files must be merged).'], mat2str(dup'));
    end
    if numel(unique(n)) == N && any(diff(n) ~= 1)
        add('WARN','trial numbers', ['Trial numbers are not contiguous (%s). Trials are ' ...
            'matched to stimulus-series rows and to badperiods column 1 by POSITION, so ' ...
            'make sure those files skip the same trials.'], mat2str(n'));
    end
end

wrongprefix = names(~startsWith(names, [subjectID,'_']));
if ~isempty(wrongprefix)
    add('WARN','movie file names', 'Do not start with "%s_": %s', subjectID, strjoin(wrongprefix,', '));
end
stems = cellfun(@(f) f.fname, fspecs, 'UniformOutput', false);

% pre-existing MAT conversions
mats = allnames(endsWith(allnames,'.mat'));
if ~isempty(mats)
    add('WARN','orig_trials MAT files', ['%d .mat file(s) already in orig_trials. Tiff2Movie ' ...
        'SKIPS movies whose .mat exists, so bad periods edited since then are NOT applied. ' ...
        'Delete them for a clean run: %s'], numel(mats), strjoin(mats,', '));
end

% other files that find_daughter_file could confuse with a trial file
for i = 1:N
    base = stems{i};
    others = allnames(contains(allnames, base) & ~strcmp(allnames, names{i}) & ...
        ~strcmp(allnames, [base,'.mat']));
    if ~isempty(others)
        add('WARN','ambiguous names', ['Files containing the trial name "%s" may be picked ' ...
            'instead of the trial MAT by find_daughter_file: %s'], base, strjoin(others,', '));
    end
end

%% 3. TIFF headers (frame size, frame count, ScanImage settings) ----------
h = nan(N,1); w = nan(N,1); nfr = nan(N,1); fs = NaN;
% continuous: frame counts of ALL chunks are needed to place the trials
toread = 1:N; if opts.quick && ~iscont; toread = 1; end
for i = toread
    try
        info = imfinfo(fullfiletol(origdir, names{i}));
        h(i) = info(1).Height; w(i) = info(1).Width; nfr(i) = numel(info);
        if i == 1; fs = checkScanimageHeader(info(1)); end
    catch ME
        add('ERROR','TIFF read', 'Cannot read %s: %s', names{i}, ME.message);
    end
end
if ~isnan(nfr(1))
    add('OK','TIFF headers', 'File 1: %d x %d px, %d frames.', h(1), w(1), nfr(1));
end
rd = toread(~isnan(nfr(toread)));
if numel(rd) > 1
    badsize = rd(h(rd) ~= h(rd(1)) | w(rd) ~= w(rd(1)));
    if ~isempty(badsize)
        add('ERROR','frame size', 'Differs from file 1 (%dx%d) in: %s', h(rd(1)), w(rd(1)), strjoin(names(badsize),', '));
    end
    badlen = rd(nfr(rd) ~= nfr(rd(1)));
    if iscont
        add('OK','frame count', '%d frames in total (%s per chunk).', sum(nfr(rd)), ...
            mat2str(unique(nfr(rd))'));
    elseif ~isempty(badlen)
        add('WARN','frame count', ['Differs from trial 1 (%d frames) in: %s. In the traces, ' ...
            'shorter trials will be padded with NaNs.'], nfr(rd(1)), ...
            strjoin(arrayfun(@(k) sprintf('%s (%d)',names{k},nfr(k)), badlen, 'UniformOutput', false), ', '));
    end
end
nfr_ref = nfr(1); % frame count used to validate frame ranges below

%% 4. stimulus series --------------------------------------------------------
if iscont && isempty(stimfile)
    % (also what a legacy subject whose LabVIEW file is missing looks like)
    add('WARN','stimulus series', ['Neither %s_odor.csv (odor log) nor %s_%s (legacy LabVIEW ' ...
        'file) found: treated as ONE continuous acquisition WITHOUT stimulation.'], ...
        subjectID, subjectID, num2str(min_trialnum,'%05.f'));
    % acquisitions without stimulation are named with stim_type 'idle'
    sid_stimtype = getFileNameSpecs(subjectID).stim_type;
    if ~strcmp(sid_stimtype, 'idle')
        add('WARN','stimulus series', ['No odor log, but the stimulus type parsed from the ' ...
            'subjectID is "%s", not "idle": is the odor log (or legacy stimulus file) missing?'], ...
            sid_stimtype);
    end
elseif isodorlog
    checkOdorLog(stimfile, mapfile);
elseif ~isfile(mapfile)
    add('ERROR','stimulus types', 'Not found: %s', mapfile);
else
    try
        stim = read_stim_series(stimfile);
        nstim = size(stim,1);
        if nstim < N
            add('ERROR','stimulus series', ['Lists %d trials, but %d trial files exist: ' ...
                'stimulus labels cannot be assigned to all trials.'], nstim, N);
        elseif nstim > N
            add('WARN','stimulus series', ['Lists %d trials, but only %d trial files exist: ' ...
                'rows are matched to files by position (the first %d are used).'], nstim, N, N);
        else
            add('OK','stimulus series', '%d trials, channels %s.', nstim, mat2str(unique(stim(:,2))'));
        end
    catch ME
        add('ERROR','stimulus series', 'read_stim_series fails: %s', ME.message);
    end
    checkStimtypesOrder(mapfile);
end

%% 5. bad periods ------------------------------------------------------------
bpfile = fullfiletol(origdir, [subjectID,'_badperiods.csv']);
if ~isfile(bpfile)
    add('WARN','bad periods', 'No %s_badperiods.csv: the run proceeds without bad periods.', subjectID);
else
    checkBadperiods(bpfile);
end

%% 6. reference image ----------------------------------------------------------
if ~isfolder(refdir)
    add('ERROR','reference', 'Folder not found: %s', refdir);
else
    meta = decodeJson(fullfiletol(refdir,'metadata.json'), 'reference metadata.json');
    if ~isempty(meta)
        if ~isfield(meta,'Name')
            add('ERROR','reference metadata.json', 'Missing field "Name" (needed by claheRawTrials).');
        end
        checkTrialRef(meta, 'reference metadata.json', true);
    end
    refmats = dir(fullfiletol(refdir,'*.mat'));
    reftifs = dir(fullfiletol(refdir,['*.',ext]));
    if ~isempty(refmats)
        if numel(refmats) > 1
            add('WARN','reference image', 'Several .mat files, the first is used: %s', refmats(1).name);
        end
        vars = whos('-file', fullfiletol(refdir, refmats(1).name));
        if ~any(strcmp({vars.name},'movie'))
            add('ERROR','reference image', '%s has no variable "movie" (Snippet expected).', refmats(1).name);
        else
            add('OK','reference image', 'Using %s (MAT takes precedence over TIFF).', refmats(1).name);
        end
    elseif ~isempty(reftifs)
        if numel(reftifs) > 1
            add('WARN','reference image', 'Several .%s files, the first is used: %s', ext, reftifs(1).name);
        end
        try
            info = imfinfo(fullfiletol(refdir, reftifs(1).name));
            if numel(info) > 1
                add('ERROR','reference image', '%s has %d frames: a single (averaged) frame is expected.', reftifs(1).name, numel(info));
            end
            if ~isnan(h(1)) && (info(1).Height ~= h(1) || info(1).Width ~= w(1))
                add('ERROR','reference image', 'Size %dx%d differs from the trials (%dx%d).', ...
                    info(1).Height, info(1).Width, h(1), w(1));
            else
                add('OK','reference image', 'Using %s.', reftifs(1).name);
            end
        catch ME
            add('ERROR','reference image', 'Cannot read %s: %s', reftifs(1).name, ME.message);
        end
    else
        add('ERROR','reference image', 'No .mat or .%s reference image in %s.', ext, refdir);
    end
end

%% 7. PMToff / noLight (only read at extractCalciumTraces, but checked now) ---
for c = {'PMToff','noLight'}
    item = [c{1},'_metadata.json'];
    meta = decodeJson(fullfiletol(origdir, item), item);
    if isempty(meta); continue; end
    if ~isfield(meta,'Internal_reference')
        add('ERROR', item, 'Missing field "Internal_reference".');
        continue
    end
    if meta.Internal_reference
        checkTrialRef(meta, item, false);
        continue
    end
    [bgmovie, candidates] = findBackgroundMovie(subject_datapath, c{1});
    if ~isempty(bgmovie)
        checkBackgroundMovie(bgmovie, candidates, item);
    else
        checkFrameRange(meta, item, NaN);
        bgfile = fullfiletol(general_datapath, DEFAULT_BG_MOVIE);
        if ~isfile(bgfile)
            add('ERROR', item, ['Internal_reference is false, but there is no movie in ' ...
                'references/%s and the common background movie is missing: %s'], c{1}, bgfile);
        else
            add('WARN', item, ['No movie in references/%s: the common background movie ' ...
                'is used.'], c{1});
        end
    end
end

finish();

%% ======================== nested helpers ================================

    function add(level, item, fmt, varargin)
        report(end+1) = struct('level',level,'item',item,'message',sprintf(fmt,varargin{:}));
    end

    function finish()
        tags = {'ERROR','WARN','OK'};
        for t = 1:numel(tags)
            r = report(strcmp({report.level}, tags{t}));
            for k = 1:numel(r)
                fprintf('[%-5s] %-24s %s\n', r(k).level, r(k).item, r(k).message);
            end
        end
        nerr = sum(strcmp({report.level},'ERROR'));
        nwarn = sum(strcmp({report.level},'WARN'));
        ok = nerr == 0;
        fprintf('\n%d error(s), %d warning(s).\n\n', nerr, nwarn);
        if ~ok && opts.throw
            error('checkPreprocessingInputs:failed', '%d input check(s) failed for %s.', nerr, subjectID);
        end
    end

    function s = decodeJson(f, item)
        s = [];
        if ~isfile(f)
            add('ERROR', item, 'Not found: %s', f); return
        end
        try
            s = jsondecode(fileread(f));
        catch ME
            add('ERROR', item, 'Invalid JSON: %s', ME.message); s = [];
        end
    end

    function checkBackgroundMovie(bgmovie, candidates, item)
        if numel(candidates) > 1
            add('WARN', item, 'Several background movies, the first is used: %s', strjoin(candidates,', '));
        end
        try
            if endsWith(bgmovie, '.mat')
                vars = whos('-file', bgmovie);
                if ~any(strcmp({vars.name},'movie'))
                    add('ERROR', item, '%s has no variable "movie".', bgmovie); return
                end
                add('OK', item, 'Uses %s in full.', bgmovie);
            else
                nf = numel(imfinfo(bgmovie));
                if nf < 2
                    add('ERROR', item, '%s has a single frame: a movie is expected.', bgmovie); return
                end
                add('OK', item, 'Uses %s in full (%d frames).', bgmovie, nf);
            end
        catch ME
            add('ERROR', item, 'Cannot read %s: %s', bgmovie, ME.message);
        end
    end

    function checkTrialRef(meta, item, mustBeOK)
        if ~isfield(meta,'Trial_relativenum')
            add('ERROR', item, 'Missing field "Trial_relativenum".'); return
        end
        tr = meta.Trial_relativenum;
        if ~(isnumeric(tr) && isscalar(tr) && tr == round(tr) && tr >= 1 && tr <= N)
            add('ERROR', item, ['Trial_relativenum = %s must be an integer in 1..%d ' ...
                '(position in the sorted trial list, NOT the trial number).'], mat2str(tr), N);
            return
        end
        nf = nfr_ref; if ~isnan(nfr(tr)); nf = nfr(tr); end
        if checkFrameRange(meta, item, nf) && mustBeOK
            add('OK', item, 'Trial %d (%s), frames %d-%d.', tr, names{tr}, meta.Frame_range(1), meta.Frame_range(2));
        end
    end

    function good = checkFrameRange(meta, item, nf)
        good = false;
        if ~isfield(meta,'Frame_range')
            add('ERROR', item, 'Missing field "Frame_range".'); return
        end
        fr = meta.Frame_range;
        if ~(isnumeric(fr) && numel(fr) == 2 && all(fr == round(fr)) && fr(1) >= 1 && fr(2) >= fr(1))
            add('ERROR', item, 'Frame_range = %s must be [first last] with 1 <= first <= last.', mat2str(fr));
            return
        end
        if ~isnan(nf) && fr(2) > nf
            add('ERROR', item, 'Frame_range = %s exceeds the movie length (%d frames).', mat2str(fr(:)'), nf);
            return
        end
        good = true;
    end

    function checkOdorLog(logfile, mapf)
        item = 'odor log';
        if isnan(fs)
            add('ERROR', item, 'No framerate in the TIFF header: trial frames cannot be inferred.');
            return
        end
        try
            [stim, li] = read_odor_log(logfile, fs, 'continuous', iscont, 'quiet', true);
        catch ME
            add('ERROR', item, 'read_odor_log fails: %s', ME.message); return
        end
        for k = 1:numel(li.issues); add('WARN', item, '%s', li.issues{k}); end
        if isempty(li.ini_file)
            add('WARN', item, 'No ini file next to the log: protocol not cross-checked.');
        end
        if ~iscont
            % one file per trial: frames are relative to each file
            nlog = height(stim);
            if nlog < N
                add('ERROR', item, 'Lists %d trials, but %d trial files exist.', nlog, N);
            elseif nlog > N
                add('WARN', item, ['Lists %d trials, but only %d trial files exist: rows are ' ...
                    'matched to files by position (the first %d are used).'], nlog, N, N);
            else
                add('OK', item, '%d independently triggered trials, one per file.', nlog);
            end
            m = min(nlog, N);
            cut = find(stim.frame_offset(1:m) > nfr(1:m))'; % false where nfr is unread (NaN)
            if ~isempty(cut)
                add('WARN', item, 'The stimulation window exceeds the recorded frames in trial(s) %s.', mat2str(cut));
            end
        else
            add('OK', item, ['%d virtual trials, valves %s, %d frames (%.1f min) at %.3f Hz ' ...
                '(log implies %.3f Hz).'], height(stim), mat2str(unique(stim.odor_channel(~isnan(stim.odor_channel)))'), ...
                li.total_frames, li.total_frames/fs/60, fs, li.fs_log);

            % trials vs recorded frames
            if all(~isnan(nfr))
                total = sum(nfr);
                if li.total_frames > total
                    cut = find(stim.trial_end > total)';
                    add('WARN', item, ['The log spans %d frames, but only %d are recorded: trial(s) %s ' ...
                        'are cut short.'], li.total_frames, total, mat2str(cut));
                elseif total - li.total_frames > 0
                    add('OK', item, '%d recorded frames after the last trial are not part of any trial.', ...
                        total - li.total_frames);
                end
            end
        end

        % stimulus names
        if ~isfile(mapf)
            add('ERROR','stimulus types', 'Not found: %s (valve -> stimulus name, row k = valve k).', mapf);
            return
        end
        try
            map = read_stimtype_map(mapf);
            used = stim.odor_channel(~isnan(stim.odor_channel));
            if any(used > numel(map))
                add('ERROR','stimulus types', '%s names %d stimuli, but valve %d is used.', ...
                    mapf, numel(map), max(used));
            else
                add('OK','stimulus types', '%s', strjoin(strcat('V', ...
                    arrayfun(@num2str, unique(used)', 'UniformOutput', false), '=', ...
                    map(unique(used))'), ', '));
            end
        catch ME
            add('ERROR','stimulus types', 'Cannot read %s: %s', mapf, ME.message);
        end
        checkStimtypesOrder(mapf);
    end

    function fs = checkScanimageHeader(info)
        fs = NaN;
        txt = '';
        if isfield(info,'Software') && ischar(info.Software); txt = [txt, info.Software]; end
        if isfield(info,'ImageDescription') && ischar(info.ImageDescription); txt = [txt, info.ImageDescription]; end
        tok = regexp(txt, 'SI\.hRoiManager\.scanFrameRate\s*=\s*([\d\.eE+-]+)', 'tokens', 'once');
        if isempty(tok)
            add('WARN','ScanImage header', 'Framerate not found in the TIFF header (Movie.fs may be empty).');
        else
            fs = str2double(tok{1});
            if ~iscont && ~isodorlog && abs(fs - opts.expected_framerate) > 0.05
                add('WARN','framerate', ['%.3f Hz, but read_stim_series hardcodes stimulus ' ...
                    'on/off at floor(30*7.67) / floor(50*7.67) frames: stimulus timing will be off.'], fs);
            end
        end
        tok = regexp(txt, 'SI\.hChannels\.channelSave\s*=\s*([^\r\n]+)', 'tokens', 'once');
        if ~isempty(tok) && numel(str2num(tok{1})) > 1 %#ok<ST2NM>
            add('ERROR','ScanImage header', ['Several saved channels (%s): frames are interleaved ' ...
                'and the pipeline would treat them as consecutive time points.'], strtrim(tok{1}));
        end
        tok = regexp(txt, 'SI\.hStackManager\.numSlices\s*=\s*(\d+)', 'tokens', 'once');
        if ~isempty(tok) && str2double(tok{1}) > 1
            add('WARN','ScanImage header', '%s z-slices per volume: the pipeline assumes a single plane.', tok{1});
        end
    end

    function checkStimtypesOrder(f)
        % read_stim_series maps channel k to the k-th data row, ignoring column 1
        try
            M = importdata(f);
            if ~iscell(M); return; end
            for r = 2:numel(M)
                x = strsplit(M{r}, ',');
                k = str2double(x{1});
                if ~isnan(k) && k ~= r-1
                    add('WARN','stimulus types', ['Row %d has channel %g in column 1, but channels ' ...
                        'are mapped by ROW ORDER (row k = channel k).'], r-1, k);
                    return
                end
            end
        catch
        end
    end

    function checkBadperiods(f)
        item = 'bad periods';
        B = importdata(f); % same reader as Subject.loadBadperiods
        if ~isstruct(B) || ~isfield(B,'data')
            % importdata returns plain text (no struct) for a header-only
            % file: loadBadperiods then correctly yields no bad periods.
            % Only an error if there are rows it failed to parse.
            L = strtrim(splitlines(fileread(f)));
            L = L(~cellfun(@isempty, L));
            if isempty(L)
                add('WARN', item, 'File is empty: no bad periods.'); return
            end
            if ~isnumeric(B) && numel(L) == 1 && all(isnan(str2double(strsplit(L{1}, ','))))
                add('OK', item, 'Header only: no bad periods.'); return
            end
            if isnumeric(B)
                fix = 'Add a header line (e.g. "trial,start,end").';
            else
                fix = 'Some rows are not purely numeric [trial,start,end]: check delimiters and stray text.';
            end
            add('ERROR', item, ['%s is not read as [header + numeric data] by importdata, so ' ...
                'loadBadperiods SILENTLY IGNORES it. %s'], f, fix);
            return
        end
        B = B.data;
        if isempty(B)
            add('WARN', item, 'File has no data rows.'); return
        end
        if size(B,2) < 3 || any(isnan(B(:,1:3)),'all') || any(B(:,1:3) ~= round(B(:,1:3)),'all')
            add('ERROR', item, 'Expected integer columns [trial_idx, start_frame, end_frame] without NaNs.');
            return
        end
        nerr0 = sum(strcmp({report.level},'ERROR'));
        if any(B(:,1) < 1 | B(:,1) > N)
            msg = sprintf(['Column 1 must be the movie file POSITION 1..%d (trial in legacy data, ' ...
                'chunk in continuous acquisitions; not the trial number); found %s.'], ...
                N, mat2str(unique(B(B(:,1)<1 | B(:,1)>N,1))'));
            add('ERROR', item, '%s', msg);
        elseif ~iscont && min_trialnum ~= 1
            add('WARN', item, ['Lowest trial number is %d: column 1 is interpreted as POSITION ' ...
                '(1 = trial %d), make sure it is not the trial number.'], min_trialnum, min_trialnum);
        end
        if any(B(:,2) < 1 | B(:,3) < B(:,2))
            add('ERROR', item, 'Each period needs 1 <= start_frame <= end_frame.');
        end
        for tr = unique(B(:,1))'
            P = B(B(:,1)==tr, 2:3);
            if tr >= 1 && tr <= N
                nf = nfr(tr); if isnan(nf); nf = nfr_ref; end
                if ~isnan(nf) && any(P(:,2) > nf)
                    add('ERROR', item, 'Trial %d: period ends after the last frame (%d).', tr, nf);
                end
            end
            if any(diff(P(:,1)) < 0)
                add('ERROR', item, 'Trial %d: periods must be sorted by start frame.', tr);
            elseif any(P(2:end,1) <= P(1:end-1,2))
                add('ERROR', item, 'Trial %d: periods overlap.', tr);
            end
        end
        if sum(strcmp({report.level},'ERROR')) == nerr0
            add('OK', item, '%d period(s) in %d trial(s).', size(B,1), numel(unique(B(:,1))));
        end
    end
end
