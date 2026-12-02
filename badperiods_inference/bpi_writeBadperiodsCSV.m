function csvfile = bpi_writeBadperiodsCSV(selection, movfiles, csvfile)
%BPI_WRITEBADPERIODSCSV  Write inferred bad periods as <subject>_badperiods.csv.
%   csvfile = bpi_writeBadperiodsCSV(selection, movfiles, csvfile)
%
%   selection : badPeriodSelector output (uses .trials(k).source_file and
%               .trials(k).badperiods_inferred).
%   movfiles  : cellstr of ALL trial movies of the subject (as found by
%               runBadPeriodInference). Column 1 of the CSV is the trial
%               POSITION, i.e. the rank of the trial number (parsed from the
%               file name) among these files - the same convention as
%               Subject.filelist / Subject.loadBadperiods. movfiles must
%               therefore cover all trials of the subject.
%   csvfile   : output path. An existing file is renamed to
%               <name>_<yyyymmdd_HHMMSS>.bak.csv first.
%
%   Format (read by Subject.loadBadperiods, checked by
%   checkPreprocessingInputs): header line "trial,start,end", then one
%   row per period [trial_position, start_frame, end_frame], 1-based and
%   inclusive, sorted by trial and start frame. No bad periods -> header only.
arguments
    selection struct
    movfiles cell
    csvfile char
end

% trial positions from the file names
nmov = numel(movfiles);
tn = nan(nmov, 1);
for i = 1:nmov
    [~, n, e] = fileparts(movfiles{i});
    try
        v = getFileNameSpecs([n e]).trial_num;
        if isnumeric(v) && isscalar(v); tn(i) = v; end
    catch
    end
end
if any(isnan(tn))
    [~, n] = cellfun(@fileparts, movfiles(isnan(tn)), 'UniformOutput', false);
    warning('bpi_writeBadperiodsCSV:noTrialNum', ...
        'Trial number could not be parsed from %d file(s), excluded from the CSV: %s', ...
        nnz(isnan(tn)), strjoin(n, ', '));
end
[utn, ~, ~] = unique(tn(~isnan(tn)));
if numel(utn) < nnz(~isnan(tn))
    error('bpi_writeBadperiodsCSV:dupTrial', 'Several movies share the same trial number.');
end
pos = nan(nmov, 1);
[~, pos(~isnan(tn))] = ismember(tn(~isnan(tn)), utn);

% collect periods
rows = zeros(0, 3);
for k = 1:numel(selection.trials)
    t = selection.trials(k);
    i = find(strcmp(movfiles, t.source_file), 1);
    if isempty(i) || isnan(pos(i))
        warning('bpi_writeBadperiodsCSV:unmatched', ...
            'Trial %d (%s) not matched to a trial position: excluded from the CSV.', k, t.source_file);
        continue
    end
    P = t.badperiods_inferred;
    if isempty(P); continue; end
    rows = [rows; repmat(pos(i), size(P, 1), 1), P(:, 2:3)]; %#ok<AGROW>
end
rows = sortrows(rows, [1 2]);

% back up an existing file
if isfile(csvfile)
    [p, n] = fileparts(csvfile);
    bak = fullfile(p, sprintf('%s_%s.bak.csv', n, char(datetime('now', 'Format', 'yyyyMMdd_HHmmss'))));
    movefile(csvfile, bak);
    fprintf('bpi_writeBadperiodsCSV: existing file backed up to %s\n', bak);
end

fid = fopen(csvfile, 'w');
if fid < 0
    error('bpi_writeBadperiodsCSV:open', 'Cannot write %s', csvfile);
end
c = onCleanup(@() fclose(fid));
fprintf(fid, 'trial,start,end\n');
fprintf(fid, '%d,%d,%d\n', rows.');
fprintf('bpi_writeBadperiodsCSV: %d period(s) in %d trial(s) -> %s\n', ...
    size(rows, 1), numel(unique(rows(:, 1))), csvfile);
end
