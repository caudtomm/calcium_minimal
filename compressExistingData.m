function compressExistingData(rootdir, doit)
%COMPRESSEXISTINGDATA Free disk space in existing data folders.
%
%   compressExistingData(rootdir)        only list what would be done
%   compressExistingData(rootdir, true)  do it
%
% Searches rootdir and its subfolders (a subject or a whole data folder):
%   1. <stage>/<trial>/compensated.TIFF is deleted, if all its frames are
%      the same as the good frames of <stage>/<trial>.mat
%   2. intermediate movies (trials_clahe*, reg_stacks*, avgreg_stacks*,
%      OFreg_stacks*) are re-saved with single stacks (rounded to ~7 digits;
%      double again when loaded, see Movie.loadobj)
% Movies in orig_trial*, trials, OFreg_stacks_clahe2raw and *_IC* folders are
% never converted. Any doubt or error: the file is left as it is.
%
% Converted movies are logged in rootdir, and skipped if run again.
% The codebase must be on the MATLAB path. Don't run it on a subject that is
% being processed.
    if nargin < 2; doit = false; end
    rootdir = char(rootdir);
    if ~exist(rootdir,'dir'); error('Folder not found: %s', rootdir); end

    fprintf('Searching %s ...\n', rootdir);
    [tiffs, movies] = findFiles(rootdir);
    logfile = fullfile(rootdir, 'compressExistingData_log.txt');
    movies = movies(~isLogged(movies, logfile));
    fprintf('%d compensated.TIFF (%.1f GB), %d movies to convert (%.1f GB)\n', ...
        numel(tiffs), sum([tiffs.bytes])/1e9, numel(movies), sum([movies.bytes])/1e9);

    if ~doit
        for f = [tiffs, movies]; fprintf('  %7.2f GB  %s\n', f.bytes/1e9, f.path); end
        fprintf('Nothing was changed. To proceed: compressExistingData(''%s'', true)\n', rootdir);
        return
    end

    % before the conversion: compared to the original movies
    freed = 0;
    for i = 1:numel(tiffs)
        fprintf('[TIFF %d/%d] %s\n', i, numel(tiffs), tiffs(i).path);
        try
            [same, why] = isRedundant(tiffs(i).path);
            if same
                delete(tiffs(i).path);
                same = ~exist(tiffs(i).path,'file');
                why = 'could not be deleted';
            end
        catch ME
            same = false; why = ME.message;
        end
        if same
            freed = freed + tiffs(i).bytes;
            fprintf('  deleted\n');
        else
            fprintf('  KEPT: %s\n', why);
        end
    end

    for i = 1:numel(movies)
        fprintf('[movie %d/%d] %s\n', i, numel(movies), movies(i).path);
        [status, msg, before, after] = convertMovieFileToSingle(movies(i).path);
        fprintf('  %s: %.2f -> %.2f GB %s\n', status, before/1e9, after/1e9, msg);
        if strcmp(status,'failed'); continue; end
        freed = freed + before - after;
        fid = fopen(logfile,'a');
        if fid < 0; warning('Could not write to %s', logfile); continue; end
        fprintf(fid, '%d\t%s\n', after, movies(i).path);
        fclose(fid);
    end
    fprintf('Done: %.1f GB freed\n', freed/1e9);
end

function [tiffs, movies] = findFiles(rootdir)
    [tiffs, movies] = deal(struct('path',{},'bytes',{}));
    todo = {rootdir};
    while ~isempty(todo)
        folder = todo{end}; todo(end) = [];
        convertible = isConvertible(folder);
        for f = dir(folder)'
            if any(strcmp(f.name, {'.','..'})); continue; end
            fpath = fullfile(folder, f.name);
            if f.isdir
                if isempty(regexpi(f.name, '^(orig_trial.*|references|inits)$', 'once'))
                    todo{end+1} = fpath; %#ok<AGROW>
                end
            elseif strcmpi(f.name, 'compensated.tiff')
                tiffs(end+1) = struct('path',fpath, 'bytes',f.bytes); %#ok<AGROW>
            elseif convertible && ~isempty(regexpi(f.name, '_\d+_\d+\.mat$', 'once'))
                % named as a movie file (not a batch summary)
                movies(end+1) = struct('path',fpath, 'bytes',f.bytes); %#ok<AGROW>
            end
        end
    end
end

function tf = isConvertible(folder)
% in an intermediate stage folder, and not in a protected one (at any level)
    parts = strsplit(strrep(folder,'\','/'), '/');
    in = @(expr) any(~cellfun(@isempty, regexpi(parts, expr, 'once')));
    tf = in('^(trials_clahe|reg_stacks|avgreg_stacks|OFreg_stacks)') && ...
        ~in('^(orig_trial.*|trials|OFreg_stacks_clahe2raw|.*reg_stacks.*_IC.*)$');
end

function tf = isLogged(movies, logfile)
% converted by a previous run, and not written again since (same size)
    tf = false(1, numel(movies));
    if ~exist(logfile,'file'); return; end
    lines = strsplit(fileread(logfile), sprintf('\n'));
    for i = 1:numel(movies)
        tf(i) = any(strcmp(lines, sprintf('%d\t%s', movies(i).bytes, movies(i).path)));
    end
end

function [tf, why] = isRedundant(tiffpath)
% true if the TIFF has the same frames as the movie .mat of its trial, except
% for bad periods (all NaN in the .mat, left out of the TIFF)
    tf = false;
    trialdir = fileparts(tiffpath);
    matpath = [trialdir, '.mat'];
    if ~exist(matpath,'file'); why = 'no .mat movie of this trial'; return; end

    stack = robust_io('load', matpath, 'movie').movie.stack;
    good = find(~all(all(isnan(stack),1),2));

    t = Tiff(tiffpath, 'r');
    closer = onCleanup(@() close(t)); %#ok<NASGU> closed before the TIFF is deleted
    for i = 1:numel(good)
        % as single: the .mat may be converted already
        if ~isequaln(single(read(t)), single(stack(:,:,good(i))))
            why = sprintf('frame %d differs from the .mat', i); return
        end
        if lastDirectory(t) ~= (i == numel(good))
            why = 'different number of frames than the .mat'; return
        end
        if i < numel(good); nextDirectory(t); end
    end
    tf = ~isempty(good);
    why = 'the .mat has no valid frames';
end
