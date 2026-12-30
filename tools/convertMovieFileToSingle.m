function [status, msg, bytes_before, bytes_after] = convertMovieFileToSingle(fpath)
%CONVERTMOVIEFILETOSINGLE Re-save a movie .mat file with a single stack.
%
%   status : 'converted', 'skipped' (not a file with a double Movie stack)
%            or 'failed' (the original file is left as it was)
%   msg    : reason, if skipped or failed
%
% The new file is written next to the original, loaded back and compared,
% and only then replaces it. Movies are double again once loaded (see
% Movie.loadobj). Converting a file twice is harmless: same values.
    msg = '';
    info = dir(fpath);
    bytes_before = info(1).bytes;
    bytes_after = bytes_before;

    [folder, ~, ext] = fileparts(fpath);
    [~, tmpname] = fileparts(tempname);
    tmpfile = fullfile(folder, ['single_', tmpname, ext]);
    cleaner = onCleanup(@() deleteIfPresent(tmpfile));

    try
        data = robust_io('load', fpath);
        if ~isfield(data,'movie') || ~isa(data.movie,'Movie') || ~isa(data.movie.stack,'double')
            status = 'skipped';
            msg = 'no Movie with a double stack';
            return
        end

        data.movie.stack = single(data.movie.stack);
        robust_io('save', tmpfile, data);

        check = robust_io('load', tmpfile, 'movie');
        if ~isequaln(check.movie.stack, data.movie.stack)
            error('convertMovieFileToSingle:mismatch', ...
                'The converted file does not match the original.');
        end
        clear check data

        info = dir(tmpfile);
        [ok, err] = movefile(tmpfile, fpath, 'f');
        if ~ok
            error('convertMovieFileToSingle:moveFailed', ...
                'Could not replace the original: %s', err);
        end
        bytes_after = info(1).bytes;
        status = 'converted';
    catch ME
        status = 'failed';
        msg = ME.message;
    end
end

function deleteIfPresent(f)
    if exist(f,'file'); delete(f); end
end
