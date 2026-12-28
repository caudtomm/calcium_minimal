function varargout = robust_io(mode, filepath, varargin)
%ROBUST_IO Load or save with retry logic
%
% Usage:
%   data = robust_io('load', filepath)
%   robust_io('save', filepath, dataStruct)
%
% Automatically retries on failure (e.g. flaky network I/O)
%
% For saving, pass a struct containing variables to save:
%   s.myVar = myVar;
%   s.other = otherVar;
%   robust_io('save', filepath, s);
%
% Saves are written to a temporary file in the destination folder and
% renamed once complete: a failed attempt neither blocks the retries with a
% corrupt file nor damages an existing one.

    maxRetries = 5;
    delay = 30;  % seconds
    attempt = 1;
    success = false;

    while ~success && attempt <= maxRetries
        try
            switch lower(mode)
                case 'load'
                    % load() only WARNS on a corrupt/short read (e.g.
                    % "Unexpected end-of-file while reading compressed
                    % data") or a missing variable, and returns a struct
                    % without it. Promote those to errors so we retry.
                    lastwarn('');
                    data = load(filepath, varargin{:});
                    [wmsg, wid] = lastwarn;
                    if contains(wmsg, 'end-of-file', 'IgnoreCase', true) || ...
                            contains(wid, 'readError', 'IgnoreCase', true)
                        error('robust_io:corruptRead', ...
                            'Corrupt read of %s: %s', filepath, wmsg);
                    end
                    opts = varargin(cellfun(@(x) (ischar(x)||isstring(x)) && startsWith(x,'-'), varargin));
                    if ~any(strcmpi(opts, '-regexp')) && ~any(strcmpi(opts, '-ascii'))
                        reqVars = setdiff(varargin, opts, 'stable');
                        % isfield(s, {}) returns a scalar false (not an
                        % empty array), so guard the no-variables case.
                        if isempty(reqVars)
                            missing = {};
                        else
                            missing = reqVars(~isfield(data, reqVars));
                        end
                        if ~isempty(missing)
                            error('robust_io:missingVariable', ...
                                'Variable(s) %s not found in %s (%s)', ...
                                strjoin(missing, ', '), filepath, wmsg);
                        end
                    end
                    varargout{1} = data;
                case 'save'
                    if isempty(varargin)
                        error('No variables provided to save.');
                    end
                    varsToSave = varargin{1};
                    if ~isstruct(varsToSave)
                        error('For saving, provide a struct of variables to save.');
                    end
                    lastwarn('');
                    opts = varargin(2:end);
                    isopt = @(o) any(cellfun(@(x) strcmpi(x,o), opts));
                    if isopt('-append')
                        target = filepath; % must modify the file in place
                    else
                        filepath = char(filepath);
                        [folder, ~, ext] = fileparts(filepath);
                        if isempty(ext) && ~isopt('-ascii')
                            ext = '.mat'; % same default as save()
                            filepath = [filepath, ext];
                        end
                        % new name at each attempt (a failed one may stay locked)
                        [~, tmpname] = fileparts(tempname);
                        target = fullfile(folder, [tmpname(1:min(end,12)), ext]);
                        cleaner = onCleanup(@() deleteIfPresent(target));
                    end
                    save(target, '-struct', 'varsToSave', opts{:});
                    % v7 MAT-files silently skip variables >2GB (warning only)
                    wmsg = lastwarn;
                    if contains(wmsg, 'not saved', 'IgnoreCase', true)
                        error('robust_io:notSaved', ...
                            '%s (file: %s). Use ''-v7.3''.', wmsg, filepath);
                    end
                    if ~strcmp(target, filepath)
                        [ok, msg] = movefile(target, filepath, 'f');
                        if ~ok
                            error('robust_io:moveFailed', ...
                                'Could not move %s to %s: %s', target, filepath, msg);
                        end
                    end
                otherwise
                    error('Unsupported mode: %s', mode);
            end
            success = true;
        catch ME
            clear cleaner % remove the partial file, if any, before retrying
            fprintf('I/O attempt %d failed: %s%s\n', attempt, ME.message, freeSpaceInfo(filepath));
            if attempt == maxRetries || strcmp(ME.identifier, 'robust_io:notSaved') % deterministic: retrying won't help
                rethrow(ME);
            else
                pause(delay);
                attempt = attempt + 1;
            end
        end
    end
end

function deleteIfPresent(f)
    if isfile(f); delete(f); end
end

function str = freeSpaceInfo(filepath)
% free space on the drive of filepath (a full disk is a common cause of
% failed saves, but is not named in the error message of save)
    str = '';
    try
        folder = fileparts(char(filepath));
        if isempty(folder); folder = pwd; end
        [ok, attr] = fileattrib(folder); % absolute path
        if ok
            bytes = java.io.File(attr.Name).getUsableSpace();
            str = sprintf(' [free disk space: %.1f GB]', double(bytes)/1e9);
        end
    catch
        % Java not available: skip
    end
end
