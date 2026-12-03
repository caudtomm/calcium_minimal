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
                    save(filepath, '-struct', 'varsToSave', varargin{2:end});
                    % v7 MAT-files silently skip variables >2GB (warning only)
                    wmsg = lastwarn;
                    if contains(wmsg, 'not saved', 'IgnoreCase', true)
                        error('robust_io:notSaved', ...
                            '%s (file: %s). Use ''-v7.3''.', wmsg, filepath);
                    end
                otherwise
                    error('Unsupported mode: %s', mode);
            end
            success = true;
        catch ME
            fprintf('I/O attempt %d failed: %s\n', attempt, ME.message);
            if attempt == maxRetries || strcmp(ME.identifier, 'robust_io:notSaved') % deterministic: retrying won't help
                rethrow(ME);
            else
                pause(delay);
                attempt = attempt + 1;
            end
        end
    end
end
