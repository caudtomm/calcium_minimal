function varargout = pplog(cmd, varargin)
%PPLOG Console reporting for the preprocessing pipeline: stage headers,
% a progress bar, and an optional quiet mode that swallows the verbose
% output of individual processing steps.
%
%   pplog('quiet', tf)          quiet mode on/off (default off: output unchanged)
%   tf = pplog('isquiet')
%   pplog('stage', fmt, ...)    stage header, always printed
%   pplog('start', n, label)    start a progress bar over n items (quiet mode only)
%   pplog('tick')               advance the bar by one item
%   pplog('done')               close the bar
%   q = pplog('queue')          parallel.pool.DataQueue whose send(q,1) ticks
%                               the bar (use inside parfor)
%   [out...] = pplog('run', fn) run fn(). In quiet mode its console output is
%                               captured: each distinct warning is printed
%                               once, and on error the last lines of output
%                               are printed before the error is rethrown.
%   tf = pplog('iscapturing')   true while pplog('run',...) is capturing
%                               (interactive prompts would be invisible)

    persistent S
    if isempty(S)
        S = struct('quiet',false, 'capturing',false, 'n',0, 'i',0, ...
            'label','', 't0',uint64(0), 'barlen',0, 'seenwarn',{{}});
    end

    switch lower(cmd)
        case 'quiet'
            S.quiet = logical(varargin{1});
            S.capturing = false; % recover from a Ctrl+C during 'run'

        case 'isquiet'
            varargout{1} = S.quiet;

        case 'iscapturing'
            varargout{1} = S.capturing;

        case 'stage'
            S = breakline(S);
            S.seenwarn = {};
            fprintf('[%s] %s\n', char(datetime('now','Format','HH:mm:ss')), ...
                sprintf(varargin{:}));

        case 'start'
            S.n = varargin{1}; S.i = 0; S.t0 = tic;
            S.label = ''; if numel(varargin) > 1; S.label = varargin{2}; end
            if S.quiet; S = drawbar(S); end

        case 'tick'
            if S.n == 0; return; end % no bar open (e.g. late parfor message)
            S.i = S.i + 1;
            if S.quiet; S = drawbar(S); end

        case 'done'
            S.i = S.n; % parfor DataQueue messages may still be in flight
            if S.quiet && S.n > 0; S = drawbar(S); fprintf('\n'); end
            S.barlen = 0; S.n = 0;

        case 'queue'
            q = parallel.pool.DataQueue;
            afterEach(q, @(~) pplog('tick'));
            varargout{1} = q;

        case 'run'
            fn = varargin{1};
            nout = nargout;
            out = cell(1, nout);
            if ~S.quiet || S.capturing % nested run: the outer call captures
                if nout == 0; fn(); else; [out{:}] = fn(); end
                varargout = out;
                return
            end
            S.capturing = true;
            [txt, out, err] = capture(fn, nout);
            S.capturing = false;
            S = reportWarnings(S, txt);
            if ~isempty(err)
                S = breakline(S);
                lines = splitlines(strtrim(txt));
                fprintf(2, '--- last output before error ---\n%s\n', ...
                    strjoin(lines(max(1,end-30):end), newline));
                rethrow(err);
            end
            varargout = out;

        otherwise
            error('pplog: unknown command ''%s''', cmd);
    end
end

% ----------------------------------------------------------------------
function [txt, out, err] = capture(fn, nout) %#ok<INUSL> used inside evalc
    out = cell(1, nout);
    err = [];
    if nout == 0
        txt = evalc('try; fn(); catch err; end');
    else
        txt = evalc('try; [out{:}] = fn(); catch err; end');
    end
end

function S = drawbar(S)
    w = 30;
    frac = 0; if S.n > 0; frac = min(S.i/S.n, 1); end
    nfill = round(frac*w);
    el = toc(S.t0);
    eta = '';
    if S.i > 0 && S.i < S.n; eta = sprintf(', ~%s left', fmtdur(el/S.i*(S.n-S.i))); end
    s = sprintf('  %s [%s%s] %d/%d  (%s elapsed%s)', S.label, ...
        repmat('#',1,nfill), repmat('-',1,w-nfill), S.i, S.n, fmtdur(el), eta);
    fprintf([repmat('\b',1,S.barlen), '%s'], s);
    S.barlen = numel(s);
end

function S = breakline(S)
    if S.barlen > 0; fprintf('\n'); S.barlen = 0; end
end

function S = reportWarnings(S, txt)
    % "Warning: ..." lines, each distinct message once per stage
    msgs = regexp(txt, '(?m)^Warning: (.*)$', 'tokens', 'dotexceptnewline');
    for k = 1:numel(msgs)
        m = strtrim(msgs{k}{1});
        if any(strcmp(S.seenwarn, m)); continue; end
        S.seenwarn{end+1} = m;
        S = breakline(S);
        fprintf(2, '  Warning: %s\n', m);
    end
    if S.barlen == 0 && S.n > 0 && S.i < S.n; S = drawbar(S); end
end

function s = fmtdur(sec)
    if sec < 60
        s = sprintf('%.0fs', sec);
    elseif sec < 3600
        s = sprintf('%dm%02.0fs', floor(sec/60), mod(sec,60));
    else
        s = sprintf('%dh%02.0fm', floor(sec/3600), mod(sec,3600)/60);
    end
end
