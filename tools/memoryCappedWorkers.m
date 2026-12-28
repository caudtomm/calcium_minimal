function nworkers = memoryCappedWorkers(files, copies, moviebytes, maxworkers)
%MEMORYCAPPEDWORKERS Number of parfor workers that can each hold whole
% movies in memory at the same time. Starts the default parallel pool if
% there is none. Use as parfor (i = 1:n, nworkers).
%
%   files      : cellstr of the movie .mat files to be processed
%   copies     : peak number of movie-sized arrays held by a worker
%   moviebytes : in-memory size of the largest movie. If unknown ([], 0 or
%                NaN) it is estimated from the largest file on disk.
%   maxworkers : upper limit set by the user (default Inf)
%
% Returns 0 (= run serially on the client) if fewer than two workers fit,
% or if there is no process-based pool.
    if nargin < 3; moviebytes = []; end
    if nargin < 4; maxworkers = Inf; end

    COMPRESSION = 8;     % pessimistic .mat compression of a (double) movie
    MEM_FRACTION = 0.8;  % leave some memory to the client and the OS
    UNKNOWN_MEM_WORKERS = 2; % if available memory can't be determined

    nworkers = 0;
    n = numel(files);
    if min(n, maxworkers) < 2; return; end

    if isempty(moviebytes) || ~isfinite(moviebytes) || moviebytes <= 0
        info = cellfun(@dir, files, 'UniformOutput', false);
        info = info(~cellfun(@isempty, info));
        if isempty(info); return; end
        moviebytes = COMPRESSION * max(cellfun(@(d) d(1).bytes, info));
    end

    try
        pplog('pool'); % quiet mode: start it without console output
        pool = gcp();
    catch ME
        fprintf('No parallel pool available (%s): running serially.\n', ME.message);
        return
    end
    % thread workers support neither cd nor saving to .mat
    if isempty(pool) || isa(pool, 'parallel.ThreadPool'); return; end

    % measured after pool startup: idle workers take memory too
    fit = floor(MEM_FRACTION * availableMemory() / (copies * moviebytes));
    if isnan(fit); fit = UNKNOWN_MEM_WORKERS; end

    nworkers = min([n, pool.NumWorkers, fit, maxworkers]);
    if nworkers < 2; nworkers = 0; end
end

function bytes = availableMemory()
% physical memory available right now [bytes], NaN if unknown
    bytes = NaN;
    try
        if ispc
            [~, sys] = memory;
            bytes = sys.PhysicalMemory.Available;
        elseif isunix && ~ismac
            tok = regexp(fileread('/proc/meminfo'), 'MemAvailable:\s+(\d+)', 'tokens', 'once');
            bytes = str2double(tok{1}) * 1024;
        end
    catch
    end
end
