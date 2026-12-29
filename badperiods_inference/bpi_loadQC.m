function D = bpi_loadQC(files)
%BPI_LOADQC  Load and concatenate the light part of frameQC outputs.
%   D = bpi_loadQC(files)
%
%   Reads only the 'qc' variable of each file (the frame x frame matrices are
%   stored as separate variables and are loaded on demand, see
%   bpi_blockDisplayMatrix). Trials are ordered by qc.trial_num when every
%   file has a unique trial number; otherwise the given file order is kept.
%
%   D.files      [K x 1] cellstr, frameQC files (in trial order)
%   D.qc         [K x 1] cell of qc structs
%   D.metrics    {1 x m} metrics present in ALL files
%   D.trial_num  [K x 1] trial numbers (file index where unavailable)
%   D.nfr        [K x 1] frames per trial
%   D.offset     [K x 1] frame offset of each trial in the concatenation
%   D.N          total number of frames
%   D.ref.(m)    [N x 1] concatenated similarity to the reference image
%   D.consec.(m) [N x 1] concatenated consecutive similarity (diag+1),
%                aligned to the later frame of each pair (NaN at trial starts)
%   D.overlap    [N x 1] fraction of the reference in view after the rigid
%                registration (bpi_referenceOverlap); 1 for files computed
%                without it
%   D.pre        [N x 1] concatenated pre-existing bad-frame labels
%   D.hasPre     true if any pre-existing bad frame exists
arguments
    files cell
end

K = numel(files);
files = files(:);
qcs = cell(K, 1);
for k = 1:K
    s = robust_io('load', files{k}, 'qc');
    if ~isfield(s, 'qc')
        error('bpi_loadQC:noQC', 'File does not contain a frameQC ''qc'' variable: %s', files{k});
    end
    qcs{k} = s.qc;
end

% --- order trials ---
tn = nan(K, 1);
for k = 1:K
    if isfield(qcs{k}, 'trial_num') && ~isempty(qcs{k}.trial_num) && isfinite(qcs{k}.trial_num(1))
        tn(k) = double(qcs{k}.trial_num(1));
    end
end
if all(isfinite(tn)) && numel(unique(tn)) == K
    [tn, ord] = sort(tn);
    files = files(ord);
    qcs = qcs(ord);
else
    % chunks of one continuous acquisition share the trial number: nothing to
    % report if the files are already in trial/chunk order
    ordered = false;
    try
        ordered = isequal(bpi_trialPositions(files), (1:K)');
    catch
    end
    if K > 1 && ~ordered
        warning('bpi_loadQC:order', ...
            'Trial numbers missing or not unique: trials are concatenated in the given file order.');
    end
    tn(~isfinite(tn)) = find(~isfinite(tn));
end

% --- common metrics ---
metrics = cellstr(qcs{1}.metrics);
metrics = metrics(:)';
allsame = true;
for k = 2:K
    mk = cellstr(qcs{k}.metrics);
    allsame = allsame && isempty(setxor(metrics, mk));
    metrics = metrics(ismember(metrics, mk));
end
if ~allsame
    warning('bpi_loadQC:metrics', 'Files contain different metric sets; using the common ones: %s', ...
        strjoin(metrics, ', '));
end
if isempty(metrics)
    error('bpi_loadQC:noMetrics', 'No similarity metric is shared by all files.');
end

% --- sizes ---
nfr = zeros(K, 1);
for k = 1:K
    nfr(k) = qcs{k}.nfr;
end
offset = [0; cumsum(nfr(1:end-1))];
N = sum(nfr);

% --- concatenate vectors ---
D.ref = struct();
D.consec = struct();
for i = 1:numel(metrics)
    m = metrics{i};
    r = cell(K, 1);
    c = cell(K, 1);
    for k = 1:K
        r{k} = double(qcs{k}.ref_similarity.(m)(:));
        c{k} = double(qcs{k}.consecutive_similarity.(m)(:));
        if numel(r{k}) ~= nfr(k) || numel(c{k}) ~= nfr(k)
            error('bpi_loadQC:size', 'Inconsistent vector length for metric ''%s'' in %s.', m, files{k});
        end
    end
    D.ref.(m) = vertcat(r{:});
    D.consec.(m) = vertcat(c{:});
end

pre = cell(K, 1);
for k = 1:K
    pre{k} = logical(qcs{k}.isbadframe_preexisting(:));
    if numel(pre{k}) ~= nfr(k)
        error('bpi_loadQC:size', 'Inconsistent pre-existing label length in %s.', files{k});
    end
end

% --- overlap with the reference, from the rigid shifts ---
overlap = cell(K, 1);
for k = 1:K
    overlap{k} = ones(nfr(k), 1);
    w = whos('-file', files{k});
    if ~any(strcmp({w.name}, 'rigidreg')); continue; end
    s = robust_io('load', files{k}, 'rigidreg');
    % full frame size (approximate if spatial_bin does not divide it)
    par = qcs{k}.params;
    sz = size(qcs{k}.reference_img) * par.spatial_bin + 2 * par.border_px;
    overlap{k} = bpi_referenceOverlap(s.rigidreg.shifts, sz(1), sz(2));
    if numel(overlap{k}) ~= nfr(k)
        error('bpi_loadQC:size', 'Inconsistent number of rigid shifts in %s.', files{k});
    end
end

D.overlap = vertcat(overlap{:});
D.files = files;
D.qc = qcs;
D.metrics = metrics;
D.trial_num = tn;
D.nfr = nfr;
D.offset = offset;
D.N = N;
D.pre = vertcat(pre{:});
D.hasPre = any(D.pre);
end
