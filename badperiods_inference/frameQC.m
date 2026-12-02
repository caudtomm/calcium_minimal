function out = frameQC(movie, smoothing, opts)
%FRAMEQC  Frame-wise similarity metrics for bad-frame inference.
%
%   out = frameQC(movie)
%   out = frameQC(movie, smoothing)
%   out = frameQC(movie, smoothing, Name, Value, ...)
%
%   Computes, for every metric in bpi_metricNames (or a subset):
%     - the frame x frame similarity matrix          [nfr x nfr]
%     - the similarity of every frame to a reference [nfr x 1]
%     - the consecutive-frame similarity (diagonal +1 of the matrix)
%   and collects the pre-existing bad periods (movie.badperiods).
%   All metrics are oriented so that higher = more similar.
%
%   The result is written to <outdir>/<fname><flag>.mat (see options) as
%       qc              : the output struct without the large matrices
%       frsim_<metric>  : one [nfr x nfr] single matrix per metric
%   Storing the matrices as separate variables lets badPeriodSelector load
%   one metric at a time.
%
% INPUTS
%   movie     : Movie object. movie.stack must be full length, i.e. frame k
%               of the stack is frame k of the trial; bad frames may be NaN.
%   smoothing : temporal moving-average window in frames applied before
%               computing similarities (movmean, NaN-omitting). Default 1
%               (no smoothing). Frames that are entirely NaN stay NaN.
%
% NAME-VALUE OPTIONS
%   reference_img  : [h x w] reference image (e.g. a registration template).
%                    Default: temporal mean of the valid frames (after
%                    smoothing / cropping / binning).
%   metrics        : subset of bpi_metricNames(). Default: all.
%   border_px      : pixels cropped on each side before analysis (e.g. to
%                    exclude registration borders). Default 0.
%   spatial_bin    : spatial binning factor (block mean) to save memory and
%                    time on large frames. Default 1 (none).
%   gradient_sigma : Gaussian sigma (px, after binning) applied before the
%                    gradient for 'gradient_pearson'. 0 = none. Default 1.
%   min_valid_frac : a frame is valid if at least this fraction of its pixels
%                    is finite; invalid frames get NaN similarities.
%                    Default 0.5.
%   save_output    : write the result to disk. Default true.
%   outdir         : output folder. Default: folder of source_file, else
%                    movie.path.orig_fpath (if it exists), else pwd.
%   fname          : output base name. Default: name of source_file, else
%                    movie.path.fname, else 'movie'.
%   flag           : suffix appended to fname. Default '_frameQC'.
%   source_file    : path of the file the movie was loaded from (stored in
%                    the output, also used for the defaults above).
%   extra_vars     : struct of additional variables written to the same
%                    file (e.g. rigidreg), in the same single save, so no
%                    '-append' to the v7.3 file is needed. Default struct().
%
% OUTPUT  (struct)
%   out.metrics                  {1 x m} metric names
%   out.frame_similarity.(m)     [nfr x nfr] single, frame x frame similarity
%   out.ref_similarity.(m)       [nfr x 1] similarity of each frame to the reference
%   out.consecutive_similarity.(m) [nfr x 1] sim(k-1,k), i.e. the diagonal +1
%                                of the matrix aligned to the LATER frame of
%                                each pair (NaN for frame 1)
%   out.badperiods               movie.badperiods, unchanged
%   out.isbadframe_preexisting   [nfr x 1] logical mask of movie.badperiods
%   out.valid_frames             [nfr x 1] logical, frames with data
%   out.reference_img            reference image actually used (cropped/binned)
%   out.pixel_mask               pixels used for the similarities
%   out.nfr, out.trial_num, out.source_file, out.movie_fname
%   out.params                   analysis parameters
%   out.qc_file                  path of the written file ('' if not saved)
%
% See also BADPERIODSELECTOR, RUNBADPERIODINFERENCE, BPI_METRICNAMES.
arguments
    movie Movie
    smoothing (1,1) double {mustBeInteger, mustBePositive} = 1
    opts.reference_img double = []
    opts.metrics = bpi_metricNames()
    opts.border_px (1,1) double {mustBeInteger, mustBeNonnegative} = 0
    opts.spatial_bin (1,1) double {mustBeInteger, mustBePositive} = 1
    opts.gradient_sigma (1,1) double {mustBeNonnegative} = 1
    opts.min_valid_frac (1,1) double = 0.5
    opts.save_output (1,1) logical = true
    opts.outdir char = ''
    opts.fname char = ''
    opts.flag char = '_frameQC'
    opts.source_file char = ''
    opts.extra_vars (1,1) struct = struct()
end

if ~(opts.min_valid_frac > 0 && opts.min_valid_frac <= 1)
    error('frameQC:minValidFrac', 'min_valid_frac must be in (0, 1].');
end

% ---------------------------------------------------------------- metrics
metrics = cellstr(string(opts.metrics(:)'));
metrics = unique(metrics, 'stable');
known = bpi_metricNames();
unknown = setdiff(metrics, known);
if isempty(metrics)
    error('frameQC:noMetrics', 'No metric requested.');
end
if ~isempty(unknown)
    error('frameQC:unknownMetric', 'Unknown metric(s): %s. Available: %s', ...
        strjoin(unknown, ', '), strjoin(known, ', '));
end

% ------------------------------------------------------------------ data
stk = movie.stack;
if isempty(stk)
    error('frameQC:emptyStack', 'movie.stack is empty.');
end
[h, w, nfr] = size(stk);
if nfr < 2
    error('frameQC:tooShort', 'At least 2 frames are needed (got %d).', nfr);
end
Y = double(stk(:, :, 1:nfr));   % works for numeric stacks and StackH5 proxies
clear stk

Y = cropAndBin(Y, opts.border_px, opts.spatial_bin);

% temporal smoothing
allnan = reshape(all(isnan(Y), [1 2]), [], 1);
if smoothing > 1
    Y = movmean(Y, smoothing, 3, 'omitnan');
    Y(:, :, allnan) = NaN;      % keep frames without data undefined
end

% valid frames
[hh, ww, ~] = size(Y);
npx = hh * ww;
finY = isfinite(Y);
fracfin = reshape(sum(finY, [1 2]), [], 1) / npx;
validfr = fracfin >= opts.min_valid_frac & fracfin > 0;
nv = nnz(validfr);
if nv < 2
    error('frameQC:noValidFrames', 'Fewer than 2 valid frames (min_valid_frac = %g).', opts.min_valid_frac);
end

% reference image
if isempty(opts.reference_img)
    ref2d = mean(Y(:, :, validfr), 3, 'omitnan');
    ref_supplied = false;
else
    R = double(opts.reference_img);
    if ~isequal(size(R), [h w])
        error('frameQC:refSize', 'reference_img is %s, but movie frames are %dx%d.', ...
            mat2str(size(R)), h, w);
    end
    ref2d = cropAndBin(R, opts.border_px, opts.spatial_bin);
    ref_supplied = true;
end

% pixels used: finite in the reference and in >= 95% of the valid frames
pixmask = isfinite(ref2d) & mean(finY(:, :, validfr), 3) >= 0.95;
clear finY
if nnz(pixmask) < 16
    error('frameQC:noPixels', 'Fewer than 16 usable pixels (check NaNs / border_px / spatial_bin).');
end

% fill the few remaining missing pixels of valid frames with the reference
for t = find(validfr)'
    fr = Y(:, :, t);
    m = ~isfinite(fr);
    if any(m(:))
        fr(m) = ref2d(m);
        Y(:, :, t) = fr;
    end
end

Yv = Y(:, :, validfr);
clear Y

% intensity features
Xi = reshape(Yv, npx, nv);
Xi = Xi(pixmask(:), :);
ri = ref2d(pixmask);

% gradient features
if ismember('gradient_pearson', metrics)
    [Xg, rg] = gradientFeatures(Yv, ref2d, pixmask, opts.gradient_sigma);
end
clear Yv

% --------------------------------------------------------------- output
out = struct();
out.metrics = metrics;
out.frame_similarity = struct();
out.ref_similarity = struct();
out.consecutive_similarity = struct();
out.badperiods = movie.badperiods;
out.isbadframe_preexisting = bpi_periodsToMask(movie.badperiods, nfr);
out.valid_frames = validfr;
out.reference_img = ref2d;
out.pixel_mask = pixmask;
out.nfr = nfr;
out.trial_num = getTrialNum(movie);
out.source_file = opts.source_file;
out.movie_fname = getMovieField(movie, 'fname');
out.params = struct( ...
    'smoothing', smoothing, ...
    'border_px', opts.border_px, ...
    'spatial_bin', opts.spatial_bin, ...
    'gradient_sigma', opts.gradient_sigma, ...
    'min_valid_frac', opts.min_valid_frac, ...
    'reference_supplied', ref_supplied, ...
    'consecutive_alignment', 'value(k) = sim(k-1,k); NaN at k = 1');
out.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
out.qc_file = '';

for i = 1:numel(metrics)
    mname = metrics{i};
    switch mname
        case 'pearson'
            [S, s] = simPearson(Xi, ri);
        case 'cosine'
            [S, s] = simCosine(Xi, ri);
        case 'spearman'
            [S, s] = simPearson(colRanks(Xi), colRanks(ri));
        case 'neg_euclidean'
            [S, s] = simNegEuclid(Xi, ri);
        case 'gradient_pearson'
            [S, s] = simPearson(Xg, rg);
    end
    Sf = nan(nfr, nfr, 'single');
    Sf(validfr, validfr) = single(S);
    sf = nan(nfr, 1);
    sf(validfr) = s;
    out.frame_similarity.(mname) = Sf;
    out.ref_similarity.(mname) = sf;
    out.consecutive_similarity.(mname) = [NaN; double(diag(Sf, 1))];
end

% ----------------------------------------------------------------- save
if opts.save_output
    fname = opts.fname;
    if isempty(fname) && ~isempty(opts.source_file)
        [~, fname] = fileparts(opts.source_file);
    end
    if isempty(fname)
        fname = out.movie_fname;
    end
    if isempty(fname)
        fname = 'movie';
    end

    outdir = opts.outdir;
    if isempty(outdir) && ~isempty(opts.source_file)
        outdir = fileparts(opts.source_file);
    end
    if isempty(outdir)
        p = getMovieField(movie, 'orig_fpath');
        if ~isempty(p) && isfolder(p)
            outdir = p;
        end
    end
    if isempty(outdir)
        outdir = pwd;
    end
    if ~isfolder(outdir)
        mkdir(outdir);
    end

    outfile = fullfile(outdir, [fname opts.flag '.mat']);
    out.qc_file = outfile;

    tosave = struct();
    tosave.qc = rmfield(out, 'frame_similarity');
    for i = 1:numel(metrics)
        tosave.(['frsim_' metrics{i}]) = out.frame_similarity.(metrics{i});
    end
    xv = fieldnames(opts.extra_vars);
    for i = 1:numel(xv)
        if isfield(tosave, xv{i})
            error('frameQC:extraVarName', 'extra_vars field ''%s'' clashes with a frameQC variable.', xv{i});
        end
        tosave.(xv{i}) = opts.extra_vars.(xv{i});
    end
    robust_io('save', outfile, tosave, '-v7.3');
    fprintf('frameQC: %d frames (%d valid), %d metric(s) -> %s\n', nfr, nv, numel(metrics), outfile);
end
end


%% ====================================================== local functions
function Y = cropAndBin(Y, b, bin)
% crop b pixels on each side, then average in bin x bin blocks (NaN-omitting)
[hh, ww, nf] = size(Y);
if b > 0
    if 2 * b >= min(hh, ww)
        error('frameQC:border', 'border_px = %d is too large for %dx%d frames.', b, hh, ww);
    end
    Y = Y(b+1:hh-b, b+1:ww-b, :);
    hh = hh - 2*b;
    ww = ww - 2*b;
end
if bin > 1
    hb = floor(hh / bin);
    wb = floor(ww / bin);
    if hb < 3 || wb < 3
        error('frameQC:bin', 'spatial_bin = %d is too large for %dx%d frames.', bin, hh, ww);
    end
    Y = Y(1:hb*bin, 1:wb*bin, :);
    Y = reshape(mean(reshape(Y, bin, hb, bin, wb, nf), [1 3], 'omitnan'), hb, wb, nf);
end
end

function [Xg, rg] = gradientFeatures(Yv, ref2d, pixmask, sigma)
% gradient magnitude images restricted to pixels whose finite differences
% only involve pixels inside pixmask
[hh, ww, nv] = size(Yv);
if hh < 3 || ww < 3
    error('frameQC:gradSize', 'Frames too small for the gradient metric.');
end
gm = pixmask(1:end-1, 1:end-1) & pixmask(1:end-1, 2:end) & pixmask(2:end, 1:end-1);
if nnz(gm) < 16
    error('frameQC:gradPixels', 'Fewer than 16 usable pixels for the gradient metric.');
end
Xg = zeros(nnz(gm), nv);
for t = 1:nv
    G = gradMag(Yv(:, :, t), pixmask, sigma);
    Xg(:, t) = G(gm);
end
G = gradMag(ref2d, pixmask, sigma);
rg = G(gm);
end

function G = gradMag(I, pixmask, sigma)
I(~pixmask) = mean(I(pixmask));    % neutral fill outside the analysed pixels
if sigma > 0
    I = imgaussfilt(I, sigma);
end
gx = diff(I, 1, 2);                % hh   x ww-1
gy = diff(I, 1, 1);                % hh-1 x ww
G = sqrt(gx(1:end-1, :).^2 + gy(:, 1:end-1).^2);   % hh-1 x ww-1
end

function [S, s] = simPearson(V, r)
Z = V - mean(V, 1);
Z = Z ./ vecnorm(Z, 2, 1);
z = r - mean(r);
z = z / norm(z);
S = Z' * Z;
s = Z' * z;
end

function [S, s] = simCosine(V, r)
U = V ./ vecnorm(V, 2, 1);
u = r / norm(r);
S = U' * U;
s = U' * u;
end

function [S, s] = simNegEuclid(V, r)
% -RMS difference. Centring on the mean frame leaves distances unchanged
% but avoids cancellation errors in |a|^2 + |b|^2 - 2a'b.
p = size(V, 1);
Vc = V - mean(V, 2);
sq = sum(Vc.^2, 1);
D2 = sq' + sq - 2 * (Vc' * Vc);
D2(D2 < 0) = 0;
S = -sqrt(D2 / p);
S(1:size(S, 1)+1:end) = 0;
s = -sqrt(mean((V - r).^2, 1))';
end

function R = colRanks(V)
% column-wise ranks with ties replaced by their average rank
[p, n] = size(V);
R = zeros(p, n);
rk = (1:p)';
for k = 1:n
    [vs, idx] = sort(V(:, k));
    g = cumsum([true; diff(vs) ~= 0]);
    avg = accumarray(g, rk) ./ accumarray(g, 1);
    R(idx, k) = avg(g);
end
end

function tn = getTrialNum(movie)
tn = NaN;
try
    v = movie.path.trial_num;
    if ~isempty(v) && isnumeric(v) && isfinite(v(1))
        tn = double(v(1));
    end
catch
end
if isnan(tn) && ~isempty(movie.badperiods) && size(movie.badperiods, 2) >= 3 ...
        && isfinite(movie.badperiods(1, 1))
    tn = movie.badperiods(1, 1);
end
end

function v = getMovieField(movie, field)
v = '';
try
    v = char(movie.path.(field));
catch
end
end
