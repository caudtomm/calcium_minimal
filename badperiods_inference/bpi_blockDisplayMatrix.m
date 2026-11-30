function Dm = bpi_blockDisplayMatrix(files, metric, nfr, offset, N, f)
%BPI_BLOCKDISPLAYMATRIX  Block-diagonal, block-averaged similarity matrix.
%   Dm = bpi_blockDisplayMatrix(files, metric, nfr, offset, N, f)
%
%   Builds the concatenated [N x N] frame-by-frame similarity matrix of all
%   trials (each trial's matrix on the diagonal, NaN between trials) and
%   averages it in f x f blocks for display, without ever materialising the
%   full N x N matrix. Bin j covers frames (j-1)*f+1 : j*f. NaNs are
%   ignored in the averages; bins without any finite value are NaN.
%
%   files  : frameQC files (trial order), each holding 'frsim_<metric>'
%   nfr    : frames per trial; offset : frame offset per trial; N = sum(nfr)
%   f      : display bin size (1 = full resolution)
%   Dm     : [ceil(N/f) x ceil(N/f)] single
M = ceil(N / f);
Ssum = zeros(M);
Scnt = zeros(M);
vname = ['frsim_' metric];

for k = 1:numel(files)
    s = robust_io('load', files{k}, vname);
    if ~isfield(s, vname)
        error('bpi_blockDisplayMatrix:missing', 'Variable ''%s'' not found in %s.', vname, files{k});
    end
    S = double(s.(vname));
    s = []; %#ok<NASGU>  free memory
    n = nfr(k);
    if ~isequal(size(S), [n n])
        error('bpi_blockDisplayMatrix:size', '''%s'' in %s is %dx%d, expected %dx%d.', ...
            vname, files{k}, size(S, 1), size(S, 2), n, n);
    end
    F = double(isfinite(S));
    S(F == 0) = 0;

    b = ceil((offset(k) + (1:n)') / f);   % display bin of each frame
    b0 = b(1);
    bl = b - b0 + 1;
    Ml = bl(end);
    B = sparse((1:n)', bl, 1, n, Ml);     % frame -> bin indicator
    idx = b0:(b0 + Ml - 1);
    Ssum(idx, idx) = Ssum(idx, idx) + full(B' * S * B);
    Scnt(idx, idx) = Scnt(idx, idx) + full(B' * F * B);
end

Dm = Ssum ./ Scnt;
Dm(Scnt == 0) = NaN;
Dm = single(Dm);
end
