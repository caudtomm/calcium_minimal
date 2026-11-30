function mask = bpi_periodsToMask(periods, nfr)
%BPI_PERIODSTOMASK  Convert a bad-period table to a logical frame mask.
%   mask = bpi_periodsToMask(periods, nfr)
%
%   periods : [n x 3] table [trial_num, start, end] (Movie.badperiods format)
%             or [n x 2] table [start, end]. Frame indices are 1-based and
%             inclusive. May be empty.
%   nfr     : number of frames of the movie.
%   mask    : [nfr x 1] logical, true for frames inside any period.
%
%   Periods extending beyond nfr are clipped (with a warning); rows with
%   non-finite entries are ignored (with a warning).
arguments
    periods double
    nfr (1,1) double {mustBeInteger, mustBeNonnegative}
end

mask = false(nfr, 1);
if isempty(periods); return; end

switch size(periods, 2)
    case 3
        se = periods(:, 2:3);
    case 2
        se = periods;
    otherwise
        error('bpi_periodsToMask:format', ...
            'Bad periods must be [n x 3] ([trial start end]) or [n x 2] ([start end]); got %d columns.', ...
            size(periods, 2));
end

badrows = any(~isfinite(se), 2);
if any(badrows)
    warning('bpi_periodsToMask:nonfinite', 'Ignoring %d bad-period row(s) with non-finite entries.', nnz(badrows));
    se = se(~badrows, :);
end

if any(se(:) > nfr)
    warning('bpi_periodsToMask:clipped', ...
        'Bad periods extend beyond the movie length (%d frames) and were clipped.', nfr);
end

se = round(se);
for i = 1:size(se, 1)
    s = max(1, se(i, 1));
    e = min(nfr, se(i, 2));
    if s <= e
        mask(s:e) = true;
    end
end
end
