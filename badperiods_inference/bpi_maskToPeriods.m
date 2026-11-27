function periods = bpi_maskToPeriods(mask, trial_num)
%BPI_MASKTOPERIODS  Convert a logical frame mask to a bad-period table.
%   periods = bpi_maskToPeriods(mask, trial_num)
%
%   mask      : logical vector, true = bad frame.
%   trial_num : value written to the first column (default NaN).
%   periods   : [n x 3] table [trial_num, start, end], 1-based inclusive
%               frame indices (same format as Movie.badperiods).
%               [0 x 3] if the mask has no true entries.
arguments
    mask
    trial_num (1,1) double = NaN
end

m = logical(mask(:));
d = diff([false; m; false]);
pstart = find(d == 1);
pend = find(d == -1) - 1;
periods = [repmat(trial_num, numel(pstart), 1), pstart, pend];
end
