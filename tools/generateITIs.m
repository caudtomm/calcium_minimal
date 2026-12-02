function itis = generateITIs(targetDuration, minITI, maxITI)
%GENERATEITIS Random intertrial intervals that sum to a target duration
%
% Usage:
%   itis = generateITIs(targetDuration)           % defaults: min 2, max 15
%   itis = generateITIs(targetDuration, minITI, maxITI)
%
% All values share the same unit (minutes by default). Returns a row
% vector of ITIs, each within [minITI, maxITI], whose sum equals
% targetDuration (to numerical precision), in random order.
%
% Example:
%   itis = generateITIs(120);   % ~14 ITIs of 2-15 min summing to 120 min
%   onsets = cumsum([0 itis]);  % cumulative trial onset times

    if nargin < 2 || isempty(minITI), minITI = 2;  end
    if nargin < 3 || isempty(maxITI), maxITI = 15; end

    nMin = ceil(targetDuration / maxITI);
    nMax = floor(targetDuration / minITI);
    if nMin > nMax
        error('generateITIs:infeasible', ...
            'No set of ITIs in [%g, %g] sums to %g.', minITI, maxITI, targetDuration);
    end

    % number of intervals: what a uniform draw would give on average
    n = round(targetDuration / mean([minITI maxITI]));
    n = min(max(n, nMin), nMax);

    % random draw, then iteratively rescale the free intervals and clip
    % to bounds until the sum matches the target
    itis = minITI + (maxITI - minITI) * rand(1, n);
    for k = 1:1000
        err = targetDuration - sum(itis);
        if abs(err) < 1e-9, break; end
        free = (err > 0 & itis < maxITI) | (err < 0 & itis > minITI);
        itis(free) = itis(free) + err * itis(free) / sum(itis(free));
        itis = min(max(itis, minITI), maxITI);
    end

    itis = itis(randperm(n));
end
