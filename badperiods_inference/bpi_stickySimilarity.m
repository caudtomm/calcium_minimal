function e = bpi_stickySimilarity(s, forced, nfr, inner_tolerance, refractory_period)
%BPI_STICKYSIMILARITY  Similarity that includes bridging and tail extension.
%   e = bpi_stickySimilarity(s, forced, nfr, inner_tolerance, refractory_period)
%
%   Thresholding the output,
%       isbad = ~(e >= threshold)
%   gives, for ANY threshold, exactly the result of these steps:
%     1. bad frames: ~(s >= threshold) | forced
%     2. bridging: bad periods separated by fewer than inner_tolerance good
%        frames are merged (default 5: gaps of up to 4 frames are closed)
%     3. tail: every resulting period is extended by refractory_period
%        frames at its end (periods are not bridged again afterwards)
%   Each trial is treated separately: nothing crosses trial borders.
%
%   This works because raising the threshold can only add bad frames, also
%   after steps 2 and 3: each frame has one value of the threshold at which
%   it turns bad. Hence BPI_OPTIMALTHRESHOLD(e, pre) finds the threshold that
%   is optimal for the complete rule.
%
%   s      : [N x 1] similarity to the reference (NaN = undefined = bad)
%   forced : [N x 1] logical, frames that are bad whatever the threshold
%   nfr    : [K x 1] frames per trial, sum(nfr) = N
%   e      : [N x 1], NaN where a frame is bad whatever the threshold
v = double(s(:));
v(isnan(v) | forced(:)) = -Inf;
e = v;
last = cumsum(nfr(:));
for k = 1:numel(last)
    idx = (last(k) - nfr(k) + 1):last(k);
    n = nfr(k);
    x = v(idx);
    b = x;
    % frames a..a+d are bad once both a and a+d are (gap of d-1 frames)
    for d = 2:min(inner_tolerance, n - 1)
        both = max(x(1:n-d), x(1+d:n));
        for j = 1:d-1
            b(1+j:n-d+j) = min(b(1+j:n-d+j), both);
        end
    end
    t = b;
    for j = 1:min(refractory_period, n - 1)
        t(1+j:n) = min(t(1+j:n), b(1:n-j));
    end
    e(idx) = t;
end
e(e == -Inf) = NaN;
end
