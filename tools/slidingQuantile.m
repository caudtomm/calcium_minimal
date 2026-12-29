function q = slidingQuantile(X, p, win)
%SLIDINGQUANTILE  Quantile of each column of X in a centered sliding window.
%
%   q = slidingQuantile(X, p, win)
%
%   X   : [t, n] (NaNs are ignored)
%   p   : quantile, e.g. .1
%   win : window length [frames]. If it covers all of X (or is Inf), q is
%         the quantile of the whole column.
%   q   : same size as X
%
%   The quantile is computed every win/10 frames and interpolated linearly
%   in between. Windows are cut at the ends of X. Windows with less than 10%
%   valid frames are skipped (interpolated over).

T = size(X,1);
if win >= T
    q = repmat(quantile(X,p,1), T, 1);
    return
end

half = max(1, round(win/2));
centers = unique([1:max(1,round(win/10)):T, T])';
qc = nan(numel(centers), size(X,2));
for i = 1:numel(centers)
    w = X(max(1,centers(i)-half):min(T,centers(i)+half), :);
    thisq = quantile(w,p,1);
    thisq(mean(~isnan(w),1) < .1) = NaN;
    qc(i,:) = thisq;
end

q = nan(size(X));
for j = 1:size(X,2)
    ok = ~isnan(qc(:,j));
    switch sum(ok)
        case 0 % too few valid frames anywhere
            q(:,j) = quantile(X(:,j),p,1);
        case 1
            q(:,j) = qc(ok,j);
        otherwise % constant beyond the first/last valid window
            c = centers(ok);
            t = min(max((1:T)', c(1)), c(end));
            q(:,j) = interp1(c, qc(ok,j), t);
    end
end
end
