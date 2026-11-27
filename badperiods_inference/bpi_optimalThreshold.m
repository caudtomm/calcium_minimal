function [th, iou, accuracy, inferred] = bpi_optimalThreshold(s, pre)
%BPI_OPTIMALTHRESHOLD  Threshold that best reproduces pre-existing labels.
%   [th, iou, accuracy, inferred] = bpi_optimalThreshold(s, pre)
%
%   s    : similarity values (one per frame).
%   pre  : logical pre-existing bad-frame labels (same length as s).
%
%   Labeling rule (identical to badPeriodSelector):
%       inferred = ~(s >= th)
%   i.e. a frame is bad if its similarity is below th, or undefined (NaN).
%
%   The threshold maximising the IoU (Jaccard index, see
%   bpi_labelAgreement) between inferred and pre is found exhaustively
%   over all distinct cut points of s. Ties are resolved towards the
%   threshold that flags the fewest frames. The returned th is a value
%   for which the rule above reproduces exactly the reported iou/accuracy.
%
%   th       : optimal threshold (NaN if s has no finite values).
%   iou      : IoU at th.
%   accuracy : fraction of identically labelled frames at th.
%   inferred : labels obtained with th.
s = double(s(:));
pre = logical(pre(:));
N = numel(s);
if numel(pre) ~= N
    error('bpi_optimalThreshold:size', 'Similarity (%d) and label (%d) vectors differ in length.', N, numel(pre));
end

fin = isfinite(s);
v = s(fin);
p = pre(fin);
n = numel(v);

if n == 0   % every frame undefined -> every frame flagged, whatever th
    th = NaN;
    inferred = true(N, 1);
    [iou, accuracy] = bpi_labelAgreement(inferred, pre);
    return
end

% frames with undefined similarity are always flagged
TPc = nnz(pre & ~fin);
FPc = nnz(~pre & ~fin);
P = nnz(pre);

% flagging the k lowest finite values, k = 0..n
[vs, ord] = sort(v);
ps = p(ord);
k = (0:n)';
TP = TPc + [0; cumsum(double(ps))];
FP = FPc + (k - [0; cumsum(double(ps))]);
FN = P - TP;
TN = N - TP - FP - FN;

% a cut after position k is only realisable if it does not split ties
realisable = [true; vs(1:end-1) < vs(2:end); true];

den = TP + FP + FN;
iouk = TP ./ den;
iouk(den == 0) = 1;
iouk(~realisable) = -Inf;

[iou, i] = max(iouk);          % first max -> fewest flagged frames
kbest = k(i);
accuracy = (TP(i) + TN(i)) / N;

if kbest < n
    th = vs(kbest + 1);        % s < vs(k+1) flags exactly the k lowest values
else
    th = vs(n) + max(eps(vs(n)), eps);   % strictly above the maximum -> flag all
end
inferred = ~(s >= th);
end
