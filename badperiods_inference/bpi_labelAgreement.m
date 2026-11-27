function [iou, accuracy] = bpi_labelAgreement(a, b)
%BPI_LABELAGREEMENT  Agreement between two logical bad-frame labelings.
%   [iou, accuracy] = bpi_labelAgreement(a, b)
%
%   iou      : intersection-over-union (Jaccard index) of the bad-frame sets,
%              |a & b| / |a | b|. Defined as 1 when both sets are empty.
%              Unlike accuracy, it is not inflated by the (usually large)
%              number of frames that both labelings call good.
%   accuracy : fraction of frames with identical labels.
a = logical(a(:));
b = logical(b(:));
if numel(a) ~= numel(b)
    error('bpi_labelAgreement:size', 'Label vectors differ in length (%d vs %d).', numel(a), numel(b));
end
u = nnz(a | b);
if u == 0
    iou = 1;
else
    iou = nnz(a & b) / u;
end
if isempty(a)
    accuracy = 1;
else
    accuracy = nnz(a == b) / numel(a);
end
end
