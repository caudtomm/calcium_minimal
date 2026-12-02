function [pos, tn] = bpi_trialPositions(movfiles)
%BPI_TRIALPOSITIONS  Trial position of each movie file, from its file name.
%   [pos, tn] = bpi_trialPositions(movfiles)
%
%   tn  : [n x 1] trial numbers parsed with getFileNameSpecs (NaN if not parsable)
%   pos : [n x 1] POSITION of each file, i.e. the rank of its trial number
%         among the parsable files (NaN where tn is NaN). This is the
%         convention of Subject.filelist and of column 1 of
%         <subject>_badperiods.csv (Subject.loadBadperiods / Tiff2Movie).
%
%   Errors if two files share a trial number.
arguments
    movfiles cell
end
nmov = numel(movfiles);
tn = nan(nmov, 1);
for i = 1:nmov
    [~, n, e] = fileparts(movfiles{i});
    try
        v = getFileNameSpecs([n e]).trial_num;
        if isnumeric(v) && isscalar(v); tn(i) = v; end
    catch
    end
end
ok = ~isnan(tn);
utn = unique(tn(ok));
if numel(utn) < nnz(ok)
    error('bpi_trialPositions:dupTrial', 'Several movies share the same trial number.');
end
pos = nan(nmov, 1);
[~, pos(ok)] = ismember(tn(ok), utn);
end
