function [pos, tn] = bpi_trialPositions(movfiles)
%BPI_TRIALPOSITIONS  Position of each movie file, from its file name.
%   [pos, tn] = bpi_trialPositions(movfiles)
%
%   tn  : [n x 1] trial (= ScanImage acquisition) numbers parsed with
%         getFileNameSpecs (NaN if not parsable)
%   pos : [n x 1] POSITION of each file, i.e. the rank of its
%         (trial number, chunk number) pair among the parsable files (NaN
%         where tn is NaN); the chunk number is the number following the
%         trial number (<...>_<acq#>_<chunk#>). This is the convention of
%         Subject.filelist and of column 1 of <subject>_badperiods.csv
%         (Subject.loadBadperiods / Tiff2Movie): one position per trial in
%         legacy data, one per chunk in continuous acquisitions.
%
%   Errors if two files share the same trial and chunk numbers.
arguments
    movfiles cell
end
nmov = numel(movfiles);
tn = nan(nmov, 1);
chunk = zeros(nmov, 1);
for i = 1:nmov
    [~, n, e] = fileparts(movfiles{i});
    try
        fs = getFileNameSpecs([n e]);
        v = fs.trial_num;
        if isnumeric(v) && isscalar(v)
            tn(i) = v;
            c = str2double(regexp(fs.extra, '^\d+', 'match', 'once'));
            if ~isnan(c); chunk(i) = c; end
        end
    catch
    end
end
ok = ~isnan(tn);
[ukeys, ~, ic] = unique([tn(ok), chunk(ok)], 'rows');
if size(ukeys, 1) < nnz(ok)
    error('bpi_trialPositions:dupTrial', 'Several movies share the same trial and chunk numbers.');
end
pos = nan(nmov, 1);
pos(ok) = ic; % unique(...,'rows') sorts by trial number, then chunk number
end
