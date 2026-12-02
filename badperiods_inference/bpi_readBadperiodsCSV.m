function badperiods = bpi_readBadperiodsCSV(csvfile)
%BPI_READBADPERIODSCSV  Read <subject>_badperiods.csv.
%   badperiods = bpi_readBadperiodsCSV(csvfile)
%
%   Same parsing as Subject.loadBadperiods: [n x 3] [trial_position,
%   start_frame, end_frame]; empty if the file is missing or has no rows.
%
% See also BPI_WRITEBADPERIODSCSV.
arguments
    csvfile char
end
badperiods = zeros(0, 3);
if ~isfile(csvfile); return; end
d = importdata(csvfile);
if isstruct(d) && isfield(d, 'data') && ~isempty(d.data)
    badperiods = d.data;
elseif isnumeric(d) && ~isempty(d)
    badperiods = d;
end
end
