function ch2stimtype_map = read_stimtype_map(FileIn)
%READ_STIMTYPE_MAP  Read a <...>_stimtypes.csv: one header line, then one
%   row per odor channel/valve. Row k (after the header) is channel k; the
%   stimulus name is in column 2. Returns a column cell array of names.

if ~exist(FileIn,'file')
    error('no stimtype map file found: %s', FileIn)
end

N = importdata(FileIn);
ch2stimtype_map = {};
for i = 2:numel(N)
    x = strsplit(N{i},',');
    ch2stimtype_map{end+1} = x{2}; %#ok<AGROW>
end
ch2stimtype_map = ch2stimtype_map';
end
