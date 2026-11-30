function files = bpi_listQCFiles(input, flag)
%BPI_LISTQCFILES  Resolve frameQC output file(s) from a file, folder or list.
%   files = bpi_listQCFiles(input, flag)
%
%   input : path to one frameQC .mat file, a folder containing frameQC files
%           (all '*<flag>.mat' files in it are used), or a cell/string array
%           of frameQC file paths.
%   flag  : filename suffix written by frameQC (default '_frameQC').
%   files : [K x 1] cellstr of existing files.
arguments
    input
    flag char = '_frameQC'
end

if iscell(input) || (isstring(input) && ~isscalar(input))
    files = cellstr(input(:));
elseif ischar(input) || isstring(input)
    input = char(input);
    if isfolder(input)
        d = dir(fullfile(input, ['*' flag '.mat']));
        d = d(~[d.isdir]);
        files = arrayfun(@(x) fullfile(x.folder, x.name), d(:), 'UniformOutput', false);
    elseif isfile(input)
        files = {input};
    else
        error('bpi_listQCFiles:notFound', 'Input not found: %s', input);
    end
else
    error('bpi_listQCFiles:type', 'Input must be a file path, a folder path, or a list of file paths.');
end

if isempty(files)
    error('bpi_listQCFiles:empty', 'No frameQC files (*%s.mat) found.', flag);
end
missing = ~cellfun(@isfile, files);
if any(missing)
    error('bpi_listQCFiles:missing', 'File(s) not found:\n%s', strjoin(files(missing), newline));
end
end
