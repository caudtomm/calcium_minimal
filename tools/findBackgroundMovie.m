function [moviepath, candidates] = findBackgroundMovie(subject_datapath, tag)
%FINDBACKGROUNDMOVIE  Subject-specific background movie, if there is one.
%   Looks in <subject_datapath>/references/<tag> (tag: 'PMToff' or
%   'noLight') for a movie: .mat (variable 'movie'), else .tif / .tiff.
%   The movie is meant to be used in full, as the background snippet.
%
%   moviepath  : full path of the movie, '' if none was found
%   candidates : names of all eligible movies (the first one is used)

arguments
    subject_datapath char
    tag char {mustBeMember(tag, {'PMToff','noLight'})}
end

moviepath = '';
folder = fullfiletol(subject_datapath, 'references', tag);
files = dir(folder);
names = {files(~[files.isdir]).name};
names = names(~startsWith(names, '.')); % e.g. macOS '._*' files

ismat = endsWith(names, '.mat');
istif = endsWith(names, {'.tif','.tiff'}, 'IgnoreCase', true);
candidates = [names(ismat), names(istif)]; % MAT takes precedence
if ~isempty(candidates)
    moviepath = fullfiletol(folder, candidates{1});
end

end
