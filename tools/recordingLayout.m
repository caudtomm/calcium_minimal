function [L, nrec, rec, offset] = recordingLayout(acquisition_mode, file_nfr)
%RECORDINGLAYOUT  Where the frames of each movie file go in the trace arrays
%   [t, roi, recording], in which dim 3 is one independently triggered
%   recording.
%
%   'trials'     : every file is a recording of its own (dim 3 = trial).
%                  Files shorter than the longest one are to be padded.
%   'continuous' : the files are consecutive chunks of ONE recording: they
%                  are joined along time, and dim 3 has size 1.
%
% INPUTS
%   acquisition_mode : see Subject.acquisition_mode
%   file_nfr : number of frames of each movie file (Subject.filelist order)
%
% OUTPUTS
%   L      : size of dim 1 [frames]
%   nrec   : size of dim 3
%   rec    : [files,1] dim 3 index of each file
%   offset : [files,1] frame f of file i is at (offset(i)+f, :, rec(i))

file_nfr = file_nfr(:);
nfiles = numel(file_nfr);
switch acquisition_mode
    case 'continuous'
        L = sum(file_nfr);
        nrec = 1;
        rec = ones(nfiles,1);
        offset = cumsum([0; file_nfr(1:end-1)]);
    case 'trials'
        L = max(file_nfr);
        nrec = nfiles;
        rec = (1:nfiles)';
        offset = zeros(nfiles,1);
    otherwise
        error('Unknown acquisition mode: %s', acquisition_mode)
end
end
