function [mode, stimfile, mapfile] = detectAcquisitionMode(origdir, subjectID, min_trialnum, acqnum)
%DETECTACQUISITIONMODE  Decide how the movie files in orig_trials relate to
%   trials, from the stimulus files present and the ScanImage acquisition
%   number of each movie file (acqnum, one element per file).
%
%   'continuous' : the movie files are consecutive chunks of ONE continuous
%                  acquisition. Virtual trials and stimulation windows come
%                  from the odor-system log <subjectID>_odor.csv (new odor
%                  system); without that file the acquisition has no
%                  stimulation (stimfile = '').
%   'trials'     : one movie file per independently triggered trial. Stimuli
%                  come from the LabVIEW file <subjectID>_<min_trialnum %05d>
%                  (no ext.; legacy odor system), or from <subjectID>_odor.csv
%                  if the new odor system triggered a ScanImage loop.
%
%   With an odor log, the file names <subjectID>_<acq#>_<chunk#> decide: a
%   ScanImage loop gives every file its own acquisition number ('trials'),
%   whereas chunks of one acquisition share it ('continuous').
%
%   mapfile is the matching channel/valve -> stimulus name csv
%   ('' if there is no stimulus file).

odorlog = fullfiletol(origdir, [subjectID,'_odor.csv']);
legacy = fullfiletol(origdir, [subjectID,'_',num2str(min_trialnum,'%05.f')]);

if isfile(odorlog)
    if numel(acqnum) > 1 && numel(unique(acqnum)) == numel(acqnum)
        mode = 'trials';
    else
        mode = 'continuous';
    end
    stimfile = odorlog;
    mapfile = fullfiletol(origdir, [subjectID,'_odor_stimtypes.csv']);
    if isfile(legacy)
        warning('Both %s and a legacy stimulus file %s exist: using the odor log (mode ''%s'').', ...
            odorlog, legacy, mode);
    end
elseif isfile(legacy)
    mode = 'trials';
    stimfile = legacy;
    mapfile = [legacy,'_stimtypes.csv'];
else
    mode = 'continuous';
    stimfile = '';
    mapfile = '';
end
end
