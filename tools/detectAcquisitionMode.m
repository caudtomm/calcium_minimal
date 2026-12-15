function [mode, stimfile, mapfile] = detectAcquisitionMode(origdir, subjectID, min_trialnum)
%DETECTACQUISITIONMODE  Decide how the movie files in orig_trials relate to
%   trials, from the stimulus files present.
%
%   'continuous' : the movie files are consecutive chunks of ONE continuous
%                  acquisition. Virtual trials and stimulation windows come
%                  from the odor-system log <subjectID>_odor.csv (new odor
%                  system); without that file the acquisition has no
%                  stimulation (stimfile = '').
%   'trials'     : legacy layout, one movie file per trial, stimuli from the
%                  LabVIEW file <subjectID>_<min_trialnum %05d> (no ext.).
%
%   mapfile is the matching channel/valve -> stimulus name csv
%   ('' if there is no stimulus file).

odorlog = fullfiletol(origdir, [subjectID,'_odor.csv']);
legacy = fullfiletol(origdir, [subjectID,'_',num2str(min_trialnum,'%05.f')]);

if isfile(odorlog)
    mode = 'continuous';
    stimfile = odorlog;
    mapfile = fullfiletol(origdir, [subjectID,'_odor_stimtypes.csv']);
    if isfile(legacy)
        warning('Both %s and a legacy stimulus file %s exist: using the odor log (continuous acquisition).', ...
            odorlog, legacy);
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
