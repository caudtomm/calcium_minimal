%%% Preprocessing workflow

%% Initialize variables

clear all

%% locations
% data locations and subject come from workflow_config.json in the pwd
% (see workflow_config.example.json in the codebase root)
cfg = loadWorkflowConfig('preprocessing');
drive = cfg.drive;
datafolder = cfg.datafolder;
subjectID = cfg.subjectID;

cd(fullfile(drive,datafolder,subjectID))

% quiet: only stage headers, progress bars, results and (deduplicated) warnings
quiet = true;
pplog('quiet', quiet);

% headless: don't show figure windows during preprocessing (figure files are
% still saved). Steps that need manual input still open their windows.
headless = false;

%% bad period inference (manual input required)

% raw reference from references/rawtrials/metadata.json, saved as a Snippet
% in references/rawtrials/<movie name>.mat (picked up by the Subject later)
loc = Locations;
loc = loc.setSubjectID(subjectID);
loc = loc.setDataFolder(datafolder);
loc = loc.setDrive(drive);
[~, ref_img] = Subject.retrieveRawReference(loc);

[isbadframe, selection] = runBadPeriodInference('orig_trials','reference_img',ref_img);

%% input checks (manual check required)
checkPreprocessingInputs(subjectID,drive,datafolder,'quick',true);

%% startup preprocessing
p = Preprocessing;

%optional
p.autosave = true;
p.verbose = ~quiet;
p.headless = headless;

%% create fish (autosaving never applies to subject creation)

% The acquisition type is detected from the files in <subjectID>/orig_trials
% (run checkPreprocessingInputs(subjectID,drive,datafolder) first):
%  - <subjectID>_odor.csv present (new odor system), all tifs from the same
%    ScanImage acquisition number (<...>_<acq#>_<chunk#>): chunks of ONE
%    continuous acquisition; virtual trials and stimulation windows come
%    from the log (p.sj.stim_series, absolute frames of the chunk
%    concatenation). Valve names: <subjectID>_odor_stimtypes.csv.
%  - <subjectID>_odor.csv present, every tif with its own acquisition
%    number (ScanImage loop triggered at each trial): one tif per trial,
%    frames relative to each file, nothing inferred between trials.
%  - legacy LabVIEW file <subjectID>_<first trial#>: one tif per trial.
%  - neither: one continuous acquisition without stimulation.
% Bad periods (<subjectID>_badperiods.csv) are always per movie file
% (trial or chunk), with frames relative to that file.
% --------
subjectID = cfg.subjectID;
group = cfg.group;
odordelay = cfg.odordelay;
p = p.createSubject(subjectID,group,drive,datafolder,odordelay);
% remove bad periods and replace them with nan frames
p = p.replaceBadPeriodsWithNans;

% RECOMMENDED: check the trials/sidebyside.avi movie for any remaining 
% motion artefacts and update orig_trials/*_badperiods.csv. then, delete 
% trials/* and orig_trials/*.mat (trial mats only!) and rerun this cell.

%% load fish
load('fish1.mat')
fish1.locations = fish1.locations.setDrive(drive);
fish1.locations = fish1.locations.setDataFolder(datafolder);
p.sj = fish1; clear fish1
% --------

%% early preprocessing
% histogram equalization
p = p.claheRawTrials;

% correct bidirectional scan artefact
p = p.correctBidiScanningHisteq2Raw;

%% registration

% src = p.sj.locations.rawtrials;
% p = p.updateSubject(src);

% FOR TESTING
% % can run anywhereedit 
% p = p.allRigidReg;
% 
% % needs to run on windows (best use FAIM Workstations)
% p = p.allWarpReg;

% FOR DEPLOYMENT (run on Windows with sufficient RAM (128 GB is optimal))
% first pass: single frames (no temporal averaging)
p = p.opticflowHisteq2Raw(1);

% registration correction: failed frames are re-registered with increasing
% averaging windows; only what still fails after the last one is interpolated
% or thrown out. Window size of each frame: registration_win_size.csv
p = p.correctRegistrationResults([3 5]);

%% PCAICA
% to remove the most highly low-freq-biased IC (usually also the most variant in time)

p = p.subtractIC;

%% select best source of registration, after visual inspection of the results
src = p.sj.locations.rawtrials_opticflowwarp_fromhisteq_corrected_noIC;
p = p.updateSubject(src);

%% traces

p = p.selectROIs; % manual input required

p.sj = p.sj.setManually; % manual input required
p.sj.save2mat(p.autosave);

tracesfolder = 'traces\conservative2';
if ~isfolder(tracesfolder); mkdir(tracesfolder); end
% Independently triggered trials: traces are [t, roi, trial], F0 per trial.
% Continuous acquisitions (idle or with stimulations): one uninterrupted
% [t, roi] recording, F0 in a sliding window of 180 s (3rd input to change it,
% e.g. p.extractCalciumTraces(tracesfolder,true,300)).
p = p.extractCalciumTraces(tracesfolder,true);

p = p.TracesQC; % manual input required
p.sj.save2mat(p.autosave);

% save traces after QC
mode = 'light';
fname = ['traces',mode,'.mat'];
FileOut = fullfiletol(tracesfolder,fname);
p.sj.traces.save(FileOut,mode,p.autosave);

%% save disk space: convert intermediate movies to single
% run only once you are happy with the traces. Never touches orig_trials,
% trials, OFreg_stacks_clahe2raw and OFreg_stacks_clahe2raw_IC.
% For existing data folders, see tools/compressExistingData.m
% Registered movies take about half the space, rounded to ~7 digits. They are
% converted back to double when loaded, so any step can still be rerun.

p.convertIntermediatesToSingle;

%% construct Experiment
clear all

cfg = loadWorkflowConfig('experiment'); % workflow_config.json in the pwd
thisdrive = cfg.drive;
datafolder = cfg.datafolder;

tracesfolder = 'traces\manIC_conservative';

a = Experiment(fullfiletol(thisdrive,cfg.data_record),tracesfolder,'odorexp004_analysis');
a.locations = a.locations.setDrive(thisdrive);
a.locations = a.locations.setDataFolder(datafolder);


% load 'light' traces (without single px values). Lists the type of each
% session (trials / continuous / idle) and warns if a group mixes them: use a
% separate group in the data record for each type.
a = a.loadSubjectTraces;

a.name = "odorexp004_manICconservative_240526";
save(a.name,'a','-v7.3')

%% output backward compatible experiment structure and save to file

exp_name = char(strcat('exp_',a.name,'_iSR'));
experiment = a.convert2BackwardCompatibleStruct(exp_name);

% save to pwd
s.experiment = experiment;
robust_io('save',[exp_name,'.mat'],s,'-mat','-v7.3')

%%



