classdef Preprocessing
    properties
        sj Subject
        autosave logical = false
        pl logical = true % whether to plot stuff
        verbose logical = true % false: only stage headers, progress bars and warnings
        headless logical = false % true: never show figure windows (figure files are saved all the same)
    end

    methods (Static)
        function ROImap_out = pruneROIs(ROImap_in)
            arguments
                ROImap_in double
            end

            % initialize output
            ROImap_out = zeros(size(ROImap_in));

            % relabel ROIs as 1:nrois, in the order of their labels
            isroi = ROImap_in ~= 0 & ~isnan(ROImap_in);
            [~,~,newlabs] = unique(ROImap_in(isroi));
            ROImap_out(isroi) = newlabs;
        end
    end

    methods (Access = protected)
        function obj = tail_sequence(obj,destinationFolder)

            % save anatomy images for each trial
            pplog('stage','  trial averages (%s)', destinationFolder);
            obj.sj.saveTrialAvgs(destinationFolder,obj.autosave);
            % save anatomical reference, based on the results of this
            % method
            pplog('stage','  reference image');
            pplog('run', @() obj.sj.retrieve_ref_img(destinationFolder,true,obj.autosave));
            % save a side-by-side subsampled avi movie of the results for
            % all the trials, for easy superficial visual inspection
            pplog('stage','  overview movie (sidebyside.avi)');
            pplog('run', @() RegistrationViewer(obj.sj,destinationFolder). ...
                subsampledMovieCollage.save('','avi','sidebyside'));
        end

        function saveHisteqReference(obj, name)
            % (re)build the CLAHE reference snippet from the current
            % contents of the histeq trials folder, using the frame
            % coordinates of the raw reference (references.raw/metadata.json),
            % and save it to references.histeq (overwriting).
            loc = obj.sj.locations;
            cd(fullfiletol(loc.subject_datapath, loc.histeqtrials))
            ref = pplog('run', @() obj.sj.retrieveSnippetfromCoords(fullfiletol( ...
                loc.subject_datapath, loc.references.raw,'metadata.json')));
            ref.metadata.Name = name;
            foutname = getFileNameSpecs(obj.sj.filelist(ref.metadata.Trial_relativenum).name).fname; % w/o extension
            foutpath = fullfiletol(loc.subject_datapath, loc.references.histeq);
            if ~exist(foutpath, 'dir'); mkdir(foutpath); end
            fout = fullfiletol(foutpath,[foutname,'.mat']);
            s.movie = ref; clear ref
            robust_io('save',fout,s,'-mat'); clear s
            cd(fullfiletol(loc.subject_datapath))
        end

        function stems = subjectFileStems(obj)
            % names (w/o extension) of the subject's movie files, in
            % filelist order: every processing step keeps these names, so
            % they select exactly the subject's movies in any stage folder
            % (named like Subject.Tiff2Movie names the MAT conversions)
            stems = arrayfun(@(f) extractBefore(f.name,'.'), obj.sj.filelist(:)', ...
                'UniformOutput', false);
        end

        function saveWinSizeLog(obj, results, filename)
            % one row per movie frame: averaging window its final warp was
            % computed with (NaN if interpolated, discarded or bad period)
            stems = obj.subjectFileStems;
            tabs = cell(numel(results),1);
            for i = 1:numel(results)
                win_size = results{i}.operation.final_win_size;
                status = results{i}.operation.frame_status;
                frame = (1:numel(win_size))';
                movie = repmat(string(stems{i}), numel(win_size), 1);
                tabs{i} = table(movie, frame, win_size, status);
            end
            writetable(vertcat(tabs{:}), filename);
        end

        function snip = loadBackgroundSnippet(obj, tag)
            % Background snippet (tag: 'PMToff' or 'noLight'), as specified
            % in orig_trials/<tag>_metadata.json:
            % - Internal_reference true: Frame_range of one of the trials
            % - Internal_reference false: the movie in references/<tag>, in
            %   full (Frame_range is ignored). Only if there is none:
            %   Frame_range of the common background movie.
            loc = obj.sj.locations;
            meta = readJson(fullfiletol(loc.subject_datapath, ...
                loc.orig_trials, [tag,'_metadata.json']));

            if meta.Internal_reference
                src = fullfiletol(loc.subject_datapath, loc.orig_trials, ...
                    obj.sj.filelist(meta.Trial_relativenum).name);
            else
                [src, candidates] = findBackgroundMovie(loc.subject_datapath, tag);
                if ~isempty(src)
                    if numel(candidates) > 1
                        warning('Several %s movies available. Selected: %s', ...
                            tag, candidates{1})
                    end
                    movie = Movie(src);
                    movie.path = getFileNameSpecs(src); % a MAT may store another path
                    snip = Snippet(movie, 1:size(movie.stack,3));
                    return
                end

                % last resort (same file name in checkPreprocessingInputs)
                src = fullfiletol(loc.general_datapath, ...
                    'TC_240218_TC0028_240213beh1b2_sxpDp_odorexp004_RPB3144501500AG_00035_00001.tif');
                warning('No movie in references/%s: using the common background movie %s', ...
                    tag, src)
            end

            snip = Snippet(src, meta.Frame_range(1):meta.Frame_range(2));
        end

        function stage(obj, fmt, varargin)
            % announce a processing stage; applies obj.verbose
            pplog('quiet', ~obj.verbose);
            pplog('stage', fmt, varargin{:});
        end

        function restore = hideFigures(obj)
            % headless mode: figures are created hidden for as long as the
            % output is kept in the calling method (also cleared on error).
            % Not applied to the whole session, so that the interactive
            % steps (selectROIs, TracesQC) still show their windows.
            restore = [];
            if ~obj.headless; return; end
            previous = get(groot,'DefaultFigureVisible');
            set(groot,'DefaultFigureVisible','off');
            restore = onCleanup(@() set(groot,'DefaultFigureVisible',previous));
        end
    end

    methods
        function obj = Preprocessing()
            
        end

        function obj = updateSubject(obj, loc)
            arguments
                obj 
                loc char = obj.sj.locations.rawtrials_rigidreg
            end
            obj.stage('Update subject anatomy/reference/local-corr from %s', loc);
            restorefigs = obj.hideFigures(); %#ok<NASGU> until this method returns

            cd(fullfiletol(obj.sj.locations.subject_datapath))
            
            obj.sj.anatomy_imgs = obj.sj.retrieve_trial_anatomies(loc);
            obj.sj.reference_img = pplog('run', @() obj.sj.retrieve_ref_img(loc));
            obj.sj.localcorr_imgs = obj.sj.retrieve_localcorr_maps(loc);

            % store as Subject traces source location
            obj.sj.locations.traces_src = loc;
            obj.sj = obj.sj.update_currentstate( ...
                'Trial anatomies and reference frame updated in Subject file');
            obj.sj.save2mat(obj.autosave)
            
            if obj.pl % plot anatomy
                SubjectViewer(obj.sj).visualize_anatomy_physFOV;
            end

            cd(fullfiletol(obj.sj.locations.subject_datapath))
        end
    
        function obj = createSubject(obj,subjectID,group,drive,datafolder,odordelay)
            arguments
                obj 
                subjectID char
                group char
                drive char = 'W:'
                datafolder char = 'scratch\gfriedri\caudtomm\testground'
                odordelay double = 0 % odor delay to nostril [sec]
            end

            obj.stage('Create subject %s', subjectID);

            locations = Locations;
            locations = locations.setSubjectID(subjectID);
            locations = locations.setDataFolder(datafolder);
            locations = locations.setDrive(drive);
            
            % startup
            cd(locations.subject_datapath)
            
            % Create a new Subject object (this is a new fish)
            subject = Subject('fish1',locations, group);
            
            % set known attributes
            subject.odor_delay = odordelay;
            subject.notes = ""; % load notes file

            % store
            obj.sj = subject;

        end
    
        function [obj, b] = replaceBadPeriodsWithNans(obj)
            obj.stage('Replace bad periods with NaNs');
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.orig_trials;
            
            % initialize Batch Process
            b = BatchProcess(BasicMovieProcessor('replace_badperiods_with_nans'));
            b.init.description = "Replace bad periods with nans in raw trials";
            b.parallelItems = true;
            b.maxMovieBytes = obj.sj.getMaxMovieBytes;
            b.nameFilter = obj.subjectFileStems; % only the subject's movies, in file order
            b = b.setDataPath(datapath);
            
            % run
            b = b.run;
            
            % move to layer 1 dir
            sourceFolder = fullfiletol(datapath, b.OutFolder);
            destinationFolder = obj.sj.locations.rawtrials;
            movedirTC(sourceFolder,destinationFolder)

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);
        end

        function [obj, b] = claheRawTrials(obj)
            obj.stage('CLAHE raw trials');
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.rawtrials;
            
            % initialize Batch Process
            b = BatchProcess(BasicMovieProcessor('clahe'));
            b.init.description = "CLAHE raw trials";
            b.parallelItems = true;
            b.maxMovieBytes = obj.sj.getMaxMovieBytes;
            b.nameFilter = obj.subjectFileStems; % only the subject's movies, in file order (not e.g. the last batch run result MAT)
            b = b.setDataPath(datapath);            
            
            % run
            b = b.run;
            
            % move to layer 1 dir
            sourceFolder = fullfiletol(datapath, b.OutFolder);
            destinationFolder = obj.sj.locations.histeqtrials;
            movedirTC(sourceFolder,destinationFolder)
            
            % save a separate clahe reference
            obj.saveHisteqReference("Raw Reference Image (CLAHE)");

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);
        end
    
        function [obj, b] = removeMovieBaseline(obj)
            obj.stage('Remove movie baseline');
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.rawtrials_rigidreg;

            % initialize Batch Process
            b = BatchProcess(BasicMovieProcessor('subtract_baseline'));
            b.init.description = "Removing baseline from registered raw trials";
            b.nameFilter = obj.subjectFileStems; % only the subject's movies, in file order (not e.g. the last batch run result MAT)
            b = b.setDataPath(datapath);

            % run
            b = b.run;
            charv = [char(datetime('today')), ' - hash:', b.hash, ' - ',b.init.description];
            obj.sj.log{end+1} = charv;

            % move to layer 1 dir
            sourceFolder = fullfiletol(datapath, b.OutFolder);
            destinationFolder = [obj.sj.locations.rawtrials_rigidreg,'_rmbase'];
            movedirTC(sourceFolder,destinationFolder)
            obj.sj.locations.rawtrials_rigidreg = destinationFolder;

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);


            obj.sj = obj.sj.update_currentstate('Movie baseline removed');
            cd(fullfiletol(obj.sj.locations.subject_datapath))
        end
    
        function [obj, b] = correctBidiScanningHisteq(obj)
            obj.stage('Bidirectional scan correction (CLAHE)');
            restorefigs = obj.hideFigures(); %#ok<NASGU> until this method returns
            % prep histeq trial movies
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.histeqtrials;
            obj.sj.Tiff2Movie(datapath)
            
            % initialize Batch Process
            b = BatchProcess(CorrectBidiScanning);
            b.init.description = "Correction of the bidirectional alignment artefact";
            b.init.detailed_description = "Based on the consensus transform across lines of the histeq reference image";
            b.nameFilter = obj.subjectFileStems; % only the subject's movies, in file order (not e.g. the last batch run result MAT)
            b = b.setDataPath(datapath); % only needed to get b.DataList - b.applyresults will set the new path anyway
            imgref = obj.sj.loadReferenceImg(obj.sj.locations.references.histeq);
            b.Processor = b.Processor.setReference(imgref);
            b.parallelItems = true;
            b.maxMovieBytes = obj.sj.getMaxMovieBytes;

            % precompute shifts and apply to everything
            comp = pplog('run', @() CorrectBidiScanning(Movie(imgref)).run(true));
            b.results = repmat({comp}, size(b.DataList));
            
            % run
            b = b.applyresults(datapath);
            charv = [char(datetime('today')), ' - hash:', b.hash, ' - ',b.init.description];
            obj.sj.log{end+1} = charv;
            
            % move to layer 1 dir
            sourceFolder = fullfiletol(datapath, b.OutFolder);
            destinationFolder = obj.sj.locations.histeqtrials;
            movedirTC(sourceFolder,destinationFolder,true) % in place

            % rebuild the CLAHE reference from the corrected trials, so that
            % registration aligns to a bidi-corrected reference
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            obj.saveHisteqReference("Raw Reference Image (CLAHE, bidi-corrected)");

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);

            cd(fullfiletol(obj.sj.locations.subject_datapath))
        end

        function [obj, b] = correctBidiScanningHisteq2Raw(obj)
            [obj, b] = correctBidiScanningHisteq(obj);
            obj.stage('Bidirectional scan correction: apply to raw trials');
            
            % apply computed shifts to the raw data
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.rawtrials;
            
            % run
            b = b.applyresults(datapath);
            charv = [char(datetime('today')), ' - hash:', b.hash, ' - ',b.init.description];
            obj.sj.log{end+1} = charv;
            
            % move to layer 1 dir
            sourceFolder = fullfiletol(datapath, b.OutFolder);
            destinationFolder = obj.sj.locations.rawtrials;
            movedirTC(sourceFolder,destinationFolder,true) % in place

            % refresh the raw reference from the corrected trials (same
            % trial/frame range as references.raw/metadata.json), so that
            % registration aligns to a bidi-corrected reference.
            % references.raw on disk is the user-provided input and is not
            % overwritten: Subject.reference_img is updated (and saved below)
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            obj.sj.reference_img = pplog('run', @() obj.sj.retrieve_ref_img(destinationFolder));

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);

            obj.sj = obj.sj.update_currentstate('Bidi correction complete');
            obj.sj.save2mat(obj.autosave)
            cd(fullfiletol(obj.sj.locations.subject_datapath))
        end

        % _________________________________________________
        % FRAME-BY-FRAME REGISTRATION

        function [obj, b] = rigidregHisteq(obj)
            obj.stage('Rigid registration (CLAHE)');
            % prep CLAHEd trials
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.histeqtrials;
            obj.sj.Tiff2Movie(datapath)

            % initialize Batch Process
            b = BatchProcess(RigidRegistration);
            b.init.description = "Rigid alignment of CLAHEd raw trials to the CLAHEd reference image";
            b.nameFilter = obj.subjectFileStems; % only the subject's movies, in file order (not e.g. the last batch run result MAT)
            b = b.setDataPath(datapath);
            imgref = obj.sj.loadReferenceImg(obj.sj.locations.references.histeq);
            b.Processor.reference_img=imgref;

            % run
            b = b.run;
            charv = [char(datetime('today')), ' - hash:', b.hash, ' - ',b.init.description];
            obj.sj.log{end+1} = charv;

            % move to layer 1 dir
            sourceFolder = fullfiletol(datapath, b.OutFolder);
            destinationFolder = obj.sj.locations.histeqtrials_rigidreg;
            movedirTC(sourceFolder,destinationFolder)

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);
        end
    
        function [obj, b] = rigidregHisteq2Raw(obj)
            [obj, b] = obj.rigidregHisteq();
            obj.stage('Rigid registration: apply CLAHE shifts to raw trials');
            
            % apply computed shifts to the raw data
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.rawtrials;
            b.init.detailed_description = "Result shifts applied to raw trials";
            b = b.applyresults(datapath);
            
            % move to layer 1 dir
            sourceFolder = fullfiletol(datapath, b.OutFolder);
            destinationFolder = obj.sj.locations.rawtrials_rigidreg_fromhisteq;
            movedirTC(sourceFolder,destinationFolder)

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);
            
            
            obj.sj = obj.sj.update_currentstate('Rigid alignment complete');
            cd(fullfiletol(obj.sj.locations.subject_datapath))

        end
    
        function [obj, b] = rigidregRaw(obj)
            obj.stage('Rigid registration (raw)');
            % prep CLAHEd trials
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.rawtrials;
            obj.sj.Tiff2Movie(datapath)
            
            % initialize Batch Process
            b = BatchProcess(RigidRegistration);
            b.init.description = "Rigid alignment of raw trials to the raw reference image";
            b.nameFilter = obj.subjectFileStems; % only the subject's movies, in file order (not e.g. the last batch run result MAT)
            b = b.setDataPath(datapath);
            imgref = obj.sj.reference_img;
            b.Processor.reference_img=imgref;
            
            % run
            b = b.run;
            charv = [char(datetime('today')), ' - hash:', b.hash, ' - ',b.init.description];
            obj.sj.log{end+1} = charv;
            
            % move to layer 1 dir
            sourceFolder = fullfiletol(datapath, b.OutFolder);
            destinationFolder = obj.sj.locations.rawtrials_rigidreg;
            movedirTC(sourceFolder,destinationFolder)

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);
            
            obj.sj = obj.sj.update_currentstate('Rigid alignment complete');
            obj.sj.save2mat(obj.autosave)
            cd(fullfiletol(obj.sj.locations.subject_datapath))
        end

        function [obj, b] = opticflowregRaw(obj, win_size)
            % win_size: temporal averaging window [frames] to compute the warps
            arguments
                obj
                win_size double = 1
            end
            obj.stage('Optic flow registration (raw)');
            % prep raw trials
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.rawtrials;
            obj.sj.Tiff2Movie(datapath)
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            
            % initialize Batch Process
            b = BatchProcess(OpticFlowRegistration);
            b.Processor.win_size = win_size;
            b.init.description = "OpticFlow alignment of raw trials to the rigidreg reference image";
            b.nameFilter = obj.subjectFileStems; % only the subject's movies, in file order (not e.g. the last batch run result MAT)
            b.keepOperationsInMemory = false; % warps stay on disk in inits/<hash>.mat
            b = b.setDataPath(datapath);
            imgref = obj.sj.reference_img;
            b.Processor.reference_img=imgref;
            b.Processor.init.original_path = fullfiletol(b.Processor.init.original_path, datapath);
            
            % run
            b = b.run;
            charv = [char(datetime('today')), ' - hash:', b.hash, ' - ',b.init.description];
            obj.sj.log{end+1} = charv;
            
            % move to layer 1 dir
            sourceFolder = fullfiletol(datapath, b.OutFolder);
            destinationFolder = obj.sj.locations.rawtrials_opticflowwarp;
            movedirTC(sourceFolder,destinationFolder)
            b.InitsPath = fullfiletol(obj.sj.locations.subject_datapath, destinationFolder, 'inits');

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);
            
            
            obj.sj = obj.sj.update_currentstate('Opticflow alignment complete');
            obj.sj.save2mat(obj.autosave)
            cd(fullfiletol(obj.sj.locations.subject_datapath))
        end
    
        function [obj, b] = opticflowregHisteq(obj, win_size)
            % win_size: temporal averaging window [frames] to compute the warps
            arguments
                obj
                win_size double = 1
            end
            obj.stage('Optic flow registration (CLAHE)');
            % prep raw trials
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.histeqtrials;
            obj.sj.Tiff2Movie(datapath)
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            
            % initialize Batch Process
            b = BatchProcess(OpticFlowRegistration);
            b.Processor.win_size = win_size;
            b.init.description = "OpticFlow alignment of raw trials to the rigidreg reference image";
            b.nameFilter = obj.subjectFileStems; % only the subject's movies, in file order (not e.g. the last batch run result MAT)
            b.keepOperationsInMemory = false; % warps stay on disk in inits/<hash>.mat
            b = b.setDataPath(datapath);
            imgref = obj.sj.loadReferenceImg(obj.sj.locations.references.histeq);
            b.Processor.reference_img=imgref;
            b.Processor.init.original_path = fullfiletol(b.Processor.init.original_path, datapath);
            
            % run
            b = b.run;
            charv = [char(datetime('today')), ' - hash:', b.hash, ' - ',b.init.description];
            obj.sj.log{end+1} = charv;
            
            % move to layer 1 dir
            sourceFolder = fullfiletol(datapath, b.OutFolder);
            destinationFolder = obj.sj.locations.histeqtrials_opticflowwarp;
            movedirTC(sourceFolder,destinationFolder)
            % warps now live here; opticflowHisteq2Raw reloads them from it
            b.InitsPath = fullfiletol(obj.sj.locations.subject_datapath, destinationFolder, 'inits');

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);
            
            
            obj.sj = obj.sj.update_currentstate('Opticflow alignment complete');
            obj.sj.save2mat(obj.autosave)
            cd(fullfiletol(obj.sj.locations.subject_datapath))
        end

        function [obj, b] = opticflowHisteq2Raw(obj, win_size)
            % win_size: temporal averaging window [frames] to compute the warps
            arguments
                obj
                win_size double = 1
            end
            [obj,b] = obj.opticflowregHisteq(win_size);
            obj.stage('Optic flow registration: apply CLAHE warps to raw trials');
            
            % apply computed shifts to the raw data
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.rawtrials;
            b.init.detailed_description = "Result warp applied to raw trials";
            % applying warps is serial, unlike computing them (compensate_recording
            % is already parallel over frames): parallel over trials here only
            b.parallelItems = true;
            b.maxMovieBytes = obj.sj.getMaxMovieBytes;
            b.moviesPerWorker = 8; % incl. the warp (2) and intermediate copies
            b = b.applyresults(datapath);
            
            % move to layer 1 dir
            sourceFolder = fullfiletol(datapath, b.OutFolder);
            destinationFolder = obj.sj.locations.rawtrials_opticflowwarp_fromhisteq;
            movedirTC(sourceFolder,destinationFolder)
            b.InitsPath = fullfiletol(obj.sj.locations.subject_datapath, destinationFolder, 'inits');

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);
            
            
            obj.sj = obj.sj.update_currentstate('Opticflow alignment complete');
            cd(fullfiletol(obj.sj.locations.subject_datapath))

        end

        function obj = allRegistration(obj)
            % every registration protocol, done sequentially
            obj = obj.allRigidReg;
            % then
            obj = obj.allWarpReg;
        end

        function obj = allRigidReg(obj)
            % every rigid registration protocol, done sequentially
            obj = obj.rigidregRaw;
            % then
            obj = obj.rigidregHisteq2Raw;
        end

        function obj = allWarpReg(obj)
            % every warp registration protocol, done sequentially
            obj = obj.opticflowregRaw;
            % then
            obj = obj.opticflowHisteq2Raw;
        end

        % _________________________________________________
        
        function [obj, b] = correctRegistrationResults(obj, retry_win_sizes)
            % retry_win_sizes: temporal averaging windows [frames, odd] used
            % to re-register failed frames, one pass each. Frames that still
            % fail after the last pass are interpolated or thrown out.
            % []: no retry.
            arguments
                obj
                retry_win_sizes double {mustBeInteger, mustBePositive} = [3 5]
            end
            if any(mod(retry_win_sizes,2)==0)
                error('Window sizes must be odd (centered on the frame).');
            end
            obj.stage('Registration correction');
            restorefigs = obj.hideFigures(); %#ok<NASGU> until this method returns
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.rawtrials_opticflowwarp_fromhisteq; % < path to pre-egistered movies
            sourcepath = obj.sj.locations.rawtrials; % < path to raw movies

            % check for consistent filenum across reference and source
            % folders
            [fileList, numFiles] = obj.sj.getFileListInSubfolder(datapath);
            [~, numFiles2] = obj.sj.getFileListInSubfolder(sourcepath);
            if numFiles~=obj.sj.getNFiles; warning( ...
                    'Number of movies found  in the destination folder is different from the number of trials.'); end
            if numFiles2~=obj.sj.getNFiles; warning( ...
                    'Number of movies found  in the source folder is different from the number of trials.'); end

            % quality control of registration results in datapath
            th = -5;
            v = RegistrationViewer(obj.sj,datapath);
            [~,~,putative_fails,hf] = v.QC(th); % identifying putatively failed frames
            close(hf) % only the QC figure of the final result is saved

            % CLAHE movies and reference, to recompute warps from
            warpsources = obj.sj.getFileListInSubfolder(obj.sj.locations.histeqtrials);
            warpsource_ref = obj.sj.loadReferenceImg(obj.sj.locations.references.histeq);

            % load batchprocess json (to have a list of init subhashes for the transformation outputs of each file)
            bias = 0; if contains(datapath,'2'); bias = numFiles; end
            filename = dir(fullfile(datapath,'*_init.json'));
            batchinit = readJson(fullfile(filename(1).folder,filename(1).name));
            initlist = batchinit.subHash(bias+(1:numFiles));
            
            % build 'results' array for operation
            results = cell(numFiles,1);
            nfr = obj.sj.getNFramesPerFile; % QC pads shorter files with rows of false
            for i = 1:numFiles
                op.fail_idx = putative_fails(1:nfr(i),i);
                op.preregmovie = fileList{i};
                op.transforminit = fullfile(datapath,'inits',[initlist{i},'.mat']);
                op.zscorethresh = th;
                op.retry_win_sizes = retry_win_sizes;
                op.warpsource = warpsources{i};
                op.warpsource_ref = warpsource_ref;

                results{i}.operation = op;

                results{i}.init = readJson(fullfile(datapath,'inits',[initlist{i},'_init.json']));
            end

            % initialize Batch Process
            b = BatchProcess(RegistrationCorrection);
            b.init.description = "Corrected registration results";
            b.init.detailed_description = "re-registered failed frames (window sizes: " + mat2str(retry_win_sizes) + ") + interpolated the remaining ones + added uncorrectable frames to badperiods";
            b.nameFilter = obj.subjectFileStems; % only the subject's movies, in file order (not e.g. the last batch run result MAT)
            b.results = results;
            b.parallelItems = true;
            b.maxMovieBytes = obj.sj.getMaxMovieBytes;
            % while retrying failed frames: raw, registered and CLAHE movies (3),
            % raw and registered without bad periods (2), cropped registered (1),
            % warps before and after the update (2 x 2)
            b.moviesPerWorker = 10;

            % run
            b = b.applyresults(sourcepath);
            
            % move to layer 1 dir
            sourceFolder = fullfiletol(sourcepath, b.OutFolder);
            destinationFolder = obj.sj.locations.rawtrials_opticflowwarp_fromhisteq_corrected;
            movedirTC(sourceFolder,destinationFolder)

            % log the final window size of each frame
            obj.saveWinSizeLog(b.results, fullfile(destinationFolder,'registration_win_size.csv'));
            
            % new QC on the output
            v = RegistrationViewer(obj.sj,destinationFolder);
            [~,~,~,hf] = v.QC(th);
            reopen_visible(hf);
            savefig(hf, fullfile(destinationFolder,'post-correction_qc.fig'));

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);
        end

        function obj = subtractIC(obj, idx)
            arguments
                obj 
                idx double = []
            end
            obj.stage('Subtract IC');
            restorefigs = obj.hideFigures(); %#ok<NASGU> until this method returns
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            datapath = obj.sj.locations.rawtrials_opticflowwarp_fromhisteq_corrected;

            %% check for pre-existing PCAICA output files
            FileIn{1} = 'pcaica_w.mat';
            FileIn{2} = 'pcaica.mat';
            if exist(FileIn{1},"file") && exist(FileIn{2},"file")
                pcaica_w = robust_io('load', FileIn{1}).pcaica_w;
                decomposition = robust_io('load', FileIn{2}).pcaica;
            else
                movie = PCAICA.getFull2PMovieSubsampled(obj.sj,datapath);
                decomposition = PCAICA(movie); 
                pplog('stage','  PCA/ICA decomposition');
                [decomposition, ~,~, pcaica_w, ~,~] = pplog('run', @() decomposition.run());

                % save figures (in a really stupid way, sorry)
                mkdir('figures')
                figs = findall(0, 'Type', 'figure');
                for i = 1:numel(figs)
                    fig = figs(i);
                    fname = sprintf('fig_%d.fig', i); % or use i instead of fig.Number
                    pplog('run', @() trySaveFig(fig, fullfiletol('figures',fname)));
                end
                close all
            end


            %%

            if isempty(idx)
                % select idx of ICs to reconstruct in isolation, so they can be
                % removed from the original data
                [~,idx] = sort(pcaica_w.spectral_bias.bias_scores,'descend');
                idx = idx(1); % isolate only the top low-freq-biased IC
            end
            fprintf('  Removing following ICs: %s\n', mat2str(idx)); % print IC #

            % resize weight maps to original size
            resize_factor = decomposition.operation.resize_factor;
            wmapsIC = pcaica_w.ICweightmaps.whole;
            wmapsIC = cellfun(@(x) imresize(x,'nearest','scale',resize_factor), ...
                wmapsIC,'UniformOutput',false);

            % re-linearize wmaps and eliminate pre-identified NaNs
            [wmapsIC, idx_nanfr, idx_nanpx] = pplog('run', @() cellfun(@(x) ...
                PCAICA.linearizeFrames(x, true,[],[],decomposition.init.method), ...
                wmapsIC, 'UniformOutput',false));
            idx_nanfr = idx_nanfr{1};
            idx_nanpx = idx_nanpx{1};

            % concatenate linearized maps to one 2d array
            wmapsIC = cell2mat(wmapsIC'); % [px x IC#]

            % useful later
            pxstd = pcaica_w.pxstdfullsize';
            pxstd(idx_nanpx) = [];
            pxmu = pcaica_w.pxmufullsize';
            pxmu(idx_nanpx) = [];

            % keep only idx
            to_elim = true(width(wmapsIC),1); to_elim(idx) = false;
            % The reconstruction operator is W = wmapsIC * pinv(Wnew), Wnew
            % being wmapsIC with all columns but idx set to zero. The rows of
            % pinv(Wnew) for the zeroed columns are zero, so W = left * right
            % with the factors below. W itself is [px x px] (> 100 GB) and is
            % never formed: ComponentReconstruction applies the factors.
            W.left = wmapsIC(:,~to_elim); % [px x numel(idx)]
            W.right = pinv(W.left); % [numel(idx) x px]

            % -------

            % package process parameters
            op.pxmu = pxmu;
            op.pxstd = pxstd;
            op.transform = W;
            op.idx_nanpx = idx_nanpx;
            op.inputmethod = decomposition.init.method;
            op.mode = 'nooffset';
            op.subtract_from_inputdata = true;

            % free the full subsampled movie and PCA results: the number of
            % parallel workers below depends on the available memory
            clear movie decomposition pcaica_w

            % single file run (test)
            %filename = 'OFreg_stacks_clahe2raw/TC_241213_TC0003_241209beh1B2_sxpDp_odorexp004_RPB3144501500AG_00002_00001.mat';
            %reconstructedIC = ComponentReconstruction(op,filename).run().data_processed;

            % initialize Batch Process
            b = BatchProcess(ComponentReconstruction(op));
            b.init.description = "Subtract top bias-scored IC from fully registered trials";
            b.parallelItems = true;
            b.maxMovieBytes = obj.sj.getMaxMovieBytes;
            % input movie, linearized input, reconstruction, temporary copy
            b.moviesPerWorker = 4;
            b.nameFilter = obj.subjectFileStems; % only the subject's movies, in file order (not e.g. the last batch run result MAT)
            b = b.setDataPath(datapath);            
            
            % run
            b = b.run;
            
            %% move to layer 1 dir
            sourceFolder = fullfiletol(datapath, b.OutFolder);
            destinationFolder = obj.sj.locations.rawtrials_opticflowwarp_fromhisteq_corrected_noIC;
            movedirTC(sourceFolder,destinationFolder)

            % save anatomy and visualization results to disk
            obj = obj.tail_sequence(destinationFolder);
        end
        
        function obj = selectROIs(obj, ROImap)
            arguments
                obj 
                ROImap double = [] 
            end
            % both GUIs show the same images: process them only once
            anatomy = prepareImagesForDisplay(obj.sj.anatomy_imgs);
            localcorr = prepareImagesForDisplay(obj.sj.localcorr_imgs);

            % select background ROIs
            obj.sj.backgroundROImap = imageSequenceGUI(...
                anatomy,...
                localcorr,...
                obj.sj.backgroundROImap,...
                'Select background ROIs (N->E->S->W)', true);
            obj.sj.backgroundROImap = obj.pruneROIs(obj.sj.backgroundROImap);
            
            % select cell ROIs
            if isempty(ROImap); ROImap = obj.sj.ROImap; end
            obj.sj.ROImap = imageSequenceGUI(...
                anatomy,...
                localcorr,...
                ROImap,...
                'Select neuronal somata', true);
            obj.sj.ROImap = obj.pruneROIs(obj.sj.ROImap);
            
            % save
            obj.sj = obj.sj.update_currentstate( ...
                'ROI selection complete');
            obj.sj.save2mat(obj.autosave, false) % uncompressed: faster
        end

        function obj = extractCalciumTraces(obj, outfolder, do_save, F0_window)
            % F0_window: only for continuous acquisitions, length [s] of the
            % sliding window for F0 (Inf: whole recording). Default: see
            % ActivityTraces. F0 is always computed per trial otherwise.
            arguments
                obj 
                outfolder char = pwd
                do_save logical = true
                F0_window double {mustBeScalarOrEmpty, mustBePositive} = []
            end
            obj.stage('Extract calcium traces');

            % temporary
            obj.sj.backgroundROImap = obj.pruneROIs(obj.sj.backgroundROImap);
            obj.sj.ROImap = obj.pruneROIs(obj.sj.ROImap);
            
            obj.sj = obj.sj.defineTraces; 
            if ~isempty(F0_window); obj.sj.traces.F0_window = F0_window; end
            cd(fullfiletol(obj.sj.locations.subject_datapath))
            
            cd(fullfiletol(obj.sj.locations.traces_src))

            % set PMToff and noLight
            obj.sj.traces = obj.sj.traces.setPMToff(obj.loadBackgroundSnippet('PMToff'));
            obj.sj.traces = obj.sj.traces.setNoLight(obj.loadBackgroundSnippet('noLight'));

            % get the actual traces
            obj.sj.traces = obj.sj.traces.defineFundamentalProperties(obj.sj);
            obj.sj.traces = obj.sj.traces.setDerivativeProperties;
            
            cd(fullfiletol(obj.sj.locations.subject_datapath))

            if do_save
                mode = 'full';
                fname = ['traces',mode,'.mat'];
                FileOut = fullfiletol(outfolder,fname);
                obj.sj.traces.save(FileOut,mode,obj.autosave);

                mode = 'light';
                fname = ['traces',mode,'.mat'];
                FileOut = fullfiletol(outfolder,fname);
                obj.sj.traces.save(FileOut,mode,obj.autosave);

                obj.sj.traces.Fpx = {}; 
            end                                 
            
            obj.sj = obj.sj.update_currentstate('Calcium traces extracted');
            obj.sj.save2mat(obj.autosave)

        end

        function obj = TracesQC(obj, ignore_previous)
            arguments
                obj 
                ignore_previous logical = false 
            end            

            obj.sj.traces = obj.sj.traces.setManually(ignore_previous);

            % expand with quality metrics (make use of TraceViewer)
        end

        function convertIntermediatesToSingle(obj)
            % Re-save the subject's intermediate movies with single instead
            % of double stacks (about half the size for registered movies;
            % values are rounded to ~7 digits). To be run once preprocessing
            % is complete. Never touched: orig_trials, trials, the raw
            % trials registered with the CLAHE warps, and the _IC results.
            obj.stage('Convert intermediate movies to single');
            loc = obj.sj.locations;
            folders = unique({loc.histeqtrials, ...
                loc.rawtrials_rigidreg, loc.histeqtrials_rigidreg, ...
                loc.rawtrials_rigidreg_fromhisteq, ...
                loc.rawtrials_opticflowwarp, loc.histeqtrials_opticflowwarp, ...
                loc.rawtrials_opticflowwarp_fromhisteq_corrected}, 'stable');
            protected = {loc.orig_trials, loc.rawtrials, ...
                loc.rawtrials_opticflowwarp_fromhisteq, ...
                loc.rawtrials_opticflowwarp_fromhisteq_corrected_noIC};
            folders = folders(~cellfun(@isempty, folders)); % '' is the subject folder
            folders = fullfiletol(loc.subject_datapath, folders);
            folders = folders(~ismember(lower(folders), ...
                lower(fullfiletol(loc.subject_datapath, protected))));

            % only the subject's movies (not e.g. batch results)
            files = {};
            for i = 1:numel(folders)
                f = fullfiletol(folders{i}, strcat(obj.subjectFileStems, '.mat'));
                files = [files, f(cellfun(@isfile, f))]; %#ok<AGROW>
            end
            n = numel(files);
            if n == 0
                fprintf('  no intermediate movies found\n');
                return
            end

            % each worker holds the double movie, and single and reloaded copies
            nworkers = memoryCappedWorkers(files, 4, obj.sj.getMaxMovieBytes);
            [status, msg] = deal(cell(1,n));
            [before, after] = deal(zeros(1,n));
            q = pplog('isquiet'); dq = [];
            pplog('start', n, 'files');
            if q && nworkers > 0; dq = pplog('queue'); end
            parfor (i = 1:n, nworkers)
                if nworkers > 0; pplog('worker', q, dq); end
                [status{i}, msg{i}, before(i), after(i)] = ...
                    pplog('run', @() convertMovieFileToSingle(files{i}));
                if ~isempty(dq); send(dq, 1); else; pplog('tick'); end
            end
            pplog('done');

            for i = find(~strcmp(status,'converted'))
                warning('Preprocessing:notConverted', '%s: %s (%s)', status{i}, files{i}, msg{i});
            end
            fprintf('  %d/%d movies converted: %.1f GB -> %.1f GB\n', ...
                nnz(strcmp(status,'converted')), n, sum(before)/1e9, sum(after)/1e9);
        end

    end
end

function trySaveFig(fig, fname)
% best effort: a figure that cannot be saved is skipped
    try; reopen_visible(fig); saveas(fig, fname, 'fig'); catch; end
end
