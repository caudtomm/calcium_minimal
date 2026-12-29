classdef ActivityTraces
    % Calcium traces of one Subject.
    %
    % In all trace arrays [t, roi, trial], dim 3 is one independently
    % triggered recording (see recordingLayout):
    %   acquisition_mode 'trials'     : one movie file each. stim_series row i
    %                belongs to trial i, frames relative to the trial start.
    %                Shorter trials are padded with NaNs.
    %   acquisition_mode 'continuous' : the whole session is a single "trial"
    %                (ntrials = 1, L = all recorded frames). Stimulations, if
    %                any, are the rows of stim_series, in absolute frames.
    % getStimEvents and getEventTraces hide this difference.
    properties% (SetAccess = private)
        PMToff Movie % typically a Snippet
        noLight Movie % typically a Snippet

        ROImap double
        Nrois double
        neuron_IDs double
        background_IDs double


        acquisition_mode char = 'trials' % see above
        file_nfr double = [] % number of frames of each movie file

        ntrials double = 0 % size of dim 3 of the traces (1 if 'continuous')
        t double = []
        T double = 0
        L double = 0 % size of dim 1 of the traces [frames]: duration of the longest trial
        framerate double = 0

        % inherited from Subject
        subject_group char
        odor_delay double {mustBeNonnegative}
        stim_series table
        badtrials double = []
        badperiods % [trial, start, end], 'trial' being the index in dim 3
        anatomy double  
        anat_regions
    end
    properties  
        % 'continuous' acquisitions only: length [s] of the sliding window in
        % which F0 is computed, and of the blocks in which bad units are
        % detected. Inf: whole recording. (In mode 'trials', both are always
        % done per trial.)
        F0_window (1,1) double {mustBePositive} = 180

        % so called 'derivative properties', because they are derived from everything else
        techBase double = 0
        techNoise double = 0 % single-valued technical noise (variance of PMToff)
        techBaseMap double = [] % temporal avg of technical baseline (expected uniform)
        techNoiseMap double = [] % temporal avg of technical noise (expected uniform)

        dFnoise double % calculated on demand, using Peter Rupprecht's method [obj.N,1]
        
        Fnoise double % fluorescence noise for each ROI [t, roi, trial]
        F0 double % F0 for each ROI: [1, roi, trial], or [t, roi] if 'continuous'
        Fpx cell % each {roi} is a [t, px, trials] matrix of raw intensity values
        F double % average F per cell [t, roi, trials] (techBase removed)
        background_avgF double % avg F of the background ROIs [t,1,trial]
        
        intercell struct % values on the intrercellular space (ROI label 0)
        % fields:   avgF : avg F [t,1,trial]
        %           minF : lower 10% quantile of F [t,1,trial]
        %           medianF : median F [t,1,trial]

        dFoverF double
        dFoverF_good double
        pSpike double

        % inherited, not derivative
        subject_locations Locations
        
        % only temporarily public
        goodNeuron_IDs double
        N double = 0
        behavior2p % should be inherited from Subject
        behavior2p_scaling double
        
        % currently not implemented #### TODO in separate ActivityTraces = Process(ActivityTraces)
        baseline_periods cell % periods of inactivity for each ROI (base this on estimated FR?)
    end

    methods (Static)
        function traces_out = format(traces, ntrials)
            % assumes [time, cells] or [time,cells,trials]
            % arg 'ntrials' is only relevant if the input is 2D
            arguments
                traces double
                ntrials (1,1) double = 35
            end

            switch ndims(traces)
                case 2 % [time, cells], assume trials are concatenated along time
                    [T,N] = size(traces);
                    if mod(T, ntrials) ~= 0
                        error('Time dimension must be divisible by ntrials.');
                    end
                    T_per_trial = T / ntrials;
                    traces_out = reshape(traces, T_per_trial, ntrials, N);
                    traces_out = permute(traces_out, [1, 3, 2]); % [time, cells, trials]

                case 3 % [time, cells, trials], flatten to [time*trials, cells]
                    [T,N,ntrials] = size(traces);
                    traces_out = zeros(T*ntrials,N);
                    for i=1:ntrials
                        idx = (i-1)*T + [1:T];
                        traces_out(idx,:) = traces(:,:,i);
                    end

                otherwise
                    error('Too many input dimensions.')
            end
        end


        function traces = filter(traces,fs)
            arguments
                traces double % filter works along dim 1
                fs double % framerate [s]
            end

            % design filter (butterworth 4-poles)
            fcutoff = 3.8; % cutoff freq in Hz
            forder = 4; % filter order
            [b,a] = butter(forder,fcutoff/(fs/2),'low');

            % temporarily eliminate nans and infs
            was_problematic_val = isnan(traces) | isinf(traces);
            traces(was_problematic_val) = 0;

            % run filtering
            traces = filtfilt(b,a,traces);

            % reintroduce all problematic values as nans
            traces(was_problematic_val) = nan;
        end
    end

    methods (Static, Hidden) % not private: called on parallel workers
        function [Fpx,intercell] = readMoviePx(moviefile, nfr_expected, roipx, intercellpx)
            % pixel values of one movie file (see extractFpx)
            % roipx{roi}, intercellpx : linear indices of the pixels
            % Fpx{roi} : [t, px]; intercell.(avgF, minF, medianF) : [t, 1]
            disp(moviefile)
            movie = robust_io('load',moviefile,'movie').movie;
            nfr = size(movie.stack,3);
            if nfr ~= nfr_expected
                error('%s has %d frames, but %d were expected from the original movie.', ...
                    moviefile, nfr, nfr_expected)
            end
            stack = reshape(movie.stack,[],nfr); % [px, t]
            clear movie

            Fpx = cell(numel(roipx),1);
            for i_roi = 1:numel(roipx)
                thisroi = stack(roipx{i_roi},:)'; % [t, px]

                % scanimage will output a -1 in rare cases of
                % measurement error. replace those with NaNs
                thisroi(thisroi==-1) = nan;
                Fpx{i_roi} = thisroi;
            end

            % intercellular space pixels: summary stats only
            thisroi = stack(intercellpx,:)'; % [t, px]
            clear stack
            intercell.avgF = mean(thisroi,2,'omitmissing');
            intercell.minF = quantile(thisroi,.1,2);
            intercell.medianF = median(thisroi,2,'omitmissing');
        end
    end

    methods (Access = private, Static)
        % single-valued number of units
        function N = extractN(subject)
            N = numel(unique(subject.ROImap)) - 1; 
        end
    end

    methods %(Access=private)
        % define t [seconds] : 1d array, numel = frames
        function t = extractt(obj,subject)
            fs = subject.framerate;
            t = (0:obj.L-1)/fs; % exactly L elements, also for long recordings
        end

        % single-valued trial duration [s]
        function T = extractT(obj, subject)
            T = obj.L / subject.framerate;
        end

        function obj = assignROIs(obj,subject)
            neuronmap = subject.ROImap;
            backgroundmap = subject.backgroundROImap;

            bg_ids = unique(backgroundmap);
            obj.background_IDs = bg_ids(bg_ids~=0);

            offset = numel(obj.background_IDs);

            bg_ns = unique(neuronmap);
            bg_ns = bg_ns(bg_ns~=0);
            obj.neuron_IDs = bg_ns + offset;

            neuronmask = ismember(neuronmap,bg_ns);
            neuronmap = neuronmap + neuronmask*offset;
            
            obj.ROImap = backgroundmap + neuronmap;
            obj.Nrois = numel(obj.neuron_IDs) ...
                        + numel(obj.background_IDs);

            obj.goodNeuron_IDs = obj.neuron_IDs; % initalization
        end

        % retrieve the baseline intensity value given by technical
        % constraints (ex. PMT noise)
        function [techBase, techBaseMap] = defineTechnicalBaseline(obj)
            techBaseMap = obj.noLight.timeavg;
            techBase = mean(techBaseMap,"all",'omitmissing');
        end

        % retrieve the baseline noise value given by technical
        % constraints (ex. PMT noise variance)
        function [techNoise, techNoiseMap] = defineTechnicalNoise(obj)
            techNoiseMap = var(obj.noLight.stack,[],3);
            techNoise = var(obj.noLight.stack,[],'all');
        end
        
        % Average F of all pixels from background ROIs [t, 1, trial]
        function BGavgF = defineBGavgF(obj)
            % initialize vars
            traces = [];

            % pool pixelwise F(t)'s for each roi
            for i = 1:numel(obj.background_IDs)
                thisroi = obj.background_IDs(i);
                traces = [traces , obj.Fpx{thisroi}]; % [t, px, trials]
            end

            % remove technical baseline
            BGavgF = mean(traces,2,'omitmissing') - obj.techBase;
            % BGavgF = quantile(traces - obj.techBase,.1,2);
        end

        % F0 for each ROI: [1, roi, trial], or [t, roi] if 'continuous'
        % That's in principle: in practice, we check for large good-periods
        % and assume there might be changes in the overall
        % intensity of the image across those (as these might be across trials).
        % We compute the F0 independently for each of these periods, and
        % copy the value across the timespan of the period. Trials with no
        % major interruptions will then have the same F0 for each cell
        % across the whole trial length.
        function F0 = defineF0(obj)
            % threshold_duration = 5; %sec, for good periods only. the reason
            % % for this threshold is to avoid computing the F0 on periods
            % % too short, when the cell might be active.
            % 
            % % initialize output
            % F0 = nan(obj.L, obj.Nrois, obj.ntrials);
            % 
            % for i_trial = 1:obj.ntrials
            %     % find good periods
            %     thisbadperiods = obj.badperiods(obj.badperiods(:,1)==i_trial,:);
            %     thisgoodperiods = ~convertPeriods(thisbadperiods(:,[2,3]),1);
            %     paddingsize = obj.L - length(thisgoodperiods);
            %     thisgoodperiods = [thisgoodperiods; ones(paddingsize,1)];
            %     thisgoodperiods = convertPeriods(thisgoodperiods);
            %     trialcol = repelem(i_trial,size(thisgoodperiods,1),1);
            %     thisgoodperiods = [trialcol, thisgoodperiods];
            % 
            %     % use large enough periods only
            %     longgoodperiods = mergePeriods(thisgoodperiods, threshold_duration*obj.framerate);
            % 
            % 
            % 
            % 
            % 
            % end


            % compute (lowest 10th percentile of each ROI's per trial)
            % F0 = squeeze(quantile(obj.F - obj.background_avgF,.1,1)); % [roi, trials]
            if strcmp(obj.acquisition_mode,'continuous')
                % same, in a sliding window: follows slow drifts (e.g.
                % bleaching), as the F0 per trial does
                F0 = slidingQuantile(obj.F,.1,obj.F0_window*obj.framerate); % [t, roi]
            else
                F0 = quantile(obj.F,.1,1); % [1, roi, trials]
            end
        end
        
        % fluorescence noise for each ROI [t, roi, trial]
        function Fnoise = defineFnoise(obj)
            % initialize output
            Fnoise = nan(obj.L,obj.Nrois,obj.ntrials);

            % compute
            for i_roi = 1:obj.Nrois
                thisroi = obj.Fpx{i_roi}; % [t, px, trials]
                
                % remove technical baseline
                thisroi = thisroi - obj.techBase;

                % compute instantaneouse fluorescence noise as the 
                % variance across ROI px
                noisevals = var(thisroi,[],2,'omitnan'); % [t, 1, trials]
                Fnoise(:,i_roi,:) = noisevals;
            end
        end
        
        % defines dFoverF trace noise level using Peter Rupprecht's method [obj.N,1]
        function dFnoise = get.dFnoise(obj)
            traces_in = obj.dFoverF; % [t, roi, trials]

            traces = obj.format(traces_in, obj.ntrials);

            dFnoise = median(abs(diff(traces)),'omitmissing')/sqrt(obj.framerate);
            dFnoise = dFnoise(:) * 100;
        end

        function dFoverF_good = get.dFoverF_good(obj)
            dFoverF_good = obj.dFoverF(:,obj.goodNeuron_IDs,:);
        end
        
        % Function to extract raw traces, separately for each pixel, within
        % each ROI. Output Fpx is a cell array where each element is an ROI
        % and contains an [t, px, trials] matrix of raw intensity values.
        % Movies are read in parallel, one per worker, by as many workers as
        % fit in memory (serially if there is no pool, see memoryCappedWorkers)
        function [Fpx,intercell] = extractFpx(obj, subject)
            % find movies in the current folder
            nfiles = numel(obj.file_nfr);
            movies = cell(nfiles,1);
            for i = 1:nfiles
                movies{i} = find_daughter_file(subject.filelist(i).name,'mat');
                if isempty(fileparts(movies{i})) % workers have their own pwd
                    movies{i} = fullfiletol(pwd,movies{i});
                end
            end

            % where the frames of each file go in the output
            [~,~,rec,offset] = recordingLayout(obj.acquisition_mode, obj.file_nfr);

            % find the pixels of each ROI (exclude 0 = background)
            rois = unique(obj.ROImap); rois(rois==0) = [];
            roipx = arrayfun(@(r) find(obj.ROImap==r), rois, 'UniformOutput', false);
            intercellpx = find(obj.ROImap==0);

            % initialize outputs
            Fpx = cellfun(@(px) nan(obj.L, numel(px), obj.ntrials), roipx(:), ...
                'UniformOutput', false);
            [intercell.avgF, intercell.minF,intercell.medianF] = ...
                deal(nan(obj.L,1,obj.ntrials));

            % load each movie and extract each ROI's pixel values. Peak memory
            % of a worker: the movie, its transposed intercellular pixels,
            % the copies made by quantile / median, and the ROI pixels
            nworkers = memoryCappedWorkers(movies, 4, subject.getMaxMovieBytes);
            pplog('start', nfiles, 'movies');
            if nworkers == 0
                for i_file = 1:nfiles
                    [px, ic] = pplog('run', @() ActivityTraces.readMoviePx( ...
                        movies{i_file}, obj.file_nfr(i_file), roipx, intercellpx));
                    store(i_file, px, ic);
                    pplog('tick');
                end
            else
                % parfeval rather than parfor: results are stored as they
                % arrive, instead of holding a second copy of all of Fpx
                pool = gcp();
                running = parallel.FevalFuture.empty;
                running_file = []; % file read by each running task
                next = 1;
                try
                    while next <= nfiles || ~isempty(running)
                        while next <= nfiles && numel(running) < nworkers
                            running(end+1) = parfeval(pool, @ActivityTraces.readMoviePx, 2, ...
                                movies{next}, obj.file_nfr(next), roipx, intercellpx); %#ok<AGROW>
                            running_file(end+1) = next; %#ok<AGROW>
                            next = next + 1;
                        end
                        [i, px, ic] = fetchNext(running);
                        % console output of the worker (only warnings, if quiet)
                        txt = running(i).Diary;
                        pplog('run', @() fprintf('%s', txt));
                        store(running_file(i), px, ic);
                        running(i) = [];
                        running_file(i) = [];
                        pplog('tick');
                    end
                catch ME
                    if ~isempty(running); cancel(running); end
                    rethrow(ME);
                end
            end
            pplog('done');

            function store(i_file, px, ic)
                % put the values of one movie file in the output arrays
                fr = offset(i_file) + (1:obj.file_nfr(i_file));
                k = rec(i_file);
                for i_roi = 1:numel(px)
                    Fpx{i_roi}(fr,:,k) = px{i_roi};
                end
                intercell.avgF(fr,:,k) = ic.avgF;
                intercell.minF(fr,:,k) = ic.minF;
                intercell.medianF(fr,:,k) = ic.medianF;
            end
        end

        % average F per cell [t, roi, trials] (techBase removed)
        function F = defineF(obj)
            % initialize output
            F = nan(obj.L,obj.Nrois,obj.ntrials);
            
            % fill in each roi's F(t)
            for i = 1:obj.Nrois
                traces = mean(obj.Fpx{i},2,'omitmissing'); % [t, 1, trials]

                % remove technical baseline
                traces = traces - obj.techBase;

                % global scaling factor
                % scaling = obj.intercell.avgF; % [t]
                % traces = (traces./scaling).*mean(scaling,"all",'omitmissing');
                
                % store to output
                F(:,i,:) = traces;
            end
        end

        % dF/F0 per cell [t, roi, trials]
        function dFoverF = definedFoverF(obj)
            % F0 expands along time, if it has only one value per trial
            F0rep = obj.F0;

            % prepare background_avgF matrix for algebra

            % compute
            % dFoverF = (obj.F - obj.background_avgF - F0rep) ./ F0rep;
            % dFoverF = (obj.F - obj.intercell.minF - F0rep) ./ F0rep;
            dFoverF = (obj.F - F0rep) ./ F0rep;

            % % get average dFoverF for background ROIs
            % background_dFoverF = mean(dFoverF(:,obj.background_IDs,:),2,'omitmissing'); % [t,1,trials]
            % background_dFoverF_rep = repmat(background_dFoverF,[1,obj.Nrois,1]);
            % 
            % % subtract background average from all dFoverF (this is
            % % intended to remove global artefacts and fluctuations)
            % dFoverF = dFoverF - background_dFoverF_rep./2;

            % denoise
            dFoverF = obj.filter(dFoverF,obj.framerate);

            % avoid Inf
            dFoverF(isinf(dFoverF)) = nan;
        end

    end

    methods
        function obj = ActivityTraces(subject) % Constructor
            arguments
                subject Subject
            end

            % define all immutable properties 
            % (determined entirely by the Subject)
            obj.subject_locations = subject.locations;
            obj.subject_group = subject.group;
            obj.framerate = subject.framerate;
            obj.N = obj.extractN(subject);
            obj.acquisition_mode = subject.acquisition_mode;
            obj.file_nfr = subject.getNFramesPerFile;
            [obj.L, obj.ntrials, rec, offset] = ...
                recordingLayout(obj.acquisition_mode, obj.file_nfr);
            obj.T = obj.extractT(subject);
            obj.t = obj.extractt(subject);
            obj.odor_delay = subject.odor_delay;
            obj.stim_series = subject.stim_series;
            obj.badtrials = subject.badtrials;
            obj.badperiods = subject.badperiods; % [file, start, end], frames of each file
            if ~isempty(obj.badperiods)
                % ignore entries of files that do not exist
                obj.badperiods(~ismember(obj.badperiods(:,1), 1:numel(rec)),:) = [];
                i_file = obj.badperiods(:,1);
                obj.badperiods(:,1) = rec(i_file);
                obj.badperiods(:,2:3) = obj.badperiods(:,2:3) + offset(i_file);
            end
            obj.anatomy = subject.reference_img;
            obj.anat_regions = subject.anat_regions;

            obj = assignROIs(obj,subject);
        end

        function val = get.N(obj)
            try
                val = width(obj.dFoverF_good);
            catch
                val = obj.N;
            end
        end

        function obj = setBadtrials(obj,value)
            arguments
                obj 
                value double
            end

            obj.badtrials = value;

            obj = obj.elimBadTrials;
        end

        % # TODO : check behavior with partial arguments ################
        function obj = loadMovieData(obj,subject,fname_PMToffmeta,fname_noLightmeta)
            arguments
                obj
                subject Subject
                fname_PMToffmeta = ''
                fname_noLightmeta = ''
            end

            % load technical baseline and noise movie Snippets
            thisPMToff = subject.retrieveSnippetfromCoords(fname_PMToffmeta);
            obj = obj.setPMToff(thisPMToff);
            thisnoLight = subject.retrieveSnippetfromCoords(fname_noLightmeta);
            obj = obj.setNoLight(thisnoLight);

            % obj = obj.defineFundamentalProperties(subject);
        end

        function [trace, t] = getBehavior2PTrace(obj, trace_tag)
            allowed_tags = {'breathing_events', 'breathing_ipis', ...
                            'breathing_inst_freq', 'tail_motion', ...
                            'breathing_inst_freq_2p', 'tail_motion_2p', ...
                            'breathing_raw'};
            
            % initialize output
            trace = [];
            t = [];

            if isempty(obj.behavior2p)
                 % warning('Behavior2P data not available in this ActivityTraces object: returning empty trace.');
                return;
            end

            switch trace_tag
                case 'breathing_events'
                    trace = obj.behavior2p.Breathing.eventsFP;
                    t = obj.behavior2p.Breathing.t_resampled;
                case 'breathing_ipis'
                    trace = obj.behavior2p.Breathing.ipiFP;
                    t = obj.behavior2p.Breathing.t_resampled;
                case 'breathing_inst_freq'
                    trace = obj.behavior2p.Breathing.rateFP;
                    t = obj.behavior2p.Breathing.t_resampled;
                case 'tail_motion'
                    trace = obj.behavior2p.Tail.resampled;
                    t = obj.behavior2p.Tail.t_resampled;
                case 'breathing_inst_freq_2p'
                    trace = obj.behavior2p.Breathing.rate2p_FP;
                    t = obj.behavior2p.Breathing.t_rate2p;
                case 'tail_motion_2p'
                    trace = obj.behavior2p.Tail.resampled2p;
                    t = obj.behavior2p.Tail.t_resampled2p;
                case 'breathing_raw'
                    if isfield(obj.behavior2p.Breathing, 'resampled2p')
                        trace = obj.behavior2p.Breathing.resampled2p;
                        t = obj.behavior2p.Breathing.t_rate2p;
                    end
                otherwise
                    error('Trace tag %s not recognized. Allowed tags are: %s', ...
                      trace_tag, strjoin(allowed_tags, ', '));
            end
        end

        function obj = defineFundamentalProperties(obj,subject)
            arguments
                obj
                subject Subject
            end

            % define technical baseline and noise
            [obj.techBase, obj.techBaseMap] = obj.defineTechnicalBaseline();
            [obj.techNoise, obj.techNoiseMap] = obj.defineTechnicalNoise();
            
            % extract pixelwise raw intensity values for each ROI
            [obj.Fpx,obj.intercell] = obj.extractFpx(subject);
        end

        function obj = setDerivativeProperties(obj)
            obj.Fnoise = obj.defineFnoise();
            obj.F = obj.defineF();
            obj.background_avgF = obj.defineBGavgF();
            obj.F0 = obj.defineF0();

            obj.dFoverF = obj.definedFoverF();
            
            [obj.goodNeuron_IDs, obj.N, obj.dFoverF] = obj.defineGoodNeurons(true);
        end

        function [goodNeuron_IDs, newN, newdFoverF] = ...
                defineGoodNeurons(obj, do_capBadValues) % only temporarily public
            arguments
                obj 
                do_capBadValues logical = false;
            end
            
            newdFoverF = obj.dFoverF;

            minval = max([-10, quantile(obj.dFoverF(:),.001)]);
            maxval = min([20, quantile(obj.dFoverF(:),.999)]);

            IDX = [];
            [blocks, block_trial] = obj.getQCBlocks();
            for i = 1:numel(blocks) % necessary because 'find' will only give the column number with 2D matrix inputs
                thistrial = obj.dFoverF(blocks{i},:,block_trial(i));
                [~,idx] = find(thistrial > maxval | thistrial < minval);
                [idx_actuallybad,~] = findActualBaddies();
                IDX = [IDX;idx_actuallybad];
                
                if do_capBadValues
                    % 'correct' all bad values by capping. Of course, you
                    % should ignore 'actually bad units' anyways, by using
                    % the index array in obj.goodNeuron_IDs

                    % values too high
                    thistrial(thistrial > maxval) = maxval;

                    % values too low
                    thistrial(thistrial < minval) = minval;

                    % store to output
                    newdFoverF(blocks{i},:,block_trial(i)) = thistrial;
                end

            end
            
            % include also cells that are always NaN
            avg_dF_percell = mean(obj.dFoverF,[1,3],'omitmissing');
            [~,idx] = find(isnan(avg_dF_percell));
            IDX = [IDX;idx'];

            % avoid repetitions
            IDX = unique(IDX);

            idx = ones(obj.N,1);
            idx(IDX) = 0;
            goodNeuron_IDs = find(idx); % #### TODO : on multiple uses, does this not shift the ids? maybe better goodNeuron_IDs(idx) or something.. but careful with replace/not replace

            % update to N
            newN = numel(goodNeuron_IDs);


            function [idx_actuallybad,idx_isolatedBadValues] = findActualBaddies()
                th = .1; % percentage threshold of bad values in a trial (or block), required to label the unit as 'bad'

                idx_actuallybad = [];
                idx_isolatedBadValues = [];

                rois = unique(idx);

                for i_roi = 1:numel(rois)
                    portion_badvals = sum(idx==rois(i_roi))/numel(blocks{i});

                    if portion_badvals > th
                        idx_actuallybad = [idx_actuallybad; rois(i_roi)];
                    else
                        idx_isolatedBadValues = [idx_isolatedBadValues; rois(i_roi)];
                    end
                end

            end
        end

        % Stretches of data in which units are evaluated separately: trials,
        % or blocks of about F0_window if 'continuous'.
        % blocks{i}: frames; trial(i): index in dim 3
        function [blocks, trial] = getQCBlocks(obj)
            if ~strcmp(obj.acquisition_mode,'continuous')
                trial = (1:obj.ntrials)';
                nfr = obj.file_nfr(:);
                if isempty(nfr); nfr = repmat(obj.L,obj.ntrials,1); end % saved by an older version
                blocks = arrayfun(@(n) 1:n, nfr, 'UniformOutput', false);
                return
            end
            nblocks = max(1, round(obj.L/(obj.F0_window*obj.framerate)));
            edges = round(linspace(0, obj.L, nblocks+1));
            blocks = arrayfun(@(a,b) a+1:b, edges(1:end-1), edges(2:end), 'UniformOutput', false)';
            trial = ones(nblocks,1);
        end

        function series = convert2Series(obj, subject)
            arguments
                obj 
                subject = [];
            end

            if isempty(subject)
                FileIn = fullfile(obj.subject_locations.subject_datapath,'fish1.mat');
                disp('Subject input missing. Loading:'); disp(FileIn)
                fprintf('...')

                subject = robust_io('load',FileIn).fish1;
                fprintf(' loaded.')
                disp(''); disp('')
            end

            % construct data structure
            data.L = obj.L;
            data.N = obj.N;
            data.common_units = 1:obj.N;         
            data.trials = arrayfun(@(f) f.name, subject.filelist, 'UniformOutput', false);
            data.trial_num = 1:obj.ntrials;
            data.stim_type = obj.stim_series.stimulus;

            data.meta = subject.scanimage_metadata;
            data.meta.fspecs = getFileNameSpecs(subject.filelist(1).name);
            data.seriesid = subject.id;

            map = obj.ROImap;
            map(~ismember(map,obj.goodNeuron_IDs)) = 0;
            data.ROI_map_common = map;

            data.idx_by_stim_type = sortbyStimType(data);
            data.traces = traceFormat(obj.dFoverF(:,obj.goodNeuron_IDs,:));
            % data.traces = traceFormat(obj.pSpike(:,obj.goodNeuron_IDs,:));
            data.stim_on_sec = obj.stim_series.frame_onset(1)/obj.framerate;
            data.stim_off_sec = obj.stim_series.frame_offset(1)/obj.framerate;
            data.response_window = [data.stim_on_sec , data.stim_off_sec];
            data.f0_window = data.response_window - diff(data.response_window) - 3; % same duration, until 3 sec before response_window
            
            anat_regions = obj.anat_regions;
            for i = 1:numel(anat_regions.cells)
                idx = ismember(anat_regions.cells{i}, obj.goodNeuron_IDs);
                anat_regions.cells{i}(~idx)=[];
            end
            data.anat_regions = anat_regions;

            % store to output
            series.group = obj.subject_group;
            series.data = data;
        end
        
        function obj = setManually(obj, ignore_previous)
            arguments
                obj 
                ignore_previous logical = false 
            end            

            % manual identification of bad units
            badunits = checkTracesMan(obj,ignore_previous);
            if ignore_previous %                                ### 'goodunits' this can be output directly by checkTracesMan
                obj.goodNeuron_IDs = obj.neuron_IDs;
                obj.goodNeuron_IDs(badunits) = [];
            else
                obj.goodNeuron_IDs(ismember(obj.goodNeuron_IDs,badunits)) = [];
            end
        end

        function bad_unit_labs = checkTracesMan(obj,ignore_previous)
            arguments
                obj 
                ignore_previous logical = false 
            end
            % prompts to check traces manually
            % data = checkTracesMan(data)
            
            traces = obj.dFoverF;
            if ignore_previous  
                idx_toshow = obj.neuron_IDs;
            else
                idx_toshow = obj.goodNeuron_IDs;
            end

            to_del = [];
            prompt = 'Next bad unit: [''k'' to stop]';
            
            thistraces = traces(:,idx_toshow,1);
            for i_trial = 2:obj.ntrials
                thistraces = [thistraces; traces(:,idx_toshow,i_trial)];
            end
            h = TraceViewer(obj,idx_toshow).plotTracesInTime('F');
            figure; imagesc(thistraces); colorbar; xlabel('units')
            
            while true
                x = input(prompt,'s');
                y = str2num(x);
                if isempty(y)
                    if strcmp(x,'k'); break
                    else disp('Input invalid.'); continue;
                    end
                end
                
                to_del = [to_del; y];
                thistraces(:,y) = nan;
                imagesc(thistraces); colorbar;shg
            end
            
            close(gcf)
            close(h)

            bad_unit_labs = idx_toshow(unique(to_del));
        end

        % badtrials: trials, or rows of stim_series if 'continuous'
        function obj = elimBadTrials(obj)
            if ~strcmp(obj.acquisition_mode,'continuous')
                obj.dFoverF(:,:,obj.badtrials) = nan;
                return
            end
            if any(obj.badtrials > height(obj.stim_series))
                error('This continuous acquisition has only %d (virtual) trials.', height(obj.stim_series))
            end
            for i = obj.badtrials(:)'
                fr = max(1,obj.stim_series.trial_start(i)) : min(obj.L,obj.stim_series.trial_end(i));
                obj.dFoverF(fr,:,:) = nan;
            end
        end

        % 'trials'     : independently triggered trials
        % 'continuous' : continuous recording with stimulations
        % 'idle'       : continuous recording without any stimulation
        function type = getSessionType(obj)
            type = obj.acquisition_mode;
            if strcmp(type,'continuous') && height(obj.stim_series) == 0
                type = 'idle';
            end
        end

        % Stimulations as one table, for any session type (no rows if idle):
        %   row          : row of stim_series
        %   trial        : index in dim 3 of the traces
        %   frame_onset, frame_offset : frames in dim 1 of the traces, at the
        %                  nostril (odor_delay included). Offset is NaN if it
        %                  was not logged.
        %   stimulus     : stimulus name
        function events = getStimEvents(obj)
            row = (1:height(obj.stim_series))';
            if strcmp(obj.acquisition_mode,'continuous')
                trial = ones(size(row));
            else
                row = row(row <= obj.ntrials); % more trials may be logged than recorded
                trial = row;
            end
            delay = obj.odor_delay; if isempty(delay); delay = 0; end
            delay = round(delay*obj.framerate);
            frame_onset = obj.stim_series.frame_onset(row) + delay;
            frame_offset = obj.stim_series.frame_offset(row) + delay;
            stimulus = obj.stim_series.stimulus(row);

            events = table(row, trial, frame_onset, frame_offset, stimulus);
            % no odor valve opened, or stopped recording before it did
            events = events(events.frame_onset <= obj.L, :);
        end

        % Traces around each stimulation [t, roi, event], for any session
        % type. ps_lim: [start, end] relative to the stimulus onset [s].
        % Frames that were not recorded are NaN. The window may reach into
        % the neighbouring stimulations, if inter-stimulus intervals are short.
        % t: time from onset [s]; events: see getStimEvents (one row per event)
        function [M, t, events] = getEventTraces(obj, ps_lim, tracename)
            arguments
                obj
                ps_lim (1,2) double = [-4, 30]
                tracename char = 'dFoverF_good'
            end
            traces = obj.(tracename);
            events = obj.getStimEvents();
            rel = round(ps_lim(1)*obj.framerate) : round(ps_lim(2)*obj.framerate);
            t = rel/obj.framerate;
            M = nan(numel(rel), size(traces,2), height(events));
            for i = 1:height(events)
                fr = events.frame_onset(i) + rel;
                ok = fr >= 1 & fr <= size(traces,1);
                M(ok,:,i) = traces(fr(ok),:,events.trial(i));
            end
        end

        % Setter for read-only property 'PMToff' (type Movie)
        function obj = setPMToff(obj, newval)
            arguments
                obj
                newval Movie = Movie() % typically a Snippet
            end
            
            obj.PMToff = newval;
        end

        % Setter for read-only property 'noLight' (type Movie)
        function obj = setNoLight(obj, newval)
            arguments
                obj
                newval Movie = Movie() % typically a Snippet
            end

            obj.noLight = newval;
        end
        
        % Method to save Traces to a standalone mat file, with
        % minimal additional info if required (mode='light')
        function FileOut = save(obj,FileOut,mode,auto)
            arguments
                obj
                FileOut char = ''
                mode char = 'full'
                auto logical = false
            end
            
            % in case this was input as ''
            if isempty(FileOut)
                fname = [obj.subject_locations.subject_ID,'_traces',mode,'.mat'];
                FileOut = fullfiletol(obj.subject_locations.subject_datapath,fname);
            end

            % check for preexisting file with the same name
            if auto; b = true; else; b = prompt_overwrite(FileOut); end
            if ~b; return; end

            % CONSTRUCT THE traces FILE
            traces = obj;
            switch mode
                case 'full'
                case 'light'
                    traces.Fpx = {};
                otherwise
                    error('Specified saving mode is unknown for object of type %s',class(traces))
            end

            %save to file
            s.traces = traces;
            robust_io('save',FileOut,s,'-v7.3');
        end
    end

end
