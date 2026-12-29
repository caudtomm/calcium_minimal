classdef BatchProcess < Process
% while constructing, specify processor-specific initialization
% manually for your use case. Then, run the batch process.

    properties
        Processor Process = BasicMovieProcessor('subtract_baseline')  % Instance of a subclass of Process to apply
        includeFilter char = '.mat' % should have private SetAccess, and call setDataPath when updated              ## TODO ##
        excludeFilter char = '' % should have private SetAccess, and call setDataPath when updated                  ## TODO ##
        % If not empty: only data files whose name without extension is
        % listed here are included, in this order (set before setDataPath
        % / applyresults). Used to process exactly the subject's movies.
        nameFilter cell = {}
        results cell
        OutFolder char = 'batch'
        % If false, each result's (heavy) 'operation' is dropped from
        % obj.results once it is saved to inits/<hash>.mat, and reloaded
        % from InitsPath one trial at a time by applyresults. Avoids
        % accumulating e.g. all optic-flow warps in memory and in the
        % batch summary .mat.
        keepOperationsInMemory logical = true
        % Folder holding the per-trial <hash>.mat files of obj.results.
        % Set by run(); update it if the output folder is moved.
        InitsPath char = ''
        % If true, items are processed in parallel, one per worker: each
        % worker loads, processes and saves whole movies, so only as many
        % are used as fit in memory (see memoryCappedWorkers). Meant for
        % processors that are not themselves parallel. Ignored if heavy
        % results are kept in memory.
        parallelItems logical = false
        % Upper limit to the number of workers (e.g. for shared machines)
        maxWorkers double = Inf
        % In-memory size of the largest movie, if known. Otherwise it is
        % estimated from the file sizes.
        maxMovieBytes double = 0
        % Peak number of movie-sized arrays held by a worker. Default:
        % input and output movie, plus one for saving
        moviesPerWorker double = 3
    end

    properties (SetAccess = private)
        DataPath = pwd;
        DataList  % List of data items (e.g., file paths, variables)
    end

    methods (Access = protected, Static)
        function [dataFiles,dataPath] = reformatDataList(item, includeFilter, excludeFilter)
            % Load data based on input type
            if isstruct(item) && isfield(item, 'name')  % Check for dir() output structure
                dataPath = item{1}.folder;
                dataFiles = {item.name};
            elseif ischar(item) || isstring(item)
                if exist(item, 'file') == 2  % Single file
                    dataFiles = {item};
                    dataPath = getFileNameSpecs(item).orig_fpath;
                elseif exist(item, 'dir') == 7  % Directory path
                    dataPath = item;
                    % Apply filters if specified
                    if exist('includeFilter', 'var') && ~isempty(includeFilter)
                        files = dir(fullfiletol(item, ['*',includeFilter]));  % List all files
                    else
                        files = dir(fullfiletol(item, '*'));
                    end
                    dataFiles = {files.name};

                    if exist('excludeFilter', 'var') && ~isempty(excludeFilter)
                        dataFiles = dataFiles(~endsWith(dataFiles, excludeFilter));
                    end
                else
                    error('Specified path does not exist: %s', item);
                end
            else
                error('Unsupported item type for loading data.');
            end
            
            % Filter for files
            dataFiles = dataFiles(isfile(fullfiletol(dataPath,dataFiles)));

            % check dataPath validity
            if isempty(dataPath) || ~isfolder(dataPath)
                dataPath = pwd;
            end
        end
        
        function processor = loadProcessor(processor,data)
            % assumes compatibility
            if isSubclassOf(processor, 'MovieProcessing')
                try
                    processor = processor.setDataRaw(data);
                catch
                    warning('this was not a Movie object! replaced with an empty Movie')
                    processor = processor.setDataRaw(Movie);            
                end
            else
                error('Behavior unspecified for this class!')
            end
        end
    end

    methods (Access = protected)
        function disp_runheader(obj)
            disp('')
            disp('###==============================###')
            disp('#------- Batch Run started --------#')
            disp('###==============================###')
            disp('')
            disp(['Hash : ', obj.hash])
            disp('')
            disp('')
        end    

        function str = genOutFolderName(obj)
            str = ['batch_', obj.hash];
        end
    end
    
    methods (Static, Hidden)
        function [result, processor] = runItemOnWorker(obj, item, prior, itemhash, ...
                islast, workdir, doapplyresults, outpath, outpath_inits, q, dq)
            % process one item as a batch of its own (see runItemsParallel).
            % processor is only returned for the last item
            pplog('worker', q, dq);
            olddir = cd(workdir);
            restoredir = onCleanup(@() cd(olddir)); %#ok<NASGU>

            obj.DataList = {item};
            if doapplyresults; obj.results = {prior}; end
            obj = pplog('run', @() obj.processItem(1, doapplyresults, ...
                outpath, outpath_inits, itemhash));

            result = obj.results{1};
            processor = [];
            if islast; processor = obj.Processor; end
            if q; send(dq, 1); end
        end
    end

    methods (Access = protected, Static)
        function data = loadData(item)            
            % Load data from one item of the file list
            data = robust_io('load',item);  % Assuming MATLAB .mat files or compatible types
        end
    end
    
    methods
        function obj = BatchProcess(processor, dataPath) % Constructor
            arguments
                processor Process
                dataPath = pwd;
            end
            obj = resetHash(obj);
            obj = setDataList(obj, dataPath);
            obj.results = {};
            obj.init.keep_heavy_res_in_memory = false;

            obj.Processor = processor;
            obj.Processor.init.superHash = obj.hash; % make sure hash 
            % attribution in the saved files is the batch hash;
        end

        function obj = resetHash(obj)
            obj = resetHash@Process(obj); % extend inherited method
            obj.OutFolder = obj.genOutFolderName();
        end

        function obj = run(obj)
            doapplyresults = obj.init.operation_precomputed;
            quiet = pplog('isquiet');
            
            % Signal registration start
            if quiet
                fprintf('  %s  (batch_%s)\n', obj.init.description, obj.hash);
            else
                obj.disp_runheader()
                if doapplyresults; disp('REAPPLYING PRECOMPUTED OPERATIONS TO A NEW DATASET'); end
            end

            obj.Processor.init.batch_run = true;
            % initialize list of files, process,  ...
            nData = numel(obj.DataList);
            % Preallocate cell array to store results
            if obj.init.keep_heavy_res_in_memory && ~doapplyresults
                obj.results = cell(1, nData);
            end
            % create results directory
            outpath = fullfiletol(obj.DataPath,obj.OutFolder);
            mkdir(outpath);
            % create inits directory
            outpath_inits = fullfiletol(outpath,'inits');
            mkdir(outpath_inits);

            % call specific process FOR each file;
            nworkers = 0;
            if obj.parallelItems && ~obj.init.keep_heavy_res_in_memory
                nworkers = memoryCappedWorkers(fullfiletol(obj.DataPath, obj.DataList), ...
                    obj.moviesPerWorker, obj.maxMovieBytes, obj.maxWorkers);
            end
            if nworkers > 0
                obj = obj.runItemsParallel(nworkers, doapplyresults, outpath, outpath_inits);
            else
                pplog('start', nData, 'files');
                for idx = 1:nData 
                    % in quiet mode, all console output of this item is captured
                    obj = pplog('run', @() obj.processItem(idx, doapplyresults, outpath, outpath_inits));
                    pplog('tick');
                end
                pplog('done');
            end
            
            obj.InitsPath = absPath(outpath_inits);

            obj.init.save(outpath,'json')
            try obj.Processor = getLight(obj.Processor); catch; end
            if ~obj.keepOperationsInMemory && isprop(obj.Processor,'operation')
                obj.Processor.operation = []; % last trial's operation, already on disk
            end
            pplog('run', @() save(getLight(obj,true),outpath)); % internal save fun
        end        

        function obj = runItemsParallel(obj, nworkers, doapplyresults, outpath, outpath_inits)
            % same as calling processItem on each item in order, on workers
            nData = numel(obj.DataList);
            items = obj.DataList;
            if doapplyresults; prior = obj.results(1:nData); else; prior = cell(1,nData); end
            % drawn together: workers seeding their own from the clock
            % could end up with the same hash
            rng('shuffle');
            hashes = cellstr(char(randi([97 122], nData, 20)));

            template = obj; % sent to all workers: leave out what is per item
            template.results = {};
            template.DataList = {};
            template.nameFilter = {};
            template.init.subHash = {};

            workdir = pwd; % paths can be relative
            res = cell(1,nData);
            lastproc = cell(1,nData);

            q = pplog('isquiet'); dq = [];
            pplog('start', nData, 'files');
            if q; dq = pplog('queue'); end
            parfor (idx = 1:nData, nworkers)
                [res{idx}, lastproc{idx}] = BatchProcess.runItemOnWorker(template, ...
                    items{idx}, prior{idx}, hashes{idx}, idx == nData, workdir, ...
                    doapplyresults, outpath, outpath_inits, q, dq);
            end
            pplog('done');

            % same final state as the serial loop
            obj.results(1:nData) = res;
            obj.init.subHash = [obj.init.subHash(:); hashes(:)];
            obj.Processor = lastproc{nData};
            obj = getLight(obj,true);
        end

        function obj = processItem(obj, idx, doapplyresults, outpath, outpath_inits, itemhash)
            % load, process and save item idx of obj.DataList
            % itemhash: optional, a new random hash by default
            data = obj.loadData(fullfiletol(obj.DataPath, obj.DataList{idx}));
            fields = fieldnames(data);
            data = data.(fields{1});
            try
                disp([data.path.fname,'.mat'])
            catch
                disp(['item #',num2str(idx)])
            end
            
            % load data into processor
            if nargin < 6
                obj.Processor = obj.Processor.resetHash;
            else
                obj.Processor = obj.Processor.resetHash(itemhash);
            end
            obj.Processor = obj.loadProcessor(obj.Processor,data);
            clear data
            if doapplyresults
                obj.Processor.init.operation_precomputed = true;
                obj.Processor.init.orig_computeHash = obj.results{idx}.init.hash;
                obj.Processor.operation = obj.getPrecomputedOperation(idx);
            end
            
            result = obj.Processor.run();  % Execute processing
            if obj.init.keep_heavy_res_in_memory
                obj.results{idx} = result;
            else
                obj.results{idx} = clearProperties(result,obj.Processor.heavyProperties);
            end
            
            % save result to disk
            result.data_processed.save(outpath,'mat') % always save results independently, 
            % including inits, in a new subfolder of the data folder;
            result.init.save(outpath_inits,'json')
            save(getLight(result),outpath_inits); % internal save fun
            if ~obj.keepOperationsInMemory
                % operation is now persisted in inits/<hash>.mat
                obj.results{idx}.operation = [];
            end
            obj.init.subHash{end+1} = result.hash;
            obj.init.subHash = obj.init.subHash(:); % make vertical
            clear result % free warp/movie before loading the next trial
            
            % do this for each iteration to save memory!
            obj = getLight(obj,true);
        end

        function obj = applyresults(obj,newdatapath)
            arguments
                obj
                newdatapath char
            end

            if isempty(obj.results)
                error('Precomputed results not found!')
            end
            obj.init.operation_precomputed = true;
            obj.init.orig_computeHash = obj.init.hash;
            obj = obj.resetHash;
            obj = obj.setDataPath(newdatapath);

            obj = obj.run();
        end
        
        function op = getPrecomputedOperation(obj, idx)
            % operation of precomputed result idx; reloaded from its
            % inits/<hash>.mat if it was dropped from memory
            op = obj.results{idx}.operation;
            if isempty(op)
                if isempty(obj.InitsPath)
                    error('BatchProcess:noInitsPath', ...
                        'Operation %d is not in memory and InitsPath is not set.', idx);
                end
                f = fullfiletol(obj.InitsPath, [obj.results{idx}.init.hash, '.mat']);
                if ~isfile(f)
                    error('BatchProcess:missingOperation', ...
                        'Precomputed operation %d not found: %s (was the folder moved without updating InitsPath?)', idx, f);
                end
                fprintf('Loading precomputed operation: %s\n', f);
                op = robust_io('load', f, 'process').process.operation;
            end
        end

        function obj = setDataPath(obj, datapath)
            [obj.DataList, obj.DataPath] = obj.reformatDataList(datapath,obj.includeFilter,obj.excludeFilter);
            if ~isempty(obj.nameFilter)
                obj.DataList = applyNameFilter(obj.DataList, obj.nameFilter, obj.DataPath);
            end
        end

        function obj = setDataList(obj, dataList)
            obj = setDataPath(obj, dataList);
        end
    end
end

function dataList = applyNameFilter(dataList, nameFilter, dataPath)
% keep (and order) the items of dataList whose name without extension is
% in nameFilter
    [~, stems] = cellfun(@fileparts, dataList, 'UniformOutput', false);
    [found, loc] = ismember(nameFilter, stems);
    if ~any(found)
        error('BatchProcess:noMatchingFiles', ...
            'None of the %d expected files found in %s.', numel(nameFilter), dataPath);
    end
    if ~all(found)
        warning('BatchProcess:missingFiles', '%d expected file(s) not found in %s: %s', ...
            sum(~found), dataPath, strjoin(nameFilter(~found), ', '));
    end
    dataList = dataList(loc(found));
end

function p = absPath(p)
% make a (possibly relative) folder path absolute w.r.t. the current folder
    if ~(startsWith(p, {'\','/'}) || ~isempty(regexp(p, '^[A-Za-z]:', 'once')))
        p = fullfiletol(pwd, p);
    end
end
