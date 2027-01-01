root = pwd;
ds = dir(root);
ds = ds([ds.isdir]);
ds = ds(~ismember({ds.name},{'.','..'}));

numComponents = 10;
loader = @(p) loadTiffStack(p);

for i = 1:numel(ds)
    pth = fullfile(root, ds(i).name, 'tail_movies', 'rot', 'Head_vals');
    if ~exist(pth,'dir'), continue, end
    if exist(fullfile(pth,'pca_results.mat'),'file'), continue, end
    cd(pth)
    shardPaths = {dir('*r.tif').name}';
    if isempty(shardPaths), cd(root), continue, end
    try
        movie_pca_app(shardPaths, numComponents, loader, false, 'pca_results.mat');
    catch
    end
    cd(root)
end

%%
function [U, S, V, singularValues] = movie_pca_app(shardPaths, numComponents, loader, do_view, outFile)
%MOVIE_PCA_APP Perform PCA on a grayscale movie stored in shards.
%   movie_pca_app(shardPaths, numComponents, loader, do_view)
%
%   shardPaths   - cell array of file paths to movie shards
%   numComponents- number of principal components to compute (default = 10)
%   loader       - function handle @(path) returning HxWxT array (optional)
%   do_view      - boolean interactive plotting (default = false)
%   outFile      - optional output filename (''/default = no saving)
%
%   If loader is not provided, each shard file must contain a variable 'X'
%   with dimensions HxWxT.

    if nargin < 4
        do_view = false;
    end
    if nargin < 3
        loader = @(p) load_variable(p, 'X'); % default loader
    end
    if nargin < 2
        numComponents = 10;
    end

    % Determine size of each shard and total frame count
    [height, width, framesPerShard, frameIndices] = get_shard_sizes(shardPaths, loader);
    numPixels = height * width;
    totalFrames = sum(framesPerShard);

    % Compute mean image across all frames (streaming)
    meanImage = zeros(height, width, 'double');
    totalCount = 0;
    for i = 1:numel(shardPaths)
        data = double(loader(shardPaths{i}));
        meanImage = meanImage + sum(data, 3);
        totalCount = totalCount + size(data, 3);
    end
    meanImage = meanImage ./ totalCount;
    meanVector = meanImage(:);

    % Define a linear operator for svds
    Afun = @(x, op) apply_operator(x, op, shardPaths, loader, meanVector, ...
                                   framesPerShard, frameIndices, height, width);

    % Compute top numComponents principal components
    [U, S, V] = svds(@(x, op) Afun(x, op), [numPixels, totalFrames], numComponents);
    U = reshape(U, height, width, []);  % spatial maps
    singularValues = diag(S);

    % Save results to current path
    if nargin > 4 && ~isempty(outFile)
        save(outFile,'U','S','V','singularValues','meanImage','shardPaths','-mat')
    end

    % (optionally) Launch viewer UI for spatial maps & time courses
    if ~do_view; return; end
    launch_viewer(U, V, singularValues, shardPaths, loader, meanImage)
end

%% --- Helper functions below ---

function y = apply_operator(x, op, shardPaths, loader, meanVector, ...
                            framesPerShard, frameIndices, height, width)
% Streaming matrix-vector multiplication for svds.

    numComponents = size(x, 2);

    if nargin < 2 || strcmp(op, 'notransp')  % Forward multiplication A*x
        y = zeros(height * width, numComponents);
        for i = 1:numel(shardPaths)
            data = double(loader(shardPaths{i}));
            numFrames = framesPerShard(i);
            frameRange = frameIndices(i, 1):frameIndices(i, 2);

            reshapedData = reshape(data, [], numFrames) - meanVector;
            y = y + reshapedData * x(frameRange, :);
        end
    else  % Transpose multiplication A'*x
        totalFrames = sum(framesPerShard);
        y = zeros(totalFrames, numComponents);
        for i = 1:numel(shardPaths)
            data = double(loader(shardPaths{i}));
            numFrames = framesPerShard(i);
            frameRange = frameIndices(i, 1):frameIndices(i, 2);

            reshapedData = reshape(data, [], numFrames) - meanVector;
            y(frameRange, :) = y(frameRange, :) + reshapedData.' * x;
        end
    end
end

function [height, width, framesPerShard, frameIndices] = get_shard_sizes(shardPaths, loader)
% Get dimensions of shards and cumulative frame indices.
    framesPerShard = zeros(numel(shardPaths), 1);
    for i = 1:numel(shardPaths)
        data = loader(shardPaths{i});
        if i == 1
            [height, width, ~] = size(data);
        end
        framesPerShard(i) = size(data, 3);
    end
    cumulativeFrames = [0; cumsum(framesPerShard)];
    frameIndices = [cumulativeFrames(1:end-1) + 1, cumulativeFrames(2:end)];
end

function X = load_variable(path, varName)
% Load variable varName from file path.
    s = load(path, varName);
    X = s.(varName);
end

function launch_viewer(U, V, singularValues, shardPaths, loader, meanImage)
% Interactive viewer for spatial maps and time courses.

    numComponents = size(U, 3);

    fig = figure('Name', 'PCA Viewer', 'Color', 'w', ...
                 'Units', 'normalized', 'Position', [0.2 0.2 0.6 0.6]);
    ax1 = subplot(1, 2, 1);  % Spatial map
    ax2 = subplot(1, 2, 2);  % Time course

    slider = uicontrol('Style', 'slider', 'Units', 'normalized', ...
        'Position', [0.2 0.02 0.6 0.04], 'Min', 1, 'Max', numComponents, ...
        'Value', 1, 'SliderStep', [1/(numComponents-1) 1/(numComponents-1)], ...
        'Callback', @(~, ~) update_plot());
    textLabel = uicontrol('Style', 'text', 'Units', 'normalized', ...
        'Position', [0.82 0.02 0.15 0.04], 'String', '1', ...
        'BackgroundColor', 'w');
    colormap(ax1, 'gray')

    function update_plot()
        c = round(get(slider, 'Value'));
        set(slider, 'Value', c);
        set(textLabel, 'String', num2str(c));
        imagesc(ax1, U(:, :, c), percentile_limits(U(:, :, c), [1 99]));
        axis(ax1, 'image', 'off');
        title(ax1, sprintf('Spatial PC %d', c))

        t = (1:size(V, 1))';
        plot(ax2, t, V(:, c));
        grid(ax2, 'on');
        title(ax2, sprintf('Timecourse %d (σ=%.3g)', c, singularValues(c)))
    end
    update_plot()

    uimenu(fig, 'Label', 'Save maps', 'Callback', @(~, ~) save_maps());
    uimenu(fig, 'Label', 'Project & play', 'Callback', @(~, ~) project_and_play());

    function save_maps()
        [fileName, pathName] = uiputfile('pc_maps.mat');
        if isequal(fileName, 0), return; end
        pc_maps = U; pc_vals = singularValues; mean_img = meanImage;
        save(fullfile(pathName, fileName), 'pc_maps', 'pc_vals', 'mean_img', '-v7.3')
    end

    function project_and_play()
        answ = inputdlg({'Component #', 'Shard index'}, 'Project', [1 20], {'1', '1'});
        if isempty(answ), return; end
        c = str2double(answ{1});
        sidx = str2double(answ{2});
        data = double(loader(shardPaths{sidx}));
        numFrames = size(data, 3);
        uvec = U(:, :, c);
        tc = zeros(numFrames, 1);
        for t = 1:numFrames
            frameMinusMean = data(:, :, t) - meanImage;
            tc(t) = sum(frameMinusMean(:) .* uvec(:));
        end
        figure('Color', 'w');
        subplot(2, 1, 1); plot(tc); grid on; title('Shard timecourse')
        subplot(2, 1, 2);
        for t = 1:numFrames
            imagesc(data(:, :, t), percentile_limits(data(:, :, t), [1 99]));
            axis image off; title(sprintf('t = %d', t));
            drawnow;
        end
    end
end

function lims = percentile_limits(I, percentiles)
% Compute display limits based on percentiles.
    v = I(:);
    v = sort(v(~isnan(v)));
    a = v(max(1, round(numel(v) * percentiles(1) / 100)));
    b = v(min(numel(v), round(numel(v) * percentiles(2) / 100)));
    if a == b, a = min(v); b = max(v); end
    lims = [a b];
end
