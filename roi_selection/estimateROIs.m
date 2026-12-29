function estimates = estimateROIs(anatomy, localCorr, ROImap, cellDiameter, threshold)
% Estimate the position and outline of cell somata, as a starting point for
% manual editing in imageSequenceGUI.
%
% Bright (or ring-shaped) spots about as large as a cell are detected in the
% average of all trials, using both anatomy and local correlation, each
% normalized by its local contrast. Each spot is then outlined at a fraction
% of its peak height.
%
% anatomy      : [y,x,trials] trial averages. -1 and NaN mark missing pixels
% localCorr    : [y,x,trials] local correlation maps, or [] to use only the
%                anatomy
% ROImap       : [y,x] label map of existing ROIs, which are avoided.
%                Default: [] (none)
% cellDiameter : typical soma diameter [px]. Default: 12
% threshold    : minimum contrast of a cell, in robust standard deviations
%                of the whole image. Higher: fewer ROIs. Default: 1.5
%
% estimates    : [y,x] label map (0: no ROI) with only the new ROIs, as
%                1:n from the most to the least contrasted. ROIs never touch
%                each other, nor the existing ones

    if nargin < 2; localCorr = []; end
    if nargin < 3; ROImap = []; end
    if nargin < 4 || isempty(cellDiameter); cellDiameter = 12; end
    if nargin < 5 || isempty(threshold); threshold = 1.5; end

    if ~(isscalar(cellDiameter) && isfinite(cellDiameter) && cellDiameter >= 3)
        error('estimateROIs:cellDiameter', 'The cell diameter must be at least 3 px.');
    end
    if ~(isscalar(threshold) && isfinite(threshold))
        error('estimateROIs:threshold', 'The threshold must be a finite number.');
    end

    imsize = [size(anatomy,1), size(anatomy,2)];
    if isempty(ROImap); ROImap = zeros(imsize); end
    if ~isequal(size(ROImap), imsize) || ...
            (~isempty(localCorr) && ~isequal([size(localCorr,1), size(localCorr,2)], imsize))
        error('estimateROIs:size', 'Images and ROI map must have the same size.');
    end

    d = cellDiameter;
    anatomy = double(anatomy);
    anatomy(anatomy == -1) = nan;
    [contrast, valid] = localContrast(anatomy, d);
    if ~isempty(localCorr)
        [corrContrast, corrValid] = localContrast(double(localCorr), d);
        % where there is no correlation, rely on the anatomy
        both = valid & corrValid;
        contrast(both) = (contrast(both) + corrContrast(both)) / 2;
    end

    estimates = zeros(imsize);
    if ~any(valid(:)); return; end
    % pixels available for new ROIs: not in, nor adjacent to, existing ones
    free = valid & conv2(double(ROImap > 0), ones(3), 'same') < .5;

    %% detect cells: local maxima at the scale of a cell
    score = smoothValid(contrast, valid, .3*d) - smoothValid(contrast, valid, .6*d);
    v = score(valid);
    center = median(v);
    spread = 1.4826 * median(abs(v - center));
    if ~(spread > 0); return; end % flat image
    score = (score - center) / spread;
    score(~valid) = -inf;

    ismax = free & score >= threshold;
    padded = -inf(imsize + 2);
    padded(2:end-1, 2:end-1) = score;
    for di = -1:1
        for dj = -1:1
            ismax = ismax & score >= padded((2:end-1)+di, (2:end-1)+dj);
        end
    end
    [y, x] = find(ismax);
    [~, order] = sort(score(ismax), 'descend');
    y = y(order); x = x(order);

    % of maxima closer than a cell to each other, only keep the strongest
    keep = false(size(y));
    for i = 1:numel(y)
        keep(i) = ~any((y(keep)-y(i)).^2 + (x(keep)-x(i)).^2 < (.75*d)^2);
    end
    y = y(keep); x = x(keep);

    %% outline cells
    shape = smoothValid(contrast, valid, .17*d) - smoothValid(contrast, valid, d);
    maxRadius = .7*d;
    minArea = .3 * pi*(d/2)^2;

    % assign each pixel to the closest cell, if bright enough for it
    label = zeros(imsize);
    closest = inf(imsize);
    for i = 1:numel(y)
        [rows, cols] = window(y(i), x(i), maxRadius, imsize);
        [X, Y] = meshgrid(cols, rows);
        dist2 = (Y-y(i)).^2 + (X-x(i)).^2;
        thisshape = shape(rows, cols);
        peak = max(thisshape(dist2 <= (d/3)^2));

        isclosest = dist2 <= maxRadius^2 & dist2 < closest(rows, cols);
        patch = closest(rows, cols);
        patch(isclosest) = dist2(isclosest);
        closest(rows, cols) = patch;

        patch = label(rows, cols);
        patch(isclosest) = i * (thisshape(isclosest) > .4*peak);
        label(rows, cols) = patch;
    end
    label(~free) = 0;

    % leave a gap of 1 px between neighbors, at the expense of the weaker
    padded = zeros(imsize + 2);
    padded(2:end-1, 2:end-1) = label;
    for di = -1:1
        for dj = -1:1
            neighbor = padded((2:end-1)+di, (2:end-1)+dj);
            label(neighbor > 0 & neighbor < label) = 0;
        end
    end

    % one connected piece without holes per cell
    n = 0;
    for i = 1:numel(y)
        [rows, cols] = window(y(i), x(i), maxRadius + 1, imsize);
        [X, Y] = meshgrid(cols, rows);
        patch = label(rows, cols);
        % start from the center of the cell, which can be a dark nucleus
        seed = (Y-y(i)).^2 + (X-x(i)).^2 <= (d/3)^2;
        mask = grow(seed & patch == i, patch == i);

        outside = true(size(mask) + 2); % with a frame, to grow from
        outside(2:end-1, 2:end-1) = ~mask;
        border = true(size(outside));
        border(2:end-1, 2:end-1) = false;
        outside = grow(border, outside);
        holes = ~outside(2:end-1, 2:end-1) & ~mask;
        mask = mask | (holes & patch == 0 & free(rows, cols));

        if sum(mask(:)) < minArea; continue; end
        n = n + 1;
        patch = estimates(rows, cols);
        patch(mask) = n;
        estimates(rows, cols) = patch;
    end
end

% Trial average, as deviation from the surroundings in units of the local
% variability. Variability is not allowed to be much lower than typical, or
% noise would be amplified in empty regions.
function [out, valid] = localContrast(images, d)
    isdata = isfinite(images);
    ndata = sum(isdata, 3);
    images(~isdata) = 0;
    valid = ndata >= max(1, size(images,3)/2);
    avg = sum(images, 3) ./ max(ndata, 1);

    deviation = smoothValid(avg, valid, .15*d) - smoothValid(avg, valid, 1.5*d);
    variability = sqrt(max(0, smoothValid(deviation.^2, valid, 3*d)));
    out = deviation ./ (variability + median(variability(valid)) + eps);
    out(~valid) = 0;
end

% Gaussian smoothing that ignores invalid pixels and what is out of the image
function out = smoothValid(im, valid, sigma)
    halfwidth = ceil(3*sigma);
    k = exp(-(-halfwidth:halfwidth).^2 / (2*sigma^2));
    im(~valid) = 0;
    out = conv2(k, k, im, 'same') ./ max(conv2(k, k, double(valid), 'same'), eps);
    out(~valid) = 0;
end

% Rows and columns of a square window, cropped to the image
function [rows, cols] = window(y, x, radius, imsize)
    radius = ceil(radius);
    rows = max(1, y-radius) : min(imsize(1), y+radius);
    cols = max(1, x-radius) : min(imsize(2), x+radius);
end

% Part of a mask connected (by pixel sides) to a seed within it
function region = grow(region, mask)
    cross = [0 1 0; 1 1 1; 0 1 0];
    region = region & mask;
    npx = 0;
    while sum(region(:)) > npx
        npx = sum(region(:));
        region = mask & conv2(double(region), cross, 'same') > .5;
    end
end
