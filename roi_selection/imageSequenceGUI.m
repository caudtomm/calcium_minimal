function ROImap = imageSequenceGUI(images,localCorr,ROImap,GUItitle,isPrepared,estimator)
% isPrepared : true if images and localCorr are already the output of
%              prepareImagesForDisplay (e.g. to open several GUIs on the
%              same images without processing them again). Default: false
% estimator  : function handle, estimates = estimator(ROImap,cellDiameter,threshold)
%              returning a label map of new ROIs (see estimateROIs). If
%              provided, a button to estimate ROIs is shown. Default: []

    if nargin<2; error('Not enough input arguments.'); end
    if nargin<5; isPrepared = false; end
    if nargin<6; estimator = []; end

    % Reformat and normalize images for visualization
    if ~isPrepared
        images = prepareImagesForDisplay(images);
        localCorr = prepareImagesForDisplay(localCorr);
    end

    % set default GUI title
    if ~exist("GUItitle",'var') || isempty(GUItitle)
        GUItitle = 'Image Sequence Viewer';
    end

    numImages = numel(images);

    if ~exist("ROImap",'var') || isempty(ROImap)
        % Initialize ROImap with zeros, same size as the first image
        ROImap = zeros(size(images{1}, 1), size(images{1}, 2));
    end
    

    %% Generate GUI

    % Create the main figure
    fig_h = 600;
    fig_w = 800;
    fig = figure('Name', GUItitle, 'NumberTitle', 'off', ...
                 'MenuBar', 'none', 'ToolBar', 'none', 'Position', [100, 100, fig_w, fig_h], ...
                 'KeyPressFcn', @keyPressCallback, 'WindowScrollWheelFcn', @mouseScrollCallback, ...
                 'WindowButtonDownFcn', @detectMouseClick);
    fig_szfactor = fig_w/fig_h;

    % Main image axes
    axMain = axes('Parent', fig, 'Units', 'normalized', ...
                  'Position', [0.2, 0.05, 0.75, 0.9]);

    % Initialize the main image. The graphics objects created here are
    % reused for the whole session: callbacks only update their data
    % (stacking new images in the axes makes each redraw slower)
    currentImageIndex = 1;
    hMainImage = imshow(images{currentImageIndex}, 'DisplayRange', [0 255], ...
                        'Parent', axMain, 'Colormap', gray(256));
    axis(axMain,'square')
    hold(axMain, 'on'); % Allow overlaying drawings
    fullXLim = get(axMain, 'XLim');
    fullYLim = get(axMain, 'YLim');
    axis(axMain, [fullXLim, fullYLim]); % fixed limits
    visualMode = 'raw_roi';
    isParula = false; % current colormap of the main axes

    % ROI overlay: uniform green, only visible (AlphaData) on the ROIs
    green = zeros([size(ROImap), 3], 'uint8');
    green(:,:,2) = 255;
    hOverlay = image('Parent', axMain, 'CData', green, ...
                     'AlphaData', zeros(size(ROImap)), ...
                     'HitTest', 'off', 'PickableParts', 'none');
    overlayOutdated = true; % ROImap changed since the last overlay update
    newOutlines = gobjects(0); % outlines of ROIs drawn since the last update


    % Panel for thumbnails
    thumbPanel_h = 0.9;
    thumbPanel_w = 0.15;
    thumbPanel = uipanel('Parent', fig, 'Units', 'normalized', ...
                         'Position', [0.05, 0.05, thumbPanel_w, thumbPanel_h]);
    thumbPfactor = thumbPanel_w/thumbPanel_h;
    szfactor = thumbPfactor/fig_szfactor;

    % Create thumbnails in the panel: all in one axes, in normalized panel
    % units, so that scrolling only requires to change its limits
    thumbSize = .85; % Size of each thumbnail
    initialOffset = .05; % Initial offset for scrolling
    offset = initialOffset;
    thumbAx = axes('Parent', thumbPanel, 'Units', 'normalized', ...
                   'Position', [0 0 1 1], 'Visible', 'off', ...
                   'XLim', [0 1], 'YLim', [0 1] - offset, 'YDir', 'normal', ...
                   'CLim', [0 255], 'Colormap', gray(256), 'NextPlot', 'add');
    disableDefaultInteractivity(thumbAx);
    thumbAx.Toolbar = [];
    thumbImages = gobjects(1, numImages);
    thumbTexts = gobjects(1, numImages);
    maxThumbPx = 256; % larger images are subsampled
    for i = 1:numImages
        step = max(1, floor(max(size(images{i}))/maxThumbPx));
        thumbImages(i) = image('Parent', thumbAx, ...
                               'CData', images{i}(1:step:end,1:step:end), ...
                               'CDataMapping', 'scaled', ...
                               'ButtonDownFcn', @(~,~) updateMainImage(i));

        % Overlay the index number on the thumbnail
        thumbTexts(i) = text(thumbAx, 0, 0, num2str(i), 'Color', 'yellow', ...
             'FontSize', 14, 'FontWeight', 'bold', 'HorizontalAlignment', 'center', ...
             'Clipping', 'on', 'HitTest', 'off', 'PickableParts', 'none');
    end
    % Frame around the selected thumbnail
    thumbRect = rectangle(thumbAx, 'EdgeColor', 'red', 'LineWidth', 3, ...
                          'HitTest', 'off', 'PickableParts', 'none');
    layoutThumbs();
    set(thumbPanel, 'SizeChangedFcn', @(~,~) layoutThumbs());

    % Button to clear all ROIs. It keeps the keyboard focus once clicked, so
    % it must forward key presses for the shortcuts to keep working
    uicontrol('Parent', fig, 'Style', 'pushbutton', 'Units', 'normalized', ...
              'Position', [0.05, 0.955, thumbPanel_w, 0.04], ...
              'String', 'Clear all ROIs', ...
              'Callback', @(~,~) clearAllROIs(), 'KeyPressFcn', @keyPressCallback);

    % Button to estimate ROIs, to be edited like the ones drawn by hand
    estimatedLabels = []; % estimated in this window, and not deleted since
    estimateSettings = {}; % last settings used: {cell diameter, threshold}
    if ~isempty(estimator)
        uicontrol('Parent', fig, 'Style', 'pushbutton', 'Units', 'normalized', ...
                  'Position', [0.05+thumbPanel_w+0.01, 0.955, thumbPanel_w, 0.04], ...
                  'String', 'Estimate ROIs', ...
                  'Callback', @(~,~) runEstimation(), 'KeyPressFcn', @keyPressCallback);
    end

    updateMainImage(currentImageIndex);

    % Pause the execution until the GUI is closed
    waitfor(fig);

    %% functions and callbacks

    % Callback to update the main image when a thumbnail is clicked
    function updateMainImage(index)
        currentImageIndex = index;
        showROIs = false;

        switch visualMode
            case {'raw','raw_roi'}
                cdata = images{currentImageIndex};
                showROIs = strcmp(visualMode,'raw_roi');
            case {'localcorr','localcorr_roi'}
                cdata = localCorr{currentImageIndex};
                showROIs = strcmp(visualMode,'localcorr_roi');
            case 'roimap'
                cdata = uint8(floor(ROImap/max(ROImap,[],'all')*256));
        end
        set(hMainImage, 'CData', cdata);

        if isParula ~= strcmp(visualMode,'roimap')
            isParula = ~isParula;
            if isParula; colormap(axMain, parula(256));
            else; colormap(axMain, gray(256)); end
        end

        % ROIs
        delete(newOutlines); newOutlines = gobjects(0);
        if showROIs && overlayOutdated
            set(hOverlay, 'AlphaData', 0.4 * double(ROImap > 0));
            overlayOutdated = false;
        end
        set(hOverlay, 'Visible', showROIs);

        highlightThumbnail(currentImageIndex);
    end

    % Function to handle mouse scroll
    function mouseScrollCallback(~, event)
        mousePosition = get(fig, 'CurrentPoint');  % Get the current mouse position

        % Determine if the mouse is over the thumbnail panel
        if mousePosition(1) >= 0.05 * fig.Position(3) && mousePosition(1) <= 0.25 * fig.Position(3) && ...
           mousePosition(2) >= 0.1 * fig.Position(4) && mousePosition(2) <= 0.9 * fig.Position(4)
            % If over the thumbnail panel, scroll the thumbnails
            mouseScrollThumbnails(event);
        else
            % If over the main image, zoom in/out
            mouseScrollZoom(event);
        end
    end

    % Function to handle mouse scroll for thumbnails
    function mouseScrollThumbnails(event)
        % Adjust the offset based on scroll direction
        scrollDirection = event.VerticalScrollCount;
        scrollSpeed = szfactor;
        shiftThumbs(offset + scrollDirection * scrollSpeed);
    end

    % Function to handle mouse scroll for zooming in/out on the main image
    function mouseScrollZoom(event)
        % Get the current axis limits
        axLimits = axis(axMain);
        % Get the cursor position within the axis
        cursorPoint = get(axMain, 'CurrentPoint');
        xCursor = cursorPoint(1, 1);
        yCursor = cursorPoint(1, 2);

        % Determine the zoom factor
        zoomFactor = 1.2;
        if event.VerticalScrollCount > 0
            % Zoom out
            newXLim = [xCursor - (xCursor - axLimits(1)) * zoomFactor, ...
                       xCursor + (axLimits(2) - xCursor) * zoomFactor];
            newYLim = [yCursor - (yCursor - axLimits(3)) * zoomFactor, ...
                       yCursor + (axLimits(4) - yCursor) * zoomFactor];
        else
            % Zoom in
            newXLim = [xCursor - (xCursor - axLimits(1)) / zoomFactor, ...
                       xCursor + (axLimits(2) - xCursor) / zoomFactor];
            newYLim = [yCursor - (yCursor - axLimits(3)) / zoomFactor, ...
                       yCursor + (axLimits(4) - yCursor) / zoomFactor];
        end

        % Set the new axis limits
        axis(axMain, [newXLim, newYLim]);
    end
   
   % Function to detect mouse clicks
    function detectMouseClick(~, ~)
        clickType = get(fig, 'SelectionType');
        mousePosition = get(fig, 'CurrentPoint');
        axPosition = getpixelposition(axMain, true);

        % Check if the click is within the main image axes
        if mousePosition(1) >= axPosition(1) && mousePosition(1) <= axPosition(1) + axPosition(3) && ...
           mousePosition(2) >= axPosition(2) && mousePosition(2) <= axPosition(2) + axPosition(4)
            if strcmp(clickType, 'alt')  % Right-click to reset zoom
                axis(axMain, [fullXLim, fullYLim]);
            end
        end
    end

    % Function to start freehand drawing
    function startFreehandDrawing(~, ~)
        % Create freehand ROI
        freehandROI = drawfreehand(axMain, 'Color', 'r', 'LineWidth', 2);

        if ~isempty(freehandROI) && isvalid(freehandROI)
            % Get the mask of the drawn ROI
            mask = createMask(freehandROI, hMainImage);
            outline = freehandROI.Position;

            % Delete the freehand ROI object
            delete(freehandROI);

            if ~any(mask,'all'); return; end % e.g. click without dragging

            % Find the next positive integer not used in ROImap
            nextLabel = max(ROImap(:)) + 1;

            % Update ROImap with the new ROI
            ROImap(mask) = nextLabel;
            forgetMissingEstimates();
            overlayOutdated = true;

            % Outline the new ROI (filled at the next image update)
            newOutlines(end+1) = line('Parent', axMain, ...
                'XData', outline([1:end 1],1), 'YData', outline([1:end 1],2), ...
                'Color', 'g', 'LineWidth', 1, ...
                'HitTest', 'off', 'PickableParts', 'none');
        end
    end

    function deleteROI()    
        % Notify the user that they can click on an ROI to delete it
        disp('Click on an ROI to delete it. Press ESC to exit deletion mode without deleting.');
    
        % Wait for the user to click on the image to select an ROI
        roiToDelete = [];
        fig.CurrentAxes = axMain;
        [x, y, button] = ginput(1); % Get a single mouse click position
        if isempty(x) || isequal(button, 27); return; end % Return or ESC

        % Ignore clicks outside of the main image
        if gca ~= axMain || any(round([y x]) < 1) || any(round([y x]) > size(ROImap))
            disp('No ROI found at the clicked position.');
            return
        end
    
        % Convert the clicked point to a binary mask
        if ~isempty(x) && ~isempty(y)
            % Get the ROI label at the clicked position
            clickedLabel = ROImap(round(y), round(x));
    
            if clickedLabel > 0
                % Create a mask of the ROI to delete
                roiToDelete = (ROImap == clickedLabel);
    
                % Remove the ROI from the ROImap
                ROImap(roiToDelete) = 0;
                forgetMissingEstimates();
                overlayOutdated = true;
    
                % Update the display by redrawing the image without the
                % deleted ROI
                updateMainImage(currentImageIndex);
            else
                disp('No ROI found at the clicked position.');
            end
        end
    end

    % Delete all ROIs of this window, after confirmation
    function clearAllROIs()
        nrois = numel(unique(ROImap(ROImap > 0)));
        if nrois == 0; disp('No ROIs to clear.'); return; end

        answer = questdlg(sprintf('Delete all %d ROIs? This cannot be undone.', nrois), ...
                          'Clear all ROIs', 'Clear all', 'Cancel', 'Cancel');
        if ~strcmp(answer, 'Clear all'); return; end % cancelled or closed

        ROImap(:) = 0;
        forgetMissingEstimates();
        overlayOutdated = true;
        updateMainImage(currentImageIndex);
    end

    % Estimate ROIs automatically. Repeating it replaces the previous
    % estimates, but never the ROIs drawn by hand or opened with the window
    function runEstimation()
        isEstimate = ismember(ROImap, estimatedLabels);
        kept = ROImap;
        kept(isEstimate) = 0;

        % propose the last settings, or the size of the ROIs already there
        if isempty(estimateSettings)
            labels = kept(kept > 0);
            diameter = 12;
            if ~isempty(labels)
                [~,~,idx] = unique(labels);
                diameter = max(3, round(2*sqrt(median(accumarray(idx(:),1))/pi)));
            end
            estimateSettings = {num2str(diameter), '1.5'};
        end
        answer = inputdlg({'Cell diameter [px]:', ...
                           'Threshold (higher = fewer ROIs):'}, ...
                          'Estimate ROIs', 1, estimateSettings);
        if isempty(answer); return; end % cancelled
        diameter = str2double(answer{1});
        threshold = str2double(answer{2});
        if ~(isreal(diameter) && isfinite(diameter) && diameter >= 3 && ...
             isreal(threshold) && isfinite(threshold))
            errordlg('The cell diameter must be a number >= 3, and the threshold a number.', ...
                     'Estimate ROIs');
            return
        end
        estimateSettings = answer(:)';

        estimates = estimator(kept, diameter, threshold);
        isnew = estimates > 0;
        offset = max(kept(:));
        ROImap = kept;
        ROImap(isnew) = estimates(isnew) + offset;
        estimatedLabels = unique(ROImap(isnew));
        overlayOutdated = true;
        fprintf('%d ROIs estimated.\n', numel(estimatedLabels));

        % make sure that the result is visible
        switch visualMode
            case 'raw'; visualMode = 'raw_roi';
            case 'localcorr'; visualMode = 'localcorr_roi';
        end
        updateMainImage(currentImageIndex);
    end

    % Labels of deleted ROIs can be used again for ROIs drawn by hand, which
    % must not be mistaken for estimates
    function forgetMissingEstimates()
        estimatedLabels = intersect(estimatedLabels, ROImap(:));
    end

    % Bottom left corner and size of a (square) thumbnail, in the units of
    % the thumbnail axes
    function [x0, y0, w, h] = thumbBox(index)
        panelpx = getpixelposition(thumbPanel);
        boxpx = [thumbSize, thumbSize*thumbPfactor] .* panelpx(3:4);
        sz = min(boxpx) ./ panelpx(3:4);
        w = sz(1); h = sz(2);
        x0 = 0.05 + (thumbSize - w)/2;
        y0 = thumbPfactor*(index-1) + (thumbSize*thumbPfactor - h)/2;
    end

    % Place all thumbnails (needed again only if the panel is resized)
    function layoutThumbs()
        for j = 1:numImages
            [x0, y0, w, h] = thumbBox(j);
            % XData and YData are the centers of the first and last pixels
            px = [w h] ./ size(thumbImages(j).CData, [2 1]);
            set(thumbImages(j), 'XData', [x0+px(1)/2, x0+w-px(1)/2], ...
                                'YData', [y0+h-px(2)/2, y0+px(2)/2]); % first row on top
            set(thumbTexts(j), 'Position', [x0+w/2, y0+h/2, 0]);
        end
        highlightThumbnail(currentImageIndex);
    end

    % Function to highlight the selected thumbnail
    function highlightThumbnail(index)
        [x0, y0, w, h] = thumbBox(index);
        set(thumbRect, 'Position', [x0, y0, w, h]);
    end

    % Scroll the thumbnails to the new offset
    function shiftThumbs(newoffset)
        maxUp = -szfactor/thumbSize* numImages + .1;
        maxDown = initialOffset;

        offset = newoffset;
        % Limit the scrolling to the image sequence boundaries
        if offset > maxDown
            offset = maxDown;
        elseif offset < maxUp
            offset = maxUp;
        end

        set(thumbAx, 'YLim', [0 1] - offset);
    end

    % Function to handle key press events (up/down arrow keys)
    function keyPressCallback(~, event)
        switch event.Key
            case 'downarrow'
                if currentImageIndex > 1
                    currentImageIndex = currentImageIndex - 1;
                    updateMainImage(currentImageIndex);
                    shiftThumbs(offset + thumbPfactor);
                end
            case 'uparrow'
                if currentImageIndex < numImages
                    currentImageIndex = currentImageIndex + 1;
                    updateMainImage(currentImageIndex);
                    shiftThumbs(offset - thumbPfactor);
                end
            case 'f'  % Enter drawing mode when 'F' is pressed
                disp('Entered drawing mode: Draw your ROI by left-clicking and dragging. Release to finalize.');
                startFreehandDrawing();
            case 'd'  % Enter deletion mode when 'D' is pressed
                disp('Entered deletion mode: Delete an ROI by clicking on it.');
                deleteROI();
            case 'q'
                visualMode = 'raw';
                updateMainImage(currentImageIndex);
            case 'w'
                visualMode = 'raw_roi';
                updateMainImage(currentImageIndex);
            case 'e'
                visualMode = 'localcorr';
                updateMainImage(currentImageIndex);
            case 'r'
                visualMode = 'localcorr_roi';
                updateMainImage(currentImageIndex);
            case 't'
                visualMode = 'roimap';
                updateMainImage(currentImageIndex);
        end
    end

end
