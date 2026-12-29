function outcell = prepareImagesForDisplay(images)
% Contrast-enhanced, 8-bit version of a set of images, for imageSequenceGUI.
%
% images  : cell array of 2D images, or [y,x,n] numeric array (in which
%           case -1 marks missing pixels)
% outcell : cell array of uint8 images, to be shown with display range
%           [0 255] (same rendering as the double image in [0 1] with a
%           256-colour map, but 8x less data to send to the graphics)

    if isnumeric(images)
        images(images==-1) = nan;
        images = reshape(num2cell(images,[1 2]),1,[]);
    end

    outcell = cell(size(images));
    for i_im = 1:numel(images)
        % equalize histogram
        thisim = adapthisteq(mat2gray(images{i_im}));

        % normalize
        normfactor = quantile(thisim(:),.99);
        minval = min(thisim,[],'all','omitnan');
        thisim = (thisim - minval) ./ normfactor;

        outcell{i_im} = uint8(floor(thisim*256)); % saturates; nan -> 0
    end
end
