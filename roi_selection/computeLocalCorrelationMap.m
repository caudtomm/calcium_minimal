function local_corr_map = computeLocalCorrelationMap(M)
    % Input: 
    %   M - 3D matrix [x, y, time] where x and y are spatial dimensions and 
    %       time is the temporal dimension.
    % Output: 
    %   local_corr_map - 2D matrix [x, y] representing the local correlation 
    %       of each pixel with its neighbors over time.

    [rows, cols, timepoints] = size(M);
    local_corr_map = zeros(rows, cols);

    % fast path: if NaNs only occur as whole frames (bad periods), dropping
    % those frames is what corrcoef(...,'rows','complete') does per pixel.
    % Frames are processed in chunks to keep the extra memory small (this
    % runs on parfor workers).
    if isnumeric(M)
        nnanpx = reshape(sum(isnan(M),[1 2]), 1, []);
        valid = find(nnanpx == 0);
        if numel(valid) > 1 && all(nnanpx == 0 | nnanpx == rows*cols)
            chunk = 100; % frames
            nv = numel(valid);
            mu = mean(double(M),3,'omitnan');
            ss = zeros(rows, cols);
            for k = 1:chunk:nv
                D = double(M(:,:,valid(k:min(k+chunk-1,nv)))) - mu;
                ss = ss + sum(D.^2,3);
            end
            r = 2:rows-1; c = 2:cols-1;
            total = zeros(numel(r), numel(c));
            for k = 1:chunk:nv
                % unit-norm, zero-mean series: correlation = dot product.
                % Constant pixels give NaN, as with corrcoef
                Z = (double(M(:,:,valid(k:min(k+chunk-1,nv)))) - mu) ./ sqrt(ss);
                for di = -1:1
                    for dj = -1:1
                        if di == 0 && dj == 0; continue; end
                        total = total + sum(Z(r,c,:) .* Z(r+di,c+dj,:), 3);
                    end
                end
            end
            local_corr_map(r,c) = total / 8;
            return
        end
    end

    % general case (pixel-wise NaNs): pixel by pixel
    % Define neighborhood (3x3 window around each pixel)
    for i = 2:rows-1
        for j = 2:cols-1
            % Extract the time series for the current pixel and its neighbors
            center_pixel_ts = squeeze(M(i, j, :));
            neighbors_ts = reshape(M(i-1:i+1, j-1:j+1, :), [], timepoints);
            neighbors_ts(5,:) = []; % take out the same pixel 
            
            % Compute the correlation of the center pixel with all neighbors
            correlations = corrcoef([center_pixel_ts';neighbors_ts]','rows','complete');
            correlations = correlations(1,2:end); % corrcoef outputs a whole distance matrix
            
            % Take the mean correlation as the local correlation
            local_corr_map(i, j) = mean(correlations(:));
        end
    end
end
