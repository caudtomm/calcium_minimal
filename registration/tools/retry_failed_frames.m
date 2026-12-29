function [warp, win_used, fails] = retry_failed_frames( ...
    raw, reg, warp, fails, win_used, win_sizes, th, frame_ids, get_source, register_fn)
% Re-register the failed frames of a movie on temporally averaged data, with
% one pass per window size. A new warp replaces the current one only for
% those frames whose alignment it improves. The averaging only serves to
% estimate the warps: they are always applied to the single raw frames.
%
% All stacks and per-frame variables exclude bad periods (n frames).
%   raw         : [h, w, n] unregistered movie
%   reg         : [h, w, n] movie as currently registered
%   warp        : [h, w, 2, n] current warps
%   fails       : [n, 1] logical, frames to retry in the first pass
%   win_used    : [n, 1] window size each current warp was computed with
%   win_sizes   : window sizes to try, in this order (odd), e.g. [3 5]
%   th          : z-score threshold to flag failed frames (see flag_failed_frames)
%   frame_ids   : [n, 1] original frame numbers (increasing). Frames are
%                 never averaged or compared across a removed bad period
%   get_source  : @(idx) -> [h, w, numel(idx)] frames to compute warps from
%   register_fn : @(stack) -> [h, w, 2, size(stack,3)] warps
%
% Outputs are updated; 'fails' flags what is still failed after the last pass.

BUFFER = 20;   % px, ignore the borders (as in RegistrationViewer.QC)
N_LEAD = 22;   % the flow registration initializes on the first 22 frames
MIN_VALID = .5; % min fraction of pixels that a new warp must leave in view

[h, w, n] = size(raw);
rows = BUFFER+1:h-BUFFER;
cols = BUFFER+1:w-BUFFER;
ref_raw = mean(raw, 3, 'omitnan'); % only fills out-of-view pixels
reg = reg(rows, cols, :);
frame_ids = frame_ids(:);

for win = win_sizes(:)'
    cand = find(fails);
    if isempty(cand); break; end
    fprintf('Retrying %d frame(s) with window size %d\n', numel(cand), win)

    % well-registered frames first, evenly spread over the movie, so that
    % initialization and intensity normalization are similar to those of a
    % full movie
    good = find(~fails);
    lead = good(unique(round(linspace(1, numel(good), min(N_LEAD, numel(good))))));
    sel = [lead(:); cand(:)];
    snip = zeros(h, w, numel(sel));
    for i = 1:numel(sel)
        members = find(abs(frame_ids - frame_ids(sel(i))) <= floor(win/2));
        % leave out neighbours on the other side of a bad period
        members = members(frame_ids(members) - frame_ids(sel(i)) == members - sel(i));
        snip(:,:,i) = mean(get_source(members), 3);
    end
    newwarp = register_fn(snip);
    newwarp = newwarp(:,:,:,numel(lead)+1:end);

    % keep each new warp only if it aligns the frame better to the average
    % of the well-registered frames
    template = mean(reg(:,:,good), 3, 'omitnan');
    nimproved = 0;
    for i = 1:numel(cand)
        f = cand(i);
        [~, valid_old] = applywarp(raw(:,:,f), ref_raw, warp(:,:,:,f), rows, cols);
        [im_new, valid_new] = applywarp(raw(:,:,f), ref_raw, newwarp(:,:,:,i), rows, cols);
        if mean(valid_new(:)) < MIN_VALID; continue; end
        im_old = reg(:,:,f);
        px = valid_new & valid_old & isfinite(im_old) & isfinite(im_new) & isfinite(template);
        if any(px(:))
            score_old = corr(im_old(px), template(px));
        else
            score_old = NaN; % the current warp moves the frame out of view
        end
        if isnan(score_old)
            better = true;
        else
            better = corr(im_new(px), template(px)) > score_old;
        end
        if better
            warp(:,:,:,f) = newwarp(:,:,:,i);
            reg(:,:,f) = im_new;
            win_used(f) = win;
            nimproved = nimproved + 1;
        end
    end

    % what is still failed (or stands out now)?
    c = avg_frame_correlation(reg);
    c(diff(frame_ids) > 1) = NaN; % across a bad period
    fails = flag_failed_frames(nanzscore(c), th);
    fprintf('  improved: %d, still failed: %d\n', nimproved, sum(fails))
end

end

function [im, valid] = applywarp(im, ref, w, rows, cols)
    [im, valid] = compensate_sequence_uv(im, ref, w);
    im = im(rows, cols);
    valid = valid(rows, cols) > 0;
end
