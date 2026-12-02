function [movie, rig] = bpi_rigidRegister(movie, reference_img)
%BPI_RIGIDREGISTER  Rigid (translation-only) registration for bad period inference.
%   [movie, rig] = bpi_rigidRegister(movie)
%   [movie, rig] = bpi_rigidRegister(movie, reference_img)
%
%   Same scheme as Preprocessing.rigidregHisteq2Raw: shifts are estimated
%   on CLAHE-equalized frames (same CLAHE settings as
%   BasicMovieProcessor('clahe')) against the CLAHE-equalized reference,
%   with register_frames, and applied to the raw frames. This way frames
%   that are only rigidly displaced are not labeled bad by frameQC.
%
%   Differences from the pipeline step, on purpose:
%     - ALL frames are registered, including pre-existing bad periods
%       (their labels are still needed to find the optimal threshold).
%       Frames that contain non-finite pixels (e.g. NaN bad periods) are
%       left untouched (shift 0).
%     - pixels uncovered by a shift are NaN (not a fill value), so frameQC
%       treats them as missing.
%     - frame indices are unchanged: no frames are removed or added.
%
%   reference_img : [h x w] raw reference image. Default: time average of
%                   the frames without non-finite pixels.
%   rig           : struct with fields
%                   .shifts      [nfr x 2] [row, col] shifts (0 where not registered)
%                   .registered  [nfr x 1] logical, frames that were registered
%                   .reference_supplied, .method
%
% See also REGISTER_FRAMES, RUNBADPERIODINFERENCE, FRAMEQC.
arguments
    movie Movie
    reference_img double = []
end

stk = movie.stack;
[h, w, nfr] = size(stk);
Y = double(stk(:, :, 1:nfr));   % works for numeric stacks and StackH5 proxies
clear stk

registered = reshape(all(isfinite(Y), [1 2]), [], 1);
vi = find(registered);

rig = struct();
rig.shifts = zeros(nfr, 2);
rig.registered = registered;
rig.reference_supplied = ~isempty(reference_img);
rig.method = 'register_frames on CLAHE frames, applied to raw (integer px, NaN padding)';

if isempty(vi)
    warning('bpi_rigidRegister:noFrames', 'No frames without missing pixels: movie not registered.');
    return
end

if isempty(reference_img)
    reference_img = mean(Y(:, :, vi), 3);
elseif ~isequal(size(reference_img), [h w])
    error('bpi_rigidRegister:refSize', 'reference_img is %s, but movie frames are %dx%d.', ...
        mat2str(size(reference_img)), h, w);
end
R = double(reference_img);
R(~isfinite(R)) = mean(R(isfinite(R)));

% shifts from CLAHE-equalized frames
H = zeros(h, w, numel(vi));
for k = 1:numel(vi)
    H(:, :, k) = claheFrame(Y(:, :, vi(k)));
end
[sx, sy] = register_frames(H, claheFrame(R));
clear H
rig.shifts(vi, :) = [sx(:), sy(:)];

% apply to the raw frames
for k = vi'
    Y(:, :, k) = shiftFrameNaN(Y(:, :, k), rig.shifts(k, 1), rig.shifts(k, 2));
end
movie.stack = Y;
end


%% ===================================================== local functions
function out = claheFrame(fr)
% same settings as BasicMovieProcessor('clahe')
out = adapthisteq(mat2gray(fr), 'clipLimit', 0.01, 'Distribution', 'uniform');
end

function out = shiftFrameNaN(fr, sx, sy)
% integer shift with the convention of shift_data: out(x) = fr(x + s);
% uncovered pixels are NaN
sx = round(sx); sy = round(sy);
[h, w] = size(fr);
out = nan(h, w);
r = max(1, 1 - sx):min(h, h - sx);
c = max(1, 1 - sy):min(w, w - sy);
out(r, c) = fr(r + sx, c + sy);
end
