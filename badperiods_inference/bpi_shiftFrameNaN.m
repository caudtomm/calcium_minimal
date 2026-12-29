function out = bpi_shiftFrameNaN(fr, sx, sy)
%BPI_SHIFTFRAMENAN  Integer shift of one frame, uncovered pixels are NaN.
%   out = bpi_shiftFrameNaN(fr, sx, sy)
%   Convention of shift_data: out(x) = fr(x + s), with sx along rows and sy
%   along columns (rigidreg.shifts, see BPI_RIGIDREGISTER).
sx = round(sx); sy = round(sy);
[h, w] = size(fr);
out = nan(h, w);
r = max(1, 1 - sx):min(h, h - sx);
c = max(1, 1 - sy):min(w, w - sy);
out(r, c) = fr(r + sx, c + sy);
end
