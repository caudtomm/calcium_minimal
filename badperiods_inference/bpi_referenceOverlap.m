function ov = bpi_referenceOverlap(shifts, h, w)
%BPI_REFERENCEOVERLAP  Fraction of the reference in view after rigid registration.
%   ov = bpi_referenceOverlap(shifts, h, w)
%
%   shifts : [nfr x 2] [row, col] shifts (rigidreg.shifts, see BPI_RIGIDREGISTER)
%   h, w   : frame size in pixels
%   ov     : [nfr x 1] fraction (0-1) of the reference pixels that are covered
%            by the shifted frame, i.e. not NaN after BPI_SHIFTFRAMENAN
shifts = abs(round(shifts));
ov = max(h - shifts(:, 1), 0) .* max(w - shifts(:, 2), 0) / (h * w);
end
