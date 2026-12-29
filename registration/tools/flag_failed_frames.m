function fails = flag_failed_frames(zsc_corr, th)
% Putatively failed frames of ONE movie, from its z-scored frame-by-frame
% correlation.
%   zsc_corr : [nfr-1, 1], zsc_corr(i) compares frames i and i+1 (NaN: ignored)
%   th       : z-score threshold (e.g. -5)
%   fails    : [nfr, 1] logical

fails = [false; zsc_corr(:) < th]; % add one line at the start for frame 1

% eliminate the last index of each putatively failed period: a good frame
% would still have low correlation with a bad frame
[periods, len] = convertPeriods(fails);
idx = diff(periods,[],2)>0; % everything should be positive in principle, but better have some robustness
periods(idx,2) = periods(idx,2)-1;
fails = convertPeriods(periods, true, len);

end
