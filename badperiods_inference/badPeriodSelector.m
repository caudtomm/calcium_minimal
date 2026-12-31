function [isbadframe, selection] = badPeriodSelector(input, opts)
%BADPERIODSELECTOR  GUI to pick a bad-frame threshold, and review and edit the result.
%
%   isbadframe = badPeriodSelector(input)
%   [isbadframe, selection] = badPeriodSelector(input, Name, Value, ...)
%
%   input : a frameQC output file, a folder containing frameQC files
%           ('*<flag>.mat'), or a cell/string array of frameQC files.
%           Multiple trials are concatenated (ordered by trial number when
%           available).
%
%   The window shows similarities as positive dissimilarities (higher = less
%   similar): 1 - similarity, or -similarity for neg_euclidean (the RMS
%   difference). This includes the threshold controls, but is display only:
%   the threshold option and all outputs are similarities.
%   For the selected metric:
%     top    - the frame x frame dissimilarity matrix (block-diagonal over
%              trials, vik colormap centred on the threshold)
%     middle - consecutive-frame dissimilarity (diagonal +1, blue),
%              dissimilarity to the reference image (orange) and the
%              threshold (red; frames above it are bad);
%              'log y' switches to a logarithmic y-axis (values <= 0 are not
%              drawn); 'subtract bg' subtracts from each trace its own
%              baseline, a low quantile (default 0.01) in a sliding window
%              (default 500 frames) within each trial. The threshold line
%              then follows the reference trace's baseline, so that the same
%              frames are above it. Display only: labels do not change.
%              Both also apply to the colours of the matrix: log colour scale,
%              and/or the baseline of the consecutive-frame trace (mean of
%              the two frames' values) subtracted; the colours are then
%              centred on the median of the shifted threshold line
%     bottom - bad-frame labels: pre-existing (black, if any), automatic
%              (grey, from the rule below) and final (red, automatic + manual
%              edits; blue dots where an edit changed the automatic label)
%     right  - the selected frame, as judged by frameQC (rigidly registered),
%              and the reference image. The grey scale is fixed within a
%              trial, so that brightness changes stay visible. 'Play' plays
%              the movie from the shown frame to the end of the trial, at
%              1x, 2x (default) or 4x the recording speed. Frames are
%              skipped if they cannot be read fast enough.
%   Trial extents are drawn as transparent boxes. The plots on the left
%   share the x-axis: drag the upper two to pan, scroll to zoom, double-click
%   them (or 'Reset view') to show everything.
%
%   Reviewing and editing:
%     click in the upper two plots : show that frame
%     j / k                        : previous / next frame
%     scroll on the frame image    : up = previous, down = next frame
%     p / n                        : zoom to the previous / next bad period
%     drag in the label plot       : left = bad, right (or ctrl) = good,
%                                    shift = back to automatic
%     b / g / a                    : shown frame bad / good / automatic
%     u                            : undo the last edit
%   Edits take precedence over the threshold and are kept when the threshold
%   or the metric changes. 'Use pre-existing' sets all labels to the
%   pre-existing ones, e.g. to continue from a previously saved CSV.
%
%   Automatic labeling rule: a frame is bad if its similarity to the reference image is
%   below the threshold, or undefined (frame without data):
%       isbadframe = ~(ref_similarity >= threshold)
%   or if less than min_accepted_overlap of the reference is in view after the
%   rigid registration (whatever the similarity). Then, within each trial:
%     1. bad periods separated by fewer than inner_tolerance good frames are
%        bridged into one;
%     2. each period is extended by refractory_period frames at its end.
%   Manual edits are applied last, and are neither bridged nor extended.
%   The threshold and all three parameters can be changed in the window; the
%   labels are updated immediately.
%   The threshold starts at the 5% lowest reference similarity. When
%   pre-existing bad periods exist, the threshold that best reproduces them
%   (max. IoU, see bpi_optimalThreshold) is shown and can be applied.
%
%   'Save and Close' writes the selection (variable 'badperiod_selection')
%   to the output file and returns. Closing the window otherwise returns
%   empty outputs and writes nothing.
%
% NAME-VALUE OPTIONS
%   outfile     : output .mat file. Default: <folder>/badPeriodSelection.mat
%                 for folder or list input, <name>_badPeriodSelection.mat
%                 next to a single input file. Existing files are overwritten.
%   flag        : frameQC filename suffix (default '_frameQC').
%   max_display : max. heatmap size in bins; larger concatenations are
%                 block-averaged for display only (default 2500).
%   metric      : initially selected metric (default: first available).
%   threshold   : initial threshold, as a similarity (default: 5% lowest
%                 reference similarity).
%   inner_tolerance      : initial value; bridge gaps of fewer than this many good frames
%                 between bad periods (default 10; 0 = no bridging).
%   refractory_period    : initial value; frames added at the end of each bad period, after
%                 bridging (default 2; 0 = none).
%   min_accepted_overlap : initial minimum fraction (0-1) of the reference in
%                 view (default 0.8; 0 = off). Frames below frameQC's
%                 min_valid_frac (default 0.5) are always bad.
%
% OUTPUTS
%   isbadframe : [N x 1] logical, final bad frames (after edits) of all concatenated
%                trials ([] if closed without saving).
%   selection  : the saved struct ([] if closed without saving):
%     .metric, .threshold, .rule
%     .inner_tolerance, .refractory_period, .min_accepted_overlap
%     .optimal_threshold, .optimal_iou, .optimal_accuracy (NaN if no
%      pre-existing bad periods)
%     .iou_at_threshold, .accuracy_at_threshold
%      (.iou_at_threshold etc. refer to the automatic labels)
%     .isbadframe, .isbadframe_auto, .isbadframe_preexisting (concatenated)
%     .manual_edit : [N x 1] int8, 1 = set to bad, -1 = set to good, 0 = automatic
%     .trial_offsets, .n_frames, .frameQC_files, .created
%     .trials(k): per input trial
%         .source_file, .frameQC_file, .trial_num, .nfr
%         .consecutive_similarity, .ref_similarity      (selected metric)
%         .consecutive_similarity_all, .ref_similarity_all  (all metrics)
%         .badperiods_preexisting, .isbadframe_preexisting
%         .badperiods_inferred ([trial start end], Movie.badperiods format),
%         .isbadframe_inferred   (both final, i.e. including manual edits)
%         .isbadframe_auto, .manual_edit, .reference_overlap, .frameQC_params
%
% See also FRAMEQC, RUNBADPERIODINFERENCE, BPI_OPTIMALTHRESHOLD.
arguments
    input
    opts.outfile char = ''
    opts.flag char = '_frameQC'
    opts.max_display (1,1) double {mustBeInteger, mustBePositive} = 2500
    opts.metric char = ''
    opts.threshold double = []
    opts.inner_tolerance (1,1) double {mustBeInteger, mustBeNonnegative} = 10
    opts.refractory_period (1,1) double {mustBeInteger, mustBeNonnegative} = 2
    opts.min_accepted_overlap (1,1) double {mustBeInRange(opts.min_accepted_overlap, 0, 1)} = 0.8
end

files = bpi_listQCFiles(input, opts.flag);
D = bpi_loadQC(files);

outfile = opts.outfile;
if isempty(outfile)
    if (ischar(input) || (isstring(input) && isscalar(input))) && isfolder(input)
        outfile = fullfile(char(input), 'badPeriodSelection.mat');
    elseif numel(D.files) == 1
        [p, n] = fileparts(D.files{1});
        if endsWith(n, opts.flag)
            n = n(1:end-numel(opts.flag));
        end
        outfile = fullfile(p, [n '_badPeriodSelection.mat']);
    else
        outfile = fullfile(fileparts(D.files{1}), 'badPeriodSelection.mat');
    end
end

[isbadframe, selection] = runGUI(D, opts, outfile);
end


%% ============================================================== GUI
function [isbadframe, selection] = runGUI(D, opts, outfile)
isbadframe = [];
selection = [];
saved = false;

N = D.N;
K = numel(D.files);
metrics = D.metrics;
x = (1:N)';
fbin = max(1, ceil(N / opts.max_display));   % heatmap display bin (frames)
cache = struct();                             % metric -> display matrix
drag = struct('mode', '', 'val', int8(0), 'f0', 1, 'moved', false, 'x0', 0, 'xl0', [0.5 N+0.5], 'wpix', 1);
cur = struct('metric', '', 'name', '', 'heatLim', [0 1], 's', [], 'c', [], 'th', NaN, ...
    'opt', NaN, 'optIoU', NaN, 'optAcc', NaN, ...
    'auto', false(N, 1), 'final', false(N, 1), ...
    'manual', zeros(N, 1, 'int8'), 'frame', 0, ...
    'off', 1, 'eff', [], 'logy', false, 'subBg', false, ...
    'bgQ', 0.01, 'bgWin', 500, 'bgC', [], 'bgS', [], 'minOv', opts.min_accepted_overlap, ...
    'innerTol', opts.inner_tolerance, 'refrPeriod', opts.refractory_period);
undo = {};                                    % previous states of cur.manual
reader = struct('trial', 0, 'tif', [], 'stack', [], 'shifts', [], 'clim', [0 1], 'fs', 16);
speeds = [1 2 4];                             % playback speeds (x recording speed)
play = struct('speed', 2, 'f0', 1, 't0', tic, 'last', 0);   % anchor: frame f0 at time t0

mi = 1;
if ~isempty(opts.metric)
    mi = find(strcmp(metrics, opts.metric), 1);
    if isempty(mi)
        warning('badPeriodSelector:metric', 'Metric ''%s'' not available; using ''%s''.', ...
            opts.metric, metrics{1});
        mi = 1;
    end
end

% trial extents (frame edges)
tS = D.offset + 0.5;
tE = D.offset + D.nfr + 0.5;

% ------------------------------------------------------------ figure
fig = figure('Name', sprintf('Bad period selector - %d trial(s), %d frames', K, N), ...
    'NumberTitle', 'off', 'Color', 'w', 'MenuBar', 'none', 'ToolBar', 'none', ...
    'Units', 'normalized', 'OuterPosition', [0.03 0.05 0.94 0.9]);
fig.Units = 'pixels';
bg = fig.Color;

% ---------------------------------------------------------- controls
uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.005 0.96 0.045 0.027], ...
    'String', 'metric:', 'HorizontalAlignment', 'right', 'BackgroundColor', bg);
hMetric = uicontrol(fig, 'Style', 'popupmenu', 'Units', 'normalized', ...
    'Position', [0.055 0.962 0.10 0.03], 'String', metrics, 'Value', mi, ...
    'Callback', @onMetric);
uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.16 0.96 0.05 0.027], ...
    'String', 'threshold:', 'HorizontalAlignment', 'right', 'BackgroundColor', bg, ...
    'TooltipString', 'Frames with a higher dissimilarity to the reference are bad (saved as a similarity)');
hSlider = uicontrol(fig, 'Style', 'slider', 'Units', 'normalized', ...
    'Position', [0.215 0.964 0.19 0.025], 'Min', 0, 'Max', 1, 'Value', 0.5, ...
    'SliderStep', [0.002 0.02], 'Callback', @onSlider);
addlistener(hSlider, 'ContinuousValueChange', @onSlider);
hEdit = uicontrol(fig, 'Style', 'edit', 'Units', 'normalized', ...
    'Position', [0.41 0.962 0.065 0.03], 'Callback', @onEdit);
uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.003 0.926 0.057 0.027], ...
    'String', 'bridge gaps <', 'HorizontalAlignment', 'right', 'BackgroundColor', bg);
uicontrol(fig, 'Style', 'edit', 'Units', 'normalized', 'Position', [0.062 0.928 0.025 0.03], ...
    'String', sprintf('%d', cur.innerTol), 'Callback', @(src, ~) onFramesEdit(src, 'innerTol'), ...
    'TooltipString', 'inner_tolerance: bad periods separated by fewer than this many good frames are merged (0 = off)');
uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.089 0.926 0.034 0.027], ...
    'String', 'tail +', 'HorizontalAlignment', 'right', 'BackgroundColor', bg);
uicontrol(fig, 'Style', 'edit', 'Units', 'normalized', 'Position', [0.125 0.928 0.025 0.03], ...
    'String', sprintf('%d', cur.refrPeriod), 'Callback', @(src, ~) onFramesEdit(src, 'refrPeriod'), ...
    'TooltipString', 'refractory_period: frames added at the end of each bad period, after merging (0 = off)');
uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.152 0.926 0.058 0.027], ...
    'String', 'min. overlap:', 'HorizontalAlignment', 'right', 'BackgroundColor', bg, ...
    'TooltipString', 'Frames with less than this fraction of the reference in view (after rigid registration) are bad');
hOvSlider = uicontrol(fig, 'Style', 'slider', 'Units', 'normalized', ...
    'Position', [0.215 0.930 0.19 0.025], 'Min', 0, 'Max', 1, 'Value', cur.minOv, ...
    'SliderStep', [0.01 0.05], 'Callback', @onOvSlider);
addlistener(hOvSlider, 'ContinuousValueChange', @onOvSlider);
hOvEdit = uicontrol(fig, 'Style', 'edit', 'Units', 'normalized', ...
    'Position', [0.41 0.928 0.065 0.03], 'String', sprintf('%.4g', cur.minOv), 'Callback', @onOvEdit);
hOpt = uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.48 0.957 0.30 0.028], ...
    'String', '', 'HorizontalAlignment', 'left', 'BackgroundColor', bg);
hCur = uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.48 0.928 0.30 0.028], ...
    'String', '', 'HorizontalAlignment', 'left', 'BackgroundColor', bg);
hApply = uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', ...
    'Position', [0.785 0.944 0.065 0.035], 'String', 'Apply optimal', 'Callback', @onApply);
uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', ...
    'Position', [0.855 0.944 0.05 0.035], 'String', 'Reset view', 'Callback', @(~, ~) resetView());
uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', ...
    'Position', [0.91 0.944 0.085 0.035], 'String', 'Save and Close', 'FontWeight', 'bold', ...
    'Callback', @onSave);

% -------------------------------------------------------------- axes
posH = [0.06 0.53 0.60 0.37];
posL = [0.06 0.31 0.60 0.20];
posB = [0.06 0.10 0.60 0.18];
posF = [0.735 0.53 0.255 0.36];
posR = [0.735 0.13 0.255 0.33];

% heatmap
axH = axes(fig, 'Units', 'normalized', 'Position', posH);
hold(axH, 'on');
hImg = image(axH, 'XData', [1 N], 'YData', [1 N], 'CData', 0, 'CDataMapping', 'scaled', ...
    'HitTest', 'off', 'PickableParts', 'none');
axH.YDir = 'reverse';
axH.Color = [0.75 0.75 0.75];      % shown where similarity is undefined (between trials)
axH.Box = 'on';
axH.Layer = 'top';
axH.XTickLabel = {};
colormap(axH, flipud(bpi_vik()));   % flipped: dissimilarities are shown
ylabel(axH, 'frame');
Vh = zeros(4*K, 2);
for k = 1:K
    Vh(4*k-3:4*k, :) = [tS(k) tS(k); tE(k) tS(k); tE(k) tE(k); tS(k) tE(k)];
end
patch(axH, 'Faces', reshape(1:4*K, 4, K)', 'Vertices', Vh, 'FaceColor', [0 0 0], ...
    'FaceAlpha', 0.04, 'EdgeColor', [0 0 0], 'LineWidth', 0.75, ...
    'HitTest', 'off', 'PickableParts', 'none');
cb = colorbar(axH);
cb.Position = [0.67 posH(2) 0.012 posH(4)];
axH.Position = posH;
cb.Label.Interpreter = 'none';

% similarity traces
axL = axes(fig, 'Units', 'normalized', 'Position', posL);
hold(axL, 'on');
axL.Box = 'on';
stripsL = makeStrips(axL, 0, 1);
hCons = plot(axL, x, nan(N, 1), 'Color', [0 0.35 0.9], 'LineWidth', 1, ...
    'HitTest', 'off', 'PickableParts', 'none');
hRef = plot(axL, x, nan(N, 1), 'Color', [0.85 0.33 0.10], 'LineWidth', 1, ...
    'HitTest', 'off', 'PickableParts', 'none');
hTh = plot(axL, x, nan(N, 1), '--', 'Color', [0.8 0 0], 'LineWidth', 1.25, ...
    'HitTest', 'off', 'PickableParts', 'none');
legend(axL, [hCons hRef hTh], {'consecutive frames (diag+1)', 'vs. reference image', 'threshold'}, ...
    'Location', 'northeast', 'Interpreter', 'none', 'AutoUpdate', 'off');
axL.XTickLabel = {};
ylabel(axL, 'dissimilarity');

uicontrol(fig, 'Style', 'checkbox', 'Units', 'normalized', 'Position', [0.005 0.283 0.045 0.023], ...
    'String', 'log y', 'Value', 0, 'BackgroundColor', bg, 'Callback', @onLogY, ...
    'TooltipString', 'Logarithmic y-axis. Values <= 0 are not drawn');
uicontrol(fig, 'Style', 'checkbox', 'Units', 'normalized', 'Position', [0.052 0.283 0.065 0.023], ...
    'String', 'subtract bg', 'Value', 0, 'BackgroundColor', bg, 'Callback', @onSubBg, ...
    'TooltipString', 'Subtract from each trace its sliding low quantile (display only: labels and threshold do not change)');
uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.12 0.281 0.04 0.023], ...
    'String', 'quantile:', 'HorizontalAlignment', 'right', 'BackgroundColor', bg);
uicontrol(fig, 'Style', 'edit', 'Units', 'normalized', 'Position', [0.162 0.282 0.03 0.026], ...
    'String', sprintf('%.4g', cur.bgQ), 'Callback', @onBgQuantile, ...
    'TooltipString', 'Quantile (0-1) used as the baseline, e.g. 0.01 = 1st percentile');
uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.194 0.281 0.075 0.023], ...
    'String', 'window (frames):', 'HorizontalAlignment', 'right', 'BackgroundColor', bg);
uicontrol(fig, 'Style', 'edit', 'Units', 'normalized', 'Position', [0.271 0.282 0.03 0.026], ...
    'String', sprintf('%d', cur.bgWin), 'Callback', @onBgWindow, ...
    'TooltipString', 'Length of the sliding window; should be longer than the bad periods');

% boolean labels
axB = axes(fig, 'Units', 'normalized', 'Position', posB);
hold(axB, 'on');
axB.Box = 'on';
if D.hasPre
    yB = [-0.2 3.3];
else
    yB = [-0.2 2.2];
end
makeStrips(axB, yB(1), yB(2));
xs = [x - 0.5; N + 0.5];
preY = 2.2 + 0.9 * double(D.pre);
hPre = stairs(axB, xs, [preY; preY(end)], 'Color', [0 0 0], 'LineWidth', 1);
hAuto = stairs(axB, xs, 1.1 * ones(N+1, 1), 'Color', [0.45 0.45 0.45], 'LineWidth', 1);
hFinal = stairs(axB, xs, zeros(N+1, 1), 'Color', [0.8 0 0], 'LineWidth', 1);
hMan = plot(axB, x, nan(N, 1), '.', 'Color', [0 0.35 0.9], 'MarkerSize', 8);
hSel = patch(axB, 'XData', nan(4, 1), 'YData', yB([1 1 2 2])', 'FaceColor', [0 0.35 0.9], ...
    'FaceAlpha', 0.25, 'EdgeColor', 'none');       % range being edited
set([hPre hAuto hFinal hMan hSel], 'HitTest', 'off', 'PickableParts', 'none');
axB.YLim = yB;
if D.hasPre
    axB.YTick = [0.45 1.55 2.65];
    axB.YTickLabel = {'final (edit)', 'automatic', 'pre-existing'};
else
    hPre.Visible = 'off';
    axB.YTick = [0.45 1.55];
    axB.YTickLabel = {'final (edit)', 'automatic'};
end
xlabel(axB, 'frame (concatenated trials)');

% marker of the shown frame
hMark = [xline(axH, 1), xline(axL, 1), xline(axB, 1)];
set(hMark, 'Color', [0 0.6 0.3], 'LineWidth', 1, 'Visible', 'off', ...
    'HitTest', 'off', 'PickableParts', 'none');

% frame viewer
[axF, hF] = makeImageAxes(fig, posF);
title(axF, 'click a plot to show a frame', 'FontSize', 9, 'Interpreter', 'none');
[axR, hR] = makeImageAxes(fig, posR);
title(axR, 'reference image', 'FontSize', 9, 'Interpreter', 'none');

% playback controls, below the frame image
hPlay = uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', ...
    'Position', [0.735 0.494 0.075 0.03], 'String', 'Play', 'Callback', @onPlay, ...
    'TooltipString', 'Play the movie from the shown frame to the end of the trial');
hSpeed = gobjects(1, numel(speeds));
for k = 1:numel(speeds)
    hSpeed(k) = uicontrol(fig, 'Style', 'togglebutton', 'Units', 'normalized', ...
        'Position', [0.82 + 0.035*(k-1), 0.494, 0.033, 0.03], 'String', sprintf('%dx', speeds(k)), ...
        'Value', speeds(k) == play.speed, 'Callback', @(~, ~) setSpeed(k), ...
        'TooltipString', 'Playback speed, relative to the recording');
end

% edit controls
uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', ...
    'Position', [0.735 0.075 0.075 0.035], 'String', 'Undo edit', 'Callback', @(~, ~) undoEdit());
uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', ...
    'Position', [0.815 0.075 0.075 0.035], 'String', 'Clear edits', ...
    'Callback', @(~, ~) setManual(zeros(N, 1, 'int8')));
hUsePre = uicontrol(fig, 'Style', 'pushbutton', 'Units', 'normalized', ...
    'Position', [0.895 0.075 0.095 0.035], 'String', 'Use pre-existing', ...
    'TooltipString', 'Set all labels to the pre-existing ones (the threshold then has no effect until ''Clear edits'')', ...
    'Callback', @(~, ~) setManual(int8(2 * double(D.pre) - 1)));
if ~D.hasPre; hUsePre.Enable = 'off'; end
hEdits = uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.735 0.042 0.255 0.025], ...
    'String', '', 'HorizontalAlignment', 'left', 'BackgroundColor', bg);
uicontrol(fig, 'Style', 'text', 'Units', 'normalized', 'Position', [0.01 0.005 0.98 0.027], ...
    'HorizontalAlignment', 'left', 'BackgroundColor', bg, 'String', ...
    ['Label plot: left-drag = bad, right-drag = good, shift-drag = automatic   |   ' ...
     'Upper plots: click = show frame, drag = pan, scroll = zoom   |   ' ...
     'Frame image: scroll = previous/next frame   |   ' ...
     'Keys: j/k previous/next frame, p/n previous/next bad period, b/g/a = bad/good/automatic, u = undo']);

allAx = [axH axL axB];
for ax = [allAx axF axR]
    try disableDefaultInteractivity(ax); catch, end
    try ax.Toolbar.Visible = 'off'; catch, end
end

fig.WindowScrollWheelFcn = @onScroll;
fig.WindowButtonDownFcn = @onDown;
fig.WindowButtonMotionFcn = @onMove;
fig.WindowButtonUpFcn = @onUp;
fig.WindowKeyPressFcn = @onKey;
fig.CloseRequestFcn = @onClose;

% ------------------------------------------------------------- start
setMetric(mi, opts.threshold);
resetView();
tmr = timer('ExecutionMode', 'fixedSpacing', 'Period', 0.02, 'BusyMode', 'drop', ...
    'TimerFcn', @onTick);
uiwait(fig);
stop(tmr);
delete(tmr);
reader = [];     % closes the open .tif, if any

if ~saved
    warning('badPeriodSelector:notSaved', 'Window closed without saving: nothing was written.');
end


    %% ------------------------------------------------- nested functions
    function y = shown(s)
        % similarity -> displayed dissimilarity (>= 0), and back
        y = cur.off - s;
    end

    function setMetric(i, th0)
        m = metrics{i};
        cur.metric = m;
        if strcmp(m, 'neg_euclidean')
            cur.off = 0; name = 'euclidean (RMS difference)';
        else
            cur.off = 1; name = ['1 - ' m];
        end
        cur.s = D.ref.(m);
        cur.c = D.consec.(m);
        cur.bgC = []; cur.bgS = [];      % baselines: computed when needed

        if ~isfield(cache, m)
            fig.Pointer = 'watch';
            drawnow;
            Dm = bpi_blockDisplayMatrix(D.files, m, D.nfr, D.offset, N, fbin);
            cache.(m) = Dm;
            fig.Pointer = 'arrow';
        end
        cur.name = name;
        M = size(cache.(m), 1);
        xc = [(fbin + 1)/2, (M - 1)*fbin + (fbin + 1)/2];   % first/last bin centres
        set(hImg, 'XData', xc, 'YData', xc);
        updateHeatmap();
        if fbin > 1
            title(axH, sprintf('%s: frame x frame dissimilarity (display: %d-frame bins)', name, fbin), 'Interpreter', 'none');
        else
            title(axH, sprintf('%s: frame x frame dissimilarity', name), 'Interpreter', 'none');
        end

        sv = shown(cur.s(isfinite(cur.s)));
        if isempty(sv)
            smin = 0; smax = 1;
        else
            smin = min(sv); smax = max(sv);
            if smin == smax
                d = max(abs(smin), 1) * 1e-3;
                smin = smin - d; smax = smax + d;
            end
        end
        % keep Min < Max at every intermediate step
        if smin >= hSlider.Max
            set(hSlider, 'Max', smax, 'Min', smin, 'Value', (smin + smax)/2);
        else
            set(hSlider, 'Min', smin, 'Max', smax, 'Value', (smin + smax)/2);
        end

        updateRule();

        if nargin < 2 || isempty(th0) || ~isfinite(th0(1))
            th0 = lowQuantile(cur.s, 0.05);
        end
        setThreshold(th0(1));
    end

    function updateRule()
        % everything that depends on the metric, minimum overlap, bridging and
        % tail length, but not on the threshold
        cur.eff = bpi_stickySimilarity(cur.s, D.overlap < cur.minOv, D.nfr, ...
            cur.innerTol, cur.refrPeriod);
        if D.hasPre
            [cur.opt, cur.optIoU, cur.optAcc] = bpi_optimalThreshold(cur.eff, D.pre);
            hOpt.String = sprintf('optimal threshold: %.6g   (IoU %.1f%%, accuracy %.1f%%)', ...
                shown(cur.opt), 100*cur.optIoU, 100*cur.optAcc);
            if isfinite(cur.opt)
                hApply.Enable = 'on';
            else
                hApply.Enable = 'off';
            end
        else
            cur.opt = NaN; cur.optIoU = NaN; cur.optAcc = NaN;
            hOpt.String = 'optimal threshold: n/a (no pre-existing bad periods)';
            hApply.Enable = 'off';
        end
    end

    function setMinOverlap(v)
        cur.minOv = min(max(v, 0), 1);
        hOvSlider.Value = cur.minOv;
        hOvEdit.String = sprintf('%.4g', cur.minOv);
        updateRule();
        setThreshold(cur.th);
    end

    function onFramesEdit(src, field)
        % bridging / tail length: whole number of frames >= 0
        v = str2double(src.String);
        if isfinite(v) && v >= 0
            cur.(field) = round(v);
            updateRule();
            setThreshold(cur.th);
        end
        src.String = sprintf('%d', cur.(field));
    end

    function onOvSlider(src, ~)
        setMinOverlap(src.Value);
    end

    function onOvEdit(src, ~)
        v = str2double(src.String);
        if ~isfinite(v); v = cur.minOv; end
        setMinOverlap(v);
    end

    function setThreshold(t)
        % t: similarity
        if ~isfinite(t); return; end
        cur.th = t;
        hSlider.Value = min(max(shown(t), hSlider.Min), hSlider.Max);
        hEdit.String = sprintf('%.6g', shown(t));

        setHeatmapLimits();

        % threshold line and y-range
        drawSimilarity();

        cur.auto = ~(cur.eff >= t);
        refreshLabels();
    end

    function updateBaselines()
        % baselines of both traces, if not up to date
        if isempty(cur.bgS)
            cur.bgC = slidingBaseline(shown(cur.c));
            cur.bgS = slidingBaseline(shown(cur.s));
        end
    end

    function updateHeatmap()
        % matrix as displayed (all but the colour limits)
        S = shown(cache.(cur.metric));
        lab = cur.name;
        if cur.subBg
            % the consecutive-frame trace is the diagonal +1 of this matrix
            updateBaselines();
            b = accumarray(ceil(x / fbin), cur.bgC, [size(S, 1), 1], @(v) mean(v, 'omitnan'));
            b(isnan(b)) = 0;
            S = S - (b + b') / 2;
            lab = [lab ' - bg'];
        end
        v = S(isfinite(S));
        if cur.logy; v = v(v > 0); end
        if isempty(v); v = [0.1; 1]; end
        lo = double(min(v)); hi = double(max(v));
        if cur.logy
            lo = max(lo, hi * 1e-3);       % same range as the traces
            S = max(S, lo, 'includenan');  % e.g. the diagonal: lowest colour
        end
        cur.heatLim = [lo hi];
        set(hImg, 'CData', S, 'AlphaData', double(isfinite(S)));
        cb.Label.String = lab;
    end

    function setHeatmapLimits()
        % diverging colormap centred on the threshold (linear or log)
        t = shown(cur.th);
        if cur.subBg
            updateBaselines();
            t = median(t - cur.bgS, 'omitnan');
            if isnan(t); t = shown(cur.th); end
        end
        lo = cur.heatLim(1); hi = cur.heatLim(2);
        if cur.logy
            t = max(t, lo);
            r = max([hi / t, t / lo, 1.01]);
            axH.CLim = [t / r, t * r];     % before ColorScale: valid limits for a log scale
            axH.ColorScale = 'log';
        else
            r = max(hi - t, t - lo);
            if ~(r > 0); r = max(abs(t), 1) * 1e-6; end
            axH.ColorScale = 'linear';
            axH.CLim = [t - r, t + r];
        end
    end

    function redraw()
        updateHeatmap();
        setHeatmapLimits();
        drawSimilarity();
    end

    function drawSimilarity()
        % dissimilarity traces, threshold line and y-axis (linear or log)
        c = shown(cur.c);
        s = shown(cur.s);
        t = repmat(shown(cur.th), N, 1);
        if cur.subBg
            updateBaselines();
            c = c - cur.bgC;
            s = s - cur.bgS;
            t = t - cur.bgS;               % same frames above the line
            axL.YLabel.String = 'dissimilarity - bg';
        else
            axL.YLabel.String = 'dissimilarity';
        end
        if ~cur.logy
            v = [c; s; t];
            v = v(isfinite(v));
            if isempty(v); v = 0; end
            lo = min(v); hi = max(v);
            pad = 0.05 * (hi - lo);
            if ~(pad > 0); pad = max(abs(hi), 1) * 0.05; end
            yl = [lo - pad, hi + pad];
            hCons.YData = c;
            hRef.YData = s;
            hTh.YData = t;
            axL.YScale = 'linear';
            axL.YLim = yl;
        else
            % values <= 0 are not drawn; positive ones > 3 decades below the
            % maximum are drawn at the edge
            u = [c; s; t];
            u = u(u > 0 & isfinite(u));
            if isempty(u); u = 1; end
            hi = max(u);
            lo = max(min(u), hi * 1e-3);
            r = max((hi / lo) ^ 0.05, 1.01);
            yl = [lo / r, hi * r];
            hCons.YData = clipLog(c, lo);
            hRef.YData = clipLog(s, lo);
            hTh.YData = clipLog(t, lo);
            axL.YLim = yl;       % before YScale: valid limits for a log axis
            axL.YScale = 'log';
        end
        updateStrips(stripsL, yl(1), yl(2));
    end

    function onLogY(src, ~)
        cur.logy = logical(src.Value);
        redraw();
    end

    function b = slidingBaseline(y)
        % sliding quantile of y, separately for each trial
        b = nan(N, 1);
        for kt = 1:K
            idx = D.offset(kt) + (1:D.nfr(kt));
            b(idx) = slidingQuantile(y(idx), cur.bgQ, cur.bgWin);
        end
    end

    function onSubBg(src, ~)
        cur.subBg = logical(src.Value);
        redraw();
    end

    function onBgQuantile(src, ~)
        v = str2double(src.String);
        if v >= 0 && v <= 1
            cur.bgQ = v;
            cur.bgC = []; cur.bgS = [];
            redraw();
        end
        src.String = sprintf('%.4g', cur.bgQ);
    end

    function onBgWindow(src, ~)
        v = round(str2double(src.String));
        if isfinite(v) && v >= 1
            cur.bgWin = v;
            cur.bgC = []; cur.bgS = [];
            redraw();
        end
        src.String = sprintf('%d', cur.bgWin);
    end

    % --------------------------------------------------- manual edits
    function refreshLabels()
        cur.final = (cur.auto & cur.manual ~= -1) | cur.manual == 1;
        hAuto.YData = 1.1 + 0.9 * double([cur.auto; cur.auto(end)]);
        hFinal.YData = 0.9 * double([cur.final; cur.final(end)]);
        changed = cur.final ~= cur.auto;
        ym = nan(N, 1);
        ym(changed) = 1;
        hMan.YData = ym;

        nb = nnz(cur.final);
        str = sprintf('flagged: %d / %d frames (%.1f%%)', nb, N, 100*nb/N);
        if D.hasPre
            [iou, acc] = bpi_labelAgreement(cur.final, D.pre);
            str = sprintf('%s  |  vs. pre-existing: IoU %.1f%%, accuracy %.1f%%', str, 100*iou, 100*acc);
        end
        hCur.String = str;
        hEdits.String = sprintf('%d bad period(s)  |  manual: +%d / -%d frames  |  low overlap: %d frames', ...
            numel(periodStarts()), nnz(changed & cur.final), nnz(changed & ~cur.final), ...
            nnz(D.overlap < cur.minOv));
        updateFrameTitle();
    end

    function setManual(m)
        if isequal(m, cur.manual); return; end
        undo{end+1} = cur.manual;
        if numel(undo) > 200; undo(1) = []; end
        cur.manual = m;
        refreshLabels();
    end

    function editRange(f1, f2, val)
        m = cur.manual;
        m(min(f1, f2):max(f1, f2)) = val;
        setManual(m);
    end

    function undoEdit()
        if isempty(undo); return; end
        cur.manual = undo{end};
        undo(end) = [];
        refreshLabels();
    end

    function st = periodStarts()
        % first frames of the final bad periods (split at trial borders)
        isfirst = cur.final & ~[false; cur.final(1:end-1)];
        isfirst(D.offset + 1) = cur.final(D.offset + 1);
        st = find(isfirst);
    end

    function gotoPeriod(dir)
        st = periodStarts();
        if dir > 0
            f1 = st(find(st > cur.frame, 1, 'first'));
        else
            f1 = st(find(st < cur.frame, 1, 'last'));
        end
        if isempty(f1); return; end
        lastfr = D.offset(trialOf(f1)) + D.nfr(trialOf(f1));
        f2 = f1 - 1 + find([~cur.final(f1+1:lastfr); true], 1);
        ctx = max(50, f2 - f1 + 1);
        setX([f1 - ctx, f2 + ctx]);
        showFrame(f1);
    end

    % --------------------------------------------------- frame viewer
    function kt = trialOf(f)
        kt = find(D.offset < f, 1, 'last');
    end

    function showFrame(f)
        f = min(max(round(f), 1), N);
        cur.frame = f;
        set(hMark, 'Value', f, 'Visible', 'on');
        xl = axL.XLim;
        if f < xl(1) || f > xl(2)
            setX(f + [-0.5 0.5] * diff(xl));
        end
        updateFrameTitle();
        try
            kt = trialOf(f);
            if reader.trial ~= kt
                fig.Pointer = 'watch';
                drawnow;
                reader = openTrial(D.files{kt}, D.qc{kt});
                reader.trial = kt;
                % grey scale from the frame most similar to the reference
                [~, best] = max(cur.s(D.offset(kt) + (1:D.nfr(kt))));
                reader.clim = greyLimits(readFrame(reader, best));
                fig.Pointer = 'arrow';
                Rimg = double(D.qc{kt}.reference_img);
                showImage(axR, hR, Rimg, greyLimits(Rimg));
            end
            showImage(axF, hF, readFrame(reader, f - D.offset(kt)), reader.clim);
        catch ME
            fig.Pointer = 'arrow';
            reader.trial = 0;
            showImage(axF, hF, NaN, [0 1]);
            title(axF, {'frame could not be loaded:', ME.message}, 'Color', [0.8 0 0], 'Interpreter', 'none');
        end
    end

    function onPlay(~, ~)
        if strcmp(tmr.Running, 'on')
            stopPlay();
            return
        end
        f = max(cur.frame, 1);
        kt = trialOf(f);
        if f == D.offset(kt) + D.nfr(kt); f = f + 1; end   % at the end: next trial
        showFrame(f);
        if reader.trial == 0; return; end                  % movie not readable
        anchorPlay();
        hPlay.String = 'Pause';
        if strcmp(tmr.Running, 'off'); start(tmr); end
    end

    function stopPlay()
        stop(tmr);
        hPlay.String = 'Play';
    end

    function anchorPlay()
        play.f0 = cur.frame;
        play.last = cur.frame;
        play.t0 = tic;
    end

    function setSpeed(i)
        % exactly one speed is selected
        set(hSpeed, 'Value', 0);
        hSpeed(i).Value = 1;
        play.speed = speeds(i);
        anchorPlay();
    end

    function onTick(~, ~)
        if ~isgraphics(fig); stop(tmr); return; end
        if cur.frame ~= play.last; anchorPlay(); end       % user moved to another frame
        % frame due now (skips frames if reading or drawing is too slow)
        kt = trialOf(play.f0);
        fend = D.offset(kt) + D.nfr(kt);
        f = min(play.f0 + floor(toc(play.t0) * reader.fs * play.speed), fend);
        if f ~= cur.frame
            showFrame(f);
            play.last = cur.frame;
        end
        if f == fend || reader.trial == 0; stopPlay(); end
        drawnow;      % last: the window may be closed here
    end

    function updateFrameTitle()
        f = cur.frame;
        if f == 0; return; end
        kt = trialOf(f);
        if cur.final(f)
            lab = 'BAD'; col = [0.8 0 0];
        else
            lab = 'good'; col = [0 0.45 0.2];
        end
        if cur.manual(f) ~= 0; lab = [lab ' (manual)']; end
        title(axF, sprintf('trial %d, frame %d/%d: %s, dissimilarity %.4g, overlap %.0f%%', ...
            D.trial_num(kt), f - D.offset(kt), D.nfr(kt), lab, shown(cur.s(f)), ...
            100*D.overlap(f)), 'Color', col);
    end

    function onKey(~, evt)
        switch evt.Key
            case 'j'
                showFrame(cur.frame - 1);
            case 'k'
                showFrame(cur.frame + 1);
            case 'n'
                gotoPeriod(1);
            case 'p'
                gotoPeriod(-1);
            case {'b', 'g', 'a'}
                if cur.frame > 0
                    vals = struct('b', int8(1), 'g', int8(-1), 'a', int8(0));
                    editRange(cur.frame, cur.frame, vals.(evt.Key));
                end
            case 'u'
                undoEdit();
        end
    end

    function onClose(~, ~)
        if any(cur.manual ~= 0)
            answer = questdlg('Close without saving? Manual edits will be lost.', ...
                'Bad period selector', 'Discard and close', 'Cancel', 'Cancel');
            if ~strcmp(answer, 'Discard and close'); return; end
        end
        delete(fig);
    end

    function onMetric(src, ~)
        setMetric(src.Value);
        % release the keyboard focus, else the menu reacts to the shortcut keys
        src.Enable = 'off';
        drawnow;
        src.Enable = 'on';
    end

    function onSlider(src, ~)
        setThreshold(shown(src.Value));
    end

    function onEdit(src, ~)
        v = str2double(src.String);
        if isfinite(v)
            setThreshold(shown(v));
        else
            src.String = sprintf('%.6g', shown(cur.th));
        end
    end

    function onApply(~, ~)
        if isfinite(cur.opt)
            setThreshold(cur.opt);
        end
    end

    % ---------------------------------------------------- navigation
    function setX(xl)
        lims = [0.5, N + 0.5];
        wdt = min(max(xl(2) - xl(1), min(10, N)), lims(2) - lims(1));
        c = (xl(1) + xl(2)) / 2;
        xl = c + [-wdt wdt] / 2;
        if xl(1) < lims(1); xl = xl + (lims(1) - xl(1)); end
        if xl(2) > lims(2); xl = xl - (xl(2) - lims(2)); end
        set(allAx, 'XLim', xl);
        axH.YLim = xl;
    end

    function resetView()
        setX([0.5, N + 0.5]);
    end

    function [ax, p] = axUnderPointer()
        ax = [];
        p = [];
        cp = fig.CurrentPoint;
        for a = allAx
            pa = getpixelposition(a);
            if cp(1) >= pa(1) && cp(1) <= pa(1) + pa(3) && cp(2) >= pa(2) && cp(2) <= pa(2) + pa(4)
                ax = a;
                p = pa;
                return
            end
        end
    end

    function onScroll(~, evt)
        % over the frame image: one frame per scroll event (down = next)
        pa = getpixelposition(axF);
        cp = fig.CurrentPoint;
        if all(cp >= pa(1:2)) && all(cp <= pa(1:2) + pa(3:4))
            showFrame(cur.frame + sign(evt.VerticalScrollCount));
            return
        end
        [ax, p] = axUnderPointer();
        if isempty(ax); return; end
        xl = axL.XLim;
        cx = xl(1) + (fig.CurrentPoint(1) - p(1)) / p(3) * (xl(2) - xl(1));   % data x under cursor
        factor = 1.25 ^ evt.VerticalScrollCount;                              % scroll down = zoom out
        setX(cx + (xl - cx) * factor);
    end

    function f = frameUnderPointer(p)
        % frame at the pointer's x-position, for an axes at pixel position p
        xl = axL.XLim;
        f = round(xl(1) + (fig.CurrentPoint(1) - p(1)) / p(3) * (xl(2) - xl(1)));
        f = min(max(f, 1), N);
    end

    function onDown(~, ~)
        [ax, p] = axUnderPointer();
        if isempty(ax); return; end
        if ax == axB
            switch fig.SelectionType
                case 'normal'
                    drag.val = int8(1);
                case 'alt'
                    drag.val = int8(-1);
                case 'extend'
                    drag.val = int8(0);
                % 'open' (fast second click): same action as the first click
            end
            drag.mode = 'edit';
            drag.f0 = frameUnderPointer(p);
            drawSelection(drag.f0);
            return
        end
        switch fig.SelectionType
            case 'open'
                drag.mode = '';
                resetView();
            case 'normal'
                drag.mode = 'pan';
                drag.moved = false;
                drag.x0 = fig.CurrentPoint(1);
                drag.xl0 = axL.XLim;
                drag.wpix = p(3);
        end
    end

    function onMove(~, ~)
        switch drag.mode
            case 'pan'
                dx = fig.CurrentPoint(1) - drag.x0;
                if abs(dx) > 3; drag.moved = true; end
                if drag.moved
                    setX(drag.xl0 - dx / drag.wpix * (drag.xl0(2) - drag.xl0(1)));
                end
            case 'edit'
                drawSelection(frameUnderPointer(getpixelposition(axB)));
        end
    end

    function onUp(~, ~)
        mode = drag.mode;
        drag.mode = '';
        switch mode
            case 'pan'
                if ~drag.moved
                    showFrame(frameUnderPointer(getpixelposition(axL)));
                end
            case 'edit'
                hSel.XData = nan(4, 1);
                editRange(drag.f0, frameUnderPointer(getpixelposition(axB)), drag.val);
        end
    end

    function drawSelection(f)
        lo = min(drag.f0, f) - 0.5;
        hi = max(drag.f0, f) + 0.5;
        hSel.XData = [lo; hi; hi; lo];
    end

    function h = makeStrips(ax, ylo, yhi)
        % transparent boxes over each trial's frame range (alternating shade)
        h = gobjects(0);
        alphas = [0.10 0.03];
        for par = 1:2
            ks = find(mod((1:K)' - 1, 2) == par - 1);
            if isempty(ks); continue; end
            n = numel(ks);
            V = zeros(4*n, 2);
            for j = 1:n
                k = ks(j);
                V(4*j-3:4*j, :) = [tS(k) ylo; tE(k) ylo; tE(k) yhi; tS(k) yhi];
            end
            h(end+1) = patch(ax, 'Faces', reshape(1:4*n, 4, n)', 'Vertices', V, ...
                'FaceColor', [0.4 0.4 0.4], 'FaceAlpha', alphas(par), ...
                'EdgeColor', [0.3 0.3 0.3], 'LineWidth', 0.5, ...
                'HitTest', 'off', 'PickableParts', 'none'); %#ok<AGROW>
        end
    end

    function updateStrips(h, ylo, yhi)
        for j = 1:numel(h)
            V = h(j).Vertices;
            V(1:4:end, 2) = ylo;
            V(2:4:end, 2) = ylo;
            V(3:4:end, 2) = yhi;
            V(4:4:end, 2) = yhi;
            h(j).Vertices = V;
        end
    end

    % ---------------------------------------------------------- save
    function onSave(~, ~)
        try
            res = buildResult();
            p = fileparts(outfile);
            if ~isempty(p) && ~isfolder(p)
                mkdir(p);
            end
            robust_io('save', outfile, struct('badperiod_selection', res));
            fprintf('badPeriodSelector: saved selection (%s, similarity threshold %.6g, %d bad frames) to %s\n', ...
                res.metric, res.threshold, nnz(res.isbadframe), outfile);
        catch ME
            errordlg(sprintf('Saving failed:\n%s', ME.message), 'Bad period selector');
            return
        end
        selection = res;
        isbadframe = res.isbadframe;
        saved = true;
        delete(fig);
    end

    function res = buildResult()
        m = cur.metric;
        res = struct();
        res.metric = m;
        res.threshold = cur.th;
        res.rule = ['~(ref_similarity >= threshold) | reference_overlap < min_accepted_overlap; ' ...
            'then, per trial, gaps of < inner_tolerance frames bridged and refractory_period frames ' ...
            'added at the end of each period; then overridden where manual_edit ~= 0'];
        res.inner_tolerance = cur.innerTol;
        res.refractory_period = cur.refrPeriod;
        res.min_accepted_overlap = cur.minOv;
        res.optimal_threshold = cur.opt;
        res.optimal_iou = cur.optIoU;
        res.optimal_accuracy = cur.optAcc;
        if D.hasPre
            [res.iou_at_threshold, res.accuracy_at_threshold] = bpi_labelAgreement(cur.auto, D.pre);
        else
            res.iou_at_threshold = NaN;
            res.accuracy_at_threshold = NaN;
        end
        res.isbadframe = cur.final;
        res.isbadframe_auto = cur.auto;
        res.manual_edit = cur.manual;
        res.isbadframe_preexisting = D.pre;
        res.trial_offsets = D.offset;
        res.n_frames = N;
        res.frameQC_files = D.files;
        res.created = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));

        tc = cell(K, 1);
        for k = 1:K
            idx = D.offset(k) + (1:D.nfr(k))';
            q = D.qc{k};
            t = struct();
            t.source_file = '';
            if isfield(q, 'source_file'); t.source_file = q.source_file; end
            t.frameQC_file = D.files{k};
            t.trial_num = D.trial_num(k);
            t.nfr = D.nfr(k);
            t.consecutive_similarity = D.consec.(m)(idx);
            t.ref_similarity = D.ref.(m)(idx);
            t.consecutive_similarity_all = struct();
            t.ref_similarity_all = struct();
            for j = 1:numel(metrics)
                t.consecutive_similarity_all.(metrics{j}) = D.consec.(metrics{j})(idx);
                t.ref_similarity_all.(metrics{j}) = D.ref.(metrics{j})(idx);
            end
            t.badperiods_preexisting = q.badperiods;
            t.isbadframe_preexisting = D.pre(idx);
            t.isbadframe_inferred = cur.final(idx);
            t.isbadframe_auto = cur.auto(idx);
            t.manual_edit = cur.manual(idx);
            t.reference_overlap = D.overlap(idx);
            t.badperiods_inferred = bpi_maskToPeriods(t.isbadframe_inferred, D.trial_num(k));
            t.frameQC_params = struct();
            if isfield(q, 'params'); t.frameQC_params = q.params; end
            tc{k} = t;
        end
        res.trials = vertcat(tc{:});
    end
end


%% ================================================== local helpers
function v = lowQuantile(s, q)
% q-th lowest value among the finite entries of s (no interpolation)
v = sort(s(isfinite(s)));
if isempty(v)
    v = 0;
else
    v = v(max(1, ceil(q * numel(v))));
end
end

function y = clipLog(y, lo)
% for a log axis: values <= 0 -> NaN, positive ones limited to >= lo
y(y <= 0) = NaN;
ok = ~isnan(y);
y(ok) = max(y(ok), lo);
end

function [ax, h] = makeImageAxes(fig, pos)
ax = axes(fig, 'Units', 'normalized', 'Position', pos);
hold(ax, 'on');
h = image(ax, 'CData', NaN, 'CDataMapping', 'scaled');
ax.YDir = 'reverse';
ax.DataAspectRatio = [1 1 1];
ax.XTick = [];
ax.YTick = [];
ax.Box = 'on';
colormap(ax, gray(256));
end

function showImage(ax, h, img, lims)
[nr, nc] = size(img);
set(h, 'CData', img, 'XData', [1 nc], 'YData', [1 nr]);
set(ax, 'XLim', [0.5 nc + 0.5], 'YLim', [0.5 nr + 0.5], 'CLim', lims);
end

function lims = greyLimits(img)
lims = [lowQuantile(img(:), 0.01), lowQuantile(img(:), 0.995)];
if ~(lims(2) > lims(1)); lims(2) = lims(1) + 1; end
end

function r = openTrial(qcfile, qc)
% source movie of a trial, for reading single frames (see readFrame)
r = struct('trial', 0, 'tif', [], 'stack', [], 'shifts', [], 'clim', [0 1], 'fs', []);
src = '';
if isfield(qc, 'source_file'); src = char(qc.source_file); end
if ~isfile(src)
    error('badPeriodSelector:noSource', 'Source movie not found: %s', src);
end
[~, ~, ext] = fileparts(src);
if strcmpi(ext, '.mat')
    s = load(src, 'movie');
    r.stack = s.movie.stack;
    r.fs = s.movie.fs;
else
    r.tif = Tiff(src, 'r');      % frames are read one by one
    r.fs = tiffFramerate(r.tif);
end
if isempty(r.fs) || ~isfinite(r.fs) || r.fs <= 0
    r.fs = 16;                   % unknown: same default as Movie.play
end
w = whos('-file', qcfile);
if any(strcmp({w.name}, 'rigidreg'))
    s = load(qcfile, 'rigidreg');
    r.shifts = s.rigidreg.shifts;
end
end

function fs = tiffFramerate(tif)
% frame rate (Hz) from the ScanImage header; NaN if not found
txt = '';
for tag = {'ImageDescription', 'Software'}
    try, txt = [txt, newline, getTag(tif, tag{1})]; catch, end %#ok<AGROW>
end
tok = regexp(txt, 'SI\.hRoiManager\.scanFrameRate\s*=\s*([\d\.eE+-]+)', 'tokens', 'once');
fs = NaN;
if ~isempty(tok); fs = str2double(tok{1}); end
end

function img = readFrame(r, f)
% frame f of the trial, with the rigid shift applied before frameQC (if any)
if isempty(r.tif)
    img = double(r.stack(:, :, f));
else
    ws = warning('off', 'MATLAB:imagesci:tiffmexutils:libtiffWarning');
    restore = onCleanup(@() warning(ws));
    setDirectory(r.tif, f);
    img = double(read(r.tif));
end
if ~isempty(r.shifts)
    img = bpi_shiftFrameNaN(img, r.shifts(f, 1), r.shifts(f, 2));
end
end
