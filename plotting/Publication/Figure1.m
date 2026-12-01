
dbstop if error

s = true; % save figures to files?
savepath = 'bin1';
saveType = 'vector'; % 'vector' or 'raster'

% for sliding windows
window_duration = .3; % [seconds]
t_lim_sec = [-5 35]; % from 5 sec before to 35 seconds after stimulus onset
overlap = .1; % [seconds]

%% Load dataset
filename = 'odorexp004_raw_150726.mat';

%
experiment = load(filename).a; % Experiment object
% or
% experiment = a; clear a

% avoid any spelling mismatches
for i = 1:numel(experiment.traces)
experiment.traces{i}.subject_group = experiment.subjectTab.group{i};
end


%% initialize output figure saving
cfg = PlotConfig('colormapName','lapaz','favouriteColors',[84,85,73]); % (test1, test2, ctrl)
cfg.custom.crange = [.1 .7];
cfg.savePath = savepath;

v = ExperimentViewer(experiment);
v.plotConfig = cfg;
cfg = v.plotConfig;

v.dataFilter.traceType = 'pSpike';
v.dataFilter.interval = [1,20];
v.dataFilter.trial_sorting = 'stim_id';
dft = v.dataFilter;
 

%% FIGURE 1

%% iFR per frame

v.dataFilter = dft;
v.dataFilter.interval = [];
[~,events] = ModeSelector(v).extract;
events = cellfun(@(x) x(:),events,'UniformOutput',false);

x = 0:.1:40;
y = nan(numel(events),numel(x)-1);
for i = 1:numel(events)
    y(i,:) = histcounts(events{i},x);
end
y = y./sum(y,2,'omitmissing');
hf = figure; plot(x(1:end-1),log(y'), 'k')
xscale log; axis square tight
xlabel('iFR (Hz)'); ylabel('Log portion of frames')

%% topography of the activity

% different single-unit metrics vs anatomy
load('anatomy_aligned_01.mat', 'aa');
out = v.plotTopographicHead('plotType','maps','method','avg intensity','anatomyAlignment',aa)
out = v.plotTopographicHead('plotType','maps','method','variance','anatomyAlignment',aa)
out = v.plotTopographicHead('plotType','maps','method','selectivity of tuning','anatomyAlignment',aa)
out = v.plotTopographicHead('plotType','maps','method','stability of tuning','anatomyAlignment',aa)
out = v.plotTopographicHead('plotType','maps','method','general suppression score','anatomyAlignment',aa)


% response cosine sim vs anatomy
v.dataFilter.interval = [.5 20]; % stimulus
[~,events] = ModeSelector(v).extract;
res = {};
for n = 1:42
    ta = TopographicAnalysis(v.filtered_traces{n});
    data = ActivityTraces.format(events{n});
    res{n} = ta.quantify(data,'cosine',100,10);
    title(['fish #',num2str(n)])
end
res_stim = res;
mantelRs = cellfun(@(x) x.mantelR,res);
figure; histogram(mantelRs,10)

% noise cosine sim vs anatomy
v.dataFilter.interval = [-22 -2]; % pre-stimulus
[~,events] = ModeSelector(v).extract;
res = {};
for n = 1:42
    ta = TopographicAnalysis(v.filtered_traces{n});
    data = ActivityTraces.format(events{n});
    res{n} = ta.quantify(data,'cosine',100,10);
    title(['fish #',num2str(n)])
end
res_pre = res;
mantelRs = cellfun(@(x) x.mantelR,res);
figure; histogram(mantelRs,10)

%% Favourite stimulus topo maps
v.dataFilter = dft;
v.dataFilter.subjectGroup  = 'all';
v.dataFilter.stims_allowed = 'all stimuli';
v.dataFilter.interval      = [1, 20];
v.dataFilter.repetitions   = 1:5;

[~, events, all_labs] = ModeSelector(v).extract;
nSubjects = numel(events);

% Run per subject
clear quant
for i = 1:nSubjects
  ta = TopographicAnalysis(v.filtered_traces{i});
  [hf, tc, quant(i)] = ta.plotFavouriteStimulus( ...
      events{i}, all_labs{i}, cfg, 500, 20, false);
  % cfg.saveFigure(hf, sprintf('fav_stim_topo_subj%d', i), saveType);
end

% Pooled quantification: avg ± SEM across subjects
hf_pool = figure('Color', cfg.bgcol);
plotFavStimulusCurves(quant, cfg, gca, true);
title(gca, sprintf('Pooled (n=%d)', nSubjects), 'Color', cfg.textcol);
cfg.figSize = 'small'; cfg.aspRatioType = 'square'; cfg.setLines = true;
cfg.setFigure;
cfg.saveFigure(gcf, 'fav_stim_quant_pooled all subj absolute prob zoom', saveType);

%% naive intertrial baseline correlation
v.dataFilter = dft;
v.dataFilter.subjectGroup = 'trained';
v.dataFilter.stims_allowed = 'all trials';
v.dataFilter.interval = [-22 -2];
v.dataFilter.trial_sorting = 'chronological';
hf = figure;
subplot(121)
C = v.plotDistancesHead;

hold on; % to take out the strongest drifting cells
[~,events,labs] = ModeSelector(v).extract;
events = filterEventsByScore(events,v,[0 1],'linear');
C.distMat3d = plotDistances(events,'full','correlation',labs{1},cfg);
hold off

xticks([]); yticks([]); xlabel([]); ylabel([]); colorbar off
C= 1-C.distMat3d;
[~,ntrials,nsubjects] = size(C);
y = [];
for i = 1:ntrials-1
    idx = triu(true(ntrials),i)-triu(true(ntrials),i+1);
    idx = logical(repmat(idx,1,1,nsubjects));
    y_avg = mean(C(idx),'omitmissing');
    y_std = std(C(idx),[],'omitmissing');
    y = [y; y_avg y_std];
end
subplot(122)
plotLineNShade(1:ntrials-1,y(:,1),y(:,2),'k',cfg)
axis tight
ylim([0 1])
xlabel('Distance (trials)'); ylabel('r')
cfg.figSize = 'large';
cfg.aspRatioType = 'wide';
% cfg.setFigure;
% cfg.saveFigure(gcf,'naive base intertrial corr', saveType)
cfg = v.plotConfig;
v.dataFilter = dft;

%% intertrial baseline correlation drop, depending on how many high-drifting cells are cut off
v.dataFilter = dft;
v.dataFilter.subjectGroup = {'naïve','trained'};
v.dataFilter.stims_allowed = 'all stimuli';
v.dataFilter.interval = [-22 -2];
v.dataFilter.trial_sorting = 'chronological';

th = 0:0.01:.45;

G = nan(numel(th),2);
for i_th = 1:numel(th)
    thisth = th(i_th);
    score_range = [thisth 1-thisth];

    disp(['Quantile range: ',num2str(score_range(1)),'-',num2str(score_range(2)),' ...'])
    
    hf = figure;
    C = v.plotDistancesHead;
    
    hold on; % to take out the strongest drifting cells
    [~,events,labs] = ModeSelector(v).extract;
    events = filterEventsByScore(events,v,score_range,'linear');
    events(cellfun(@width,events)<2) = []; % kick out fish which only have one cell left
    C.distMat3d = plotDistances(events,'full','correlation',labs{1},cfg);
    hold off
    
    xticks([]); yticks([]); xlabel([]); ylabel([]); colorbar off
    C= 1-C.distMat3d;
    [~,ntrials,nsubjects] = size(C);
    y = [];
    for i = 1:ntrials-1
        idx = triu(true(ntrials),i)-triu(true(ntrials),i+1);
        idx = logical(repmat(idx,1,1,nsubjects));
        y_avg = mean(C(idx),'omitmissing');
        y_std = std(C(idx),[],'omitmissing');
        y = [y; y_avg y_std];
    end

    % linear regression
    G(i_th,:) = polyfit(1:ntrials-1,y(:,1),1);
    
    close(hf)
end
disp('done.')

hf = figure;

% Left y-axis: slopes
yyaxis left;
plot(th, G(:,1), 'b');
hold on;
ylabel('Slope');
set(gca, 'YColor', 'b');

% Right y-axis: intercepts
yyaxis right;
hold on;
plot(th, G(:,2), 'r');
ylabel('Intercept');
set(gca, 'YColor', 'r');

% Shared decorations (drawn on whichever side is active — cosmetic only)
xline(0, '--', 'Color', cfg.axcol, 'LineWidth', 1);
xlabel('Threshold percentile on each side');
axis tight; box off;
set(gca, 'color', cfg.bgcol, 'XColor', cfg.axcol);
set(gcf, 'color', cfg.bgcol);



%% corr between stimulus activity and post - prestimulus activity
post_interval = [115.5 135];
pre_interval = [-22.5 -2];
stim_interval = [.5 20];
v.dataFilter = dft;
v.dataFilter.subjectGroup = 'naïve';
v.dataFilter.stims_allowed = 'all stimuli';
v.dataFilter.trial_sorting = 'chronological';

% post vs pre
v.dataFilter.interval = post_interval;
[~,post_activity,all_labs] = ModeSelector(v).extract;
labs = all_labs{1};
post_activity = cellfun(@(x) squeeze(mean(x,1,'omitmissing')),post_activity,'UniformOutput',false);
v.dataFilter.interval = pre_interval;
[~,pre_activity] = ModeSelector(v).extract;
pre_activity = cellfun(@(x) squeeze(mean(x,1,'omitmissing')),pre_activity,'UniformOutput',false);
nsubjects = numel(pre_activity);
ntrials = size(pre_activity{1},2);
y = zeros(ntrials,nsubjects);
for i = 1:nsubjects
    for j = 1:ntrials
        prepattern = pre_activity{i}(:,j);
        postpattern = post_activity{i}(:,j);
        
        c = corrcoef(prepattern,postpattern);
        y(j,i) = c(2);
    end
end
t = 1:ntrials;
mu = mean(y,2,'omitmissing');
err = std(y,[],2,'omitmissing');
figure;
subplot(321)
plotLineNShade(t,mu,err,'k',cfg);
xticks(1:ntrials); xticklabels(labs)
axis tight; ylim([-1 1])
ylabel('post vs pre')
subplot(322)
histogram(y(:),50,'FaceColor','k','EdgeAlpha',0,'Orientation','horizontal')
hold on
line([0 max(xlim)],mean(y(:),'omitmissing')*[1 1],'Color','r','LineWidth',2)
ylabel('r')
ylim([-1 1])

% (post-pre) vs stim
basediff = cellfun(@(a,b) b-a, pre_activity, post_activity, 'UniformOutput',false);
v.dataFilter.interval = stim_interval;
[~,stim_activity] = ModeSelector(v).extract;
stim_activity = cellfun(@(x) squeeze(mean(x,1,'omitmissing')),stim_activity,'UniformOutput',false);
y = zeros(ntrials,nsubjects);
for i = 1:nsubjects
    for j = 1:ntrials
        diffpattern = basediff{i}(:,j);
        stimpattern = stim_activity{i}(:,j);
        
        c = 1-pdist([diffpattern,stimpattern]','correlation');
        y(j,i) = c;
    end
end
t = 1:ntrials;
mu = mean(y,2,'omitmissing');
err = std(y,[],2,'omitmissing');
subplot(323)
plotLineNShade(t,mu,err,'k',cfg);
xticks(1:ntrials); xticklabels(labs)
axis tight; ylim([-1 1])
ylabel('(post-pre) vs stim')
subplot(324)
histogram(y(:),50,'FaceColor','k','EdgeAlpha',0,'Orientation','horizontal')
hold on
line([0 max(xlim)],mean(y(:),'omitmissing')*[1 1],'Color','r','LineWidth',2)
ylabel('r')
ylim([-1 1])


% r(post vs stim) vs r(pre vs stim)
v.dataFilter.interval = post_interval;
[~,post_activity,all_labs] = ModeSelector(v).extract;
labs = all_labs{1};
post_activity = cellfun(@(x) squeeze(mean(x,1,'omitmissing')),post_activity,'UniformOutput',false);
v.dataFilter.interval = stim_interval;
[~,stim_activity] = ModeSelector(v).extract;
stim_activity = cellfun(@(x) squeeze(mean(x,1,'omitmissing')),stim_activity,'UniformOutput',false);
nsubjects = numel(stim_activity);
ntrials = size(stim_activity{1},2);
y_post = zeros(ntrials,nsubjects);
for i = 1:nsubjects
    for j = 1:ntrials
        stimpattern = stim_activity{i}(:,j);
        postpattern = post_activity{i}(:,j);
        
        c = corrcoef(stimpattern,postpattern);
        y_post(j,i) = c(2);
    end
end
v.dataFilter.interval = pre_interval;
[~,pre_activity] = ModeSelector(v).extract;
pre_activity = cellfun(@(x) squeeze(mean(x,1,'omitmissing')),pre_activity,'UniformOutput',false);
y_pre = zeros(ntrials,nsubjects);
for i = 1:nsubjects
    for j = 1:ntrials
        stimpattern = stim_activity{i}(:,j);
        prepattern = pre_activity{i}(:,j);
        
        c = corrcoef(stimpattern,prepattern);
        y_pre(j,i) = c(2);
    end
end
subplot(325)
scatter(y_pre(:),y_post(:),5,'k','filled')
hold on
plot([-.2 1],[-.2 1], 'r--')
axis tight square
xlabel('r(pre vs stim)')
ylabel('r(post vs stim)')
subplot(326); clear b
edges = linspace(-1,1,30);
b(1) = histogram(y_pre(:),edges); hold on
b(2) = histogram(y_post(:),edges);
legend(b,{'stim vs pre','stim vs post'})

set(gcf,'color','w')

%% naive corr with prestimulus in time
windows = defineTimeWindows(window_duration,t_lim_sec,overlap);
nwindows = height(windows);
edges = -1:.05:1;
results = zeros(nwindows,numel(edges)-1);
avg_corr = zeros(nwindows,1);
tic
for n = 1:nwindows
    disp(['Window #',num2str(n),'/',num2str(nwindows)]);
    thiswindow = windows(n,:);
    v.dataFilter = dft;
v.dataFilter.subjectGroup = 'naïve';
v.dataFilter.stims_allowed = 'all stimuli';
v.dataFilter.trial_sorting = 'chronological';
v.dataFilter.interval = [-22 -2];
[~,base_activity,labs] = ModeSelector(v).extract;
base_activity = cellfun(@(x) squeeze(mean(x,1,'omitmissing')),base_activity,'UniformOutput',false);
v.dataFilter.interval = thiswindow;
[~,odor_activity] = ModeSelector(v).extract;
odor_activity = cellfun(@(x) squeeze(mean(x,1,'omitmissing')),odor_activity,'UniformOutput',false);
labs = labs{1};
nsubjects = numel(base_activity);
ntrials = numel(labs);
y = zeros(ntrials,nsubjects);
for i = 1:nsubjects
    for j = 1:ntrials
        basepattern = base_activity{i}(:,j);
        odorpattern = odor_activity{i}(:,j);
        
        c = corrcoef(basepattern,odorpattern);
        y(j,i) = c(2);
    end
end
% t = 1:ntrials;
% mu = mean(y,2,'omitmissing');
% err = std(y,[],2,'omitmissing');
% figure;
% subplot(121)
% plotLineNShade(t,mu,err,'k',cfg);
% xticks(1:ntrials); xticklabels(labs)
% subplot(122)
% histogram(y(:),50,'FaceColor','k','EdgeAlpha',0)
% xlabel('r')
thisres = histcounts(y(:),edges);
results(n,:) = thisres(:);
avg_corr(n) = mean(y(:),'omitmissing');
end
toc

figure; imagesc(edges(1:end-1), windows(:,1),results)
hold on; plot(avg_corr,windows(:,1),'r-','LineWidth',cfg.lineWidth);
ylabel('Time from stim.onset (s)')
xlabel('r')
axis square; view([-90 90])
a = colorbar('Color',cfg.axcol);
a.Label.String = 'Count';
a.Label.FontSize= cfg.fontSize;
cfg.figSize = 'medium';
% cfg.setFigure
% cfg.saveFigure(gcf,'naive corr with prestimulus', saveType)
cfg = v.plotConfig;


%% naive corr with prestimulus in time
windows = defineTimeWindows(3,t_lim_sec,overlap);
nwindows = height(windows);
avg_corr = zeros(nwindows,nwindows,2);
tic
for n1 = 1:nwindows
for n2 = 1:nwindows
    disp(['Window #',num2str(n1),' vs #',num2str(n2),'/',num2str(nwindows)]);
    thiswindow1 = windows(n1,:);
    thiswindow2 = windows(n2,:);
    v.dataFilter = dft;
v.dataFilter.subjectGroup = 'trained';
v.dataFilter.stims_allowed = 'all stimuli';
v.dataFilter.trial_sorting = 'chronological';
v.dataFilter.interval = thiswindow2;
[~,base_activity,labs] = ModeSelector(v).extract;
base_activity = cellfun(@(x) squeeze(mean(x,1,'omitmissing')),base_activity,'UniformOutput',false);
v.dataFilter.interval = thiswindow1;
[~,odor_activity] = ModeSelector(v).extract;
odor_activity = cellfun(@(x) squeeze(mean(x,1,'omitmissing')),odor_activity,'UniformOutput',false);
labs = labs{1};
nsubjects = numel(base_activity);
ntrials = numel(labs);
y = zeros(ntrials,nsubjects);
for i = 1:nsubjects
    for j = 1:ntrials
        basepattern = base_activity{i}(:,j);
        odorpattern = odor_activity{i}(:,j);
        
        c = corrcoef(basepattern,odorpattern);
        y(j,i) = c(2);
    end
end
avg_corr(n1,n2,1) = mean(y(:),'omitmissing');
avg_corr(n1,n2,2) = std(y(:),'omitmissing');
end
end
toc

figure; imagesc(windows(:,1),windows(:,1),avg_corr(:,:,1))
xlabel('Time from stim.onset (s)')
ylabel('Time from stim.onset (s)')
axis square
a = colorbar('Color',cfg.axcol);
a.Label.String = 'r';
a.Label.FontSize= cfg.fontSize;
cfg.figSize = 'medium';
cfg.setFigure
cfg.saveFigure(gcf,'naive corr with prestimulus', saveType)
cfg = v.plotConfig;


%% single trial correlations in time
v.dataFilter = dft;
v.dataFilter.subjectGroup = 'naïve';
v.dataFilter.stims_allowed = 'all stimuli';
v.dataFilter.interval = [-20 40];
v.dataFilter.repetitions = [1:5];
[~,events,all_labs] = ModeSelector(v).extract;
events = cellfun(@(x) permute(x,[3,2,1]),events,'UniformOutput',false);
events = separateTrials(events);
T = size(events{1},3);
figure; C = plotDistances(events,'full','correlation',1:T,cfg);
t = -20:20:40;
x = linspace(1,T,numel(t));
xticks(x);xticklabels(t)
yticks(x);yticklabels(t)
clim([.1 .7])
xlabel('Time (s)')
ylabel('Time (s)')
colorbar off

cfg = v.plotConfig;
cfg.figSize = 'medium';
cfg.setFigure;
cfg.saveFigure(gcf,'naive singletrial corr in time imagesc extended', saveType)


hasnan = squeeze(sum(isnan(C),[1,2]));
C(:,:,hasnan>0) = [];

figure;
ncols = 6; nrows = 5;
n = ncols*nrows;
N = size(C,3);
for i = 1:n
    subplot(nrows,ncols,i);
    j = randi(N);
    imagesc(t,t,1-C(:,:,j));
    axis square
    colormap(cfg.colormapName)
    clim(cfg.custom.crange)
    title(num2str(j));
end

function out = separateTrials(data)
n = numel(data);
out = {};
for i = 1:n
    ntrials = size(data{i},1);
    for j = 1:ntrials
        out{end+1} = data{i}(j,:,:);
    end
end
out = out(:);
end



%% naive average response trace
v.dataFilter = dft;
v.dataFilter.subjectGroup = 'naïve';
v.dataFilter.interval = [-5 40];
v.plotAvgResponseTrace;
v.dataFilter = dft;
cfg.setFigure
ylim([0 .2])
cfg.saveFigure(gcf,'naive average response trace', saveType)
cfg = v.plotConfig;


%% motion responsiveness vs odor responsiveness
resp_by_odor = false;
v.dataFilter = dft;
v.dataFilter.subjectGroup = {'naïve','trained'};
has_beh2p_data = ~cellfun(@(x) isempty(x.behavior2p),v.traces);
idx_2p = find(has_beh2p_data); idx_2p([4,17])=[];
names_2p = v.subjectTab.name(idx_2p);
names_ingroup = v.dataFilter.getSubjectIDs(v.subjectTab);
names_filter = ismember(names_ingroup,names_2p);
v.dataFilter.subjectIDs = names_ingroup(names_filter);
v.dataFilter.interval  = [.5 20]; % get intensity during odor window
iFR_odor = v.plotUnitActivityMetricHead('method','avg intensity');
N = cellfun(@height,iFR_odor); N = cumsum(N);
v.dataFilter.interval = []; % get cellwise mean and std from all data
iFR_var = v.plotUnitActivityMetricHead('method','variance');
iFR_var = cell2mat(iFR_var);
iFR_std = sqrt(iFR_var); % variance to std
iFR_mu = v.plotUnitActivityMetricHead('method','avg intensity');
iFR_mu = cell2mat(iFR_mu);
if resp_by_odor
    % responsiveness of the cell is the highest single-odor responsiveness.
    % since mu and std are in common, we just take the maximum average
    % activity across odors
    [~,labs] = v.dataFilter.filterData(v);
    nsubj = numel(labs);
    for i = 1:nsubj
        data = iFR_odor{i}; lbl = labs{i};
        [n,ntrials] = size(data);
        stims = unique(lbl);
        newdata = nan(n,numel(stims));
        for j = 1:numel(stims)
            responses = data(:,ismember(lbl,stims(j)));
            newdata(:,j) = mean(responses,2,'omitmissing'); % average response to a single odor
        end
        iFR_odor{i} = max(newdata,[],2,"omitmissing"); % maximum response across odors
    end
end
n_cells_per_subj = cellfun(@(x) size(x,1), iFR_odor); % per-subject cell count, used later for LME
iFR_odor = cell2mat(iFR_odor);
iFR_odor = mean(iFR_odor,2,'omitmissing'); % avg over trials
iFR_std = mean(iFR_std,2,'omitmissing'); % avg over trials
iFR_mu = mean(iFR_mu,2,'omitmissing'); % avg over trials
resp = (iFR_odor-iFR_mu)./iFR_std; % responsiveness score

v.dataFilter.traceType = 'pSpike';
v.dataFilter.interval  = [50 140];
bpp = Behavior2PPlotter(v);
bpp.n_std    = 2;                                                                                                     bpp.buffer_s = 1;
                                                                                                                  
[onsets,  ~] = bpp.getTailMotionOnsets();
[offsets, ~] = bpp.getTailMotionOffsets();

% Full [T x N x n_trials] data for every subject (used for event-free baseline)
[~, full_nd, ~] = ModeSelector(v).extract;

% --- motion tuning ---
[snips, ~, pre_fr] = bpp.getMotionSnippets(onsets, [-10 10]);
ps  = v.dataFilter.interval;

clear tuning
for i = 1:numel(snips)
    if isempty(snips{i}); continue; end
    fs = v.filtered_traces{i}.framerate;
    tuning{i} = extractActivityMetric(snips{i}, 'motion tuning', 'cells', ...
        'PreEventFrames', pre_fr,      ...
        'FullData',       full_nd{i},  ...
        'EventOnsets',    onsets{i},   ...
        'EventOffsets',   offsets{i},  ...
        'FrameRate',      fs,          ...
        'PsLim',          ps);
    % tuning{i}: [n_units x 1]
end
hf = figure;
for i = 1:numel(snips)
    if isempty(tuning{i}) || sum(~ismissing(tuning{i}))<10
        continue
    end
    cdfplot(tuning{i}); hold on
end
xlabel('Motion responsiveness (STD)'); ylabel('CDF'); title('')
cfg.setFigure
% cfg.saveFigure(gcf,'motion responsiveness CDF', saveType)

% LME: motion responsiveness ~ odor responsiveness + (1|subject)
% split flat resp back into per-subject cells; exclude subjects with no motion data
valid_subj = ~cellfun(@isempty, tuning);
resp_cell  = mat2cell(resp, n_cells_per_subj);
lme_result = statsUtils.lmeRegress(tuning(valid_subj), resp_cell(valid_subj));

tuning = cell2mat(tuning');

hf = figure;
scatter(resp,tuning,1,'k','filled');
axis square tight
rangemin = min([min(ylim), min(xlim)]);
rangemax = max([max(ylim), max(xlim)]);
hold on; plot([rangemin rangemax],[rangemin rangemax],'r-')
xlabel('R (STD)'); ylabel('Motion responsiveness (STD)')
[r,p] = corrcoef(resp,tuning,'Rows','complete');
disp(['Pearson corr: ', num2str(r(2)),' - p-value: ', num2str(p(2))])
fprintf('LME (motion ~ odor): slope = %.3g,  r_rm = %.3f,  p = %s\n', ...
    lme_result.slope, lme_result.r_rm, statsUtils.pvalToStars(lme_result.p))
cfg.setFigure
% cfg.saveFigure(gcf,'odor vs motion responsiveness', saveType)



%% naive individual response traces (pooled imagesc)

resp_by_odor = false;
Nshow = 1000; % n of cells to randomly subsample for visualization
v.dataFilter = dft;
v.dataFilter.subjectGroup = {'naïve','trained'};
v.dataFilter.interval  = [.5 20]; % get intensity during odor window
iFR_odor = v.plotUnitActivityMetricHead('method','avg intensity');
N = cellfun(@height,iFR_odor); N = cumsum(N);
v.dataFilter.interval = []; % get cellwise mean and std from all data
iFR_var = v.plotUnitActivityMetricHead('method','variance');
iFR_var = cell2mat(iFR_var);
iFR_std = sqrt(iFR_var); % variance to std
iFR_mu = v.plotUnitActivityMetricHead('method','avg intensity');
iFR_mu = cell2mat(iFR_mu);
if resp_by_odor
    % responsiveness of the cell is the highest single-odor responsiveness.
    % since mu and std are in common, we just take the maximum average
    % activity across odors
    [~,labs] = v.dataFilter.filterData(v);
    nsubj = numel(labs);
    for i = 1:nsubj
        data = iFR_odor{i}; lbl = labs{i};
        [n,ntrials] = size(data);
        stims = unique(lbl);
        newdata = nan(n,numel(stims));
        for j = 1:numel(stims)
            responses = data(:,ismember(lbl,stims(j)));
            newdata(:,j) = mean(responses,2,'omitmissing'); % average response to a single odor
        end
        iFR_odor{i} = max(newdata,[],2,"omitmissing"); % maximum response across odors
    end
end
iFR_odor = cell2mat(iFR_odor);
iFR_odor = mean(iFR_odor,2,'omitmissing'); % avg over trials
iFR_std = mean(iFR_std,2,'omitmissing'); % avg over trials
iFR_mu = mean(iFR_mu,2,'omitmissing'); % avg over trials
resp = (iFR_odor-iFR_mu)./iFR_std; % responsiveness score
% plot responsiveness distributions
nsubjects = numel(N);
resp_all = cell(nsubjects,1);
N = [1;N];
figure; 
for i = 1:nsubjects
    resp_all{i} = resp(N(i):N(i+1),:,:);
    cdfplot(resp_all{i}); hold on
end
xlabel('Responsiveness (STD)')
ylabel('CDF'); title('')
axis square
cfg.setFigure
cfg.saveFigure(gcf,'naive responsiveness cdf', saveType)
cfg = v.plotConfig;
% plot individual responses
[resp, idx] = sort(resp,'descend');
v.dataFilter.interval = [-5 35]; % visualization windows
[~, events] = ModeSelector(v).extract;
events = cellfun(@(x) permute(x,[2 1 3]), events, 'UniformOutput', false);
events = cell2mat(events); % [N, T, trials]
[N, L, ntrials] = size(events);
t = linspace(v.dataFilter.interval(1),v.dataFilter.interval(2),L);
events = events(idx,:,:); % sort by responsiveness
idx = false(N,1); idx(randperm(N,Nshow)) = true; % random subsample
y = mean(events(idx,:,:),3,'omitmissing')-mean(events(idx,1:38,:),[2,3],'omitmissing');
figure; imagesc(t,1:Nshow,y)
clim([-0.5 .5])
xlabel('Time from stim. onset (s)')
ylabel('Cell #')
a = colorbar('Color',cfg.axcol);
a.Label.String = 'delta iFR (Hz)';
cfg.figSize = "medium"; cfg.aspRatioType = "tall";
cfg.setFigure
cfg.saveFigure(gcf,'naive subsample individual responses', saveType)
cfg = v.plotConfig;
figure; plot(resp(idx),'k');
ylim([min(ylim), 3])
xlabel('Cell #')
ylabel('Responsiveness (STD)')
title('Random subsample of cells')
cfg.setFigure
cfg.saveFigure(gcf,'naive subsample responsiveness', saveType)
cfg = v.plotConfig;
v.dataFilter = dft;


%% single fish pre + response example raster

Nshow = 100; % n of cells to randomly subsample for visualization
v.dataFilter = dft;
v.dataFilter.subjectGroup = {'naïve'};
v.dataFilter.interval  = [-22 22]; % get intensity before and during odor window
[~,iFR_odor,labs] = ModeSelector(v).extract;

% one figure per subject
% for isub = 1:numel(iFR_odor)
%     fr0 = iFR_odor{isub}; thislabs = labs{isub};
%     hf = figure;
%     for itr = 1:size(fr0,3)
%         fr = fr0(:,:,itr);
% 
%         subplot(6,5,itr)
%         plotActivity(fr)
%         title(thislabs{itr})
%     end
% end

fishid = 4; trialid = 27;
fr0 = iFR_odor{fishid}; thislabs = labs{fishid};
hf = figure;
fr = fr0(:,:,trialid);
plotActivity(fr); hold on
xline(0,'w'); xline(20,'w');
ylim([1,Nshow])
colorbar
axis square
xlabel('Time (s)')
ylabel('Cell #')
% title(thislabs{itr})

cfg.figSize = 'medium';
cfg.setFigure
colormap(flipud(lapaz))
clim([0 2])
cfg.saveFigure(gcf,'naive single response subsample', saveType)
cfg = v.plotConfig;
v.dataFilter = dft;

function plotActivity(fr)
    % input fr [T,N] (single trial)

    [~,idx] = sort(max(fr),'descend'); % sort by max activity
    
    [T,N] = size(fr);
    t = linspace(-22,22,T);

    imagesc(t,1:N,fr(:,idx)')
end

%% PDFs of pre-stimulus vs stimuls firing rates

v.dataFilter = dft;
v.dataFilter.subjectGroup = {'naïve'};
 
v.dataFilter.interval  = [-22.5 -2]; % get intensity before odor window
[~,pre_fr,~] = ModeSelector(v).extract;

v.dataFilter.interval  = [.5 20]; % get intensity during odor window
[~,odor_fr,labs] = ModeSelector(v).extract;

% per-subject PDFs of iFR, pooled over frames x cells x trials.
% binned in log10 space -> density per log10(Hz); zero-rate frames can't be
% placed on a log axis, so their fraction is reported separately
edges = linspace(-2, log10(40), 61); % log10(iFR) bin edges
ctrs = 10.^(edges(1:end-1) + diff(edges)/2);
nsubjects = numel(pre_fr);
pdf_pre = nan(nsubjects,numel(ctrs));
pdf_odor = nan(nsubjects,numel(ctrs));
frac0 = nan(nsubjects,2); % fraction of sub-threshold frames [pre, odor]
mu_fr = nan(nsubjects,2); % mean iFR per subject [pre, odor]
for i = 1:nsubjects
    x_pre = pre_fr{i}(:);  x_pre = x_pre(~isnan(x_pre));
    x_odor = odor_fr{i}(:); x_odor = x_odor(~isnan(x_odor));
    pdf_pre(i,:) = histcounts(log10(x_pre(x_pre>0)),edges)./(numel(x_pre)*diff(edges));
    pdf_odor(i,:) = histcounts(log10(x_odor(x_odor>0)),edges)./(numel(x_odor)*diff(edges));
    frac0(i,:) = [mean(x_pre<10^edges(1)), mean(x_odor<10^edges(1))];
    mu_fr(i,:) = [mean(x_pre), mean(x_odor)];
end

sem = @(y) std(y,[],1,'omitmissing')./sqrt(sum(~isnan(y),1));
hf = figure; clear b
b(1) = plotLineNShade(ctrs,mean(pdf_pre,1,'omitmissing'),sem(pdf_pre),cfg.c(3,:),cfg);
hold on
b(2) = plotLineNShade(ctrs,mean(pdf_odor,1,'omitmissing'),sem(pdf_odor),cfg.c(1,:),cfg);
xscale log; axis square tight
xlabel('iFR (Hz)'); ylabel('Probability density (per log_{10} Hz)')
legend(b,{'pre-stimulus','odor'},'Location','best','Box','off','TextColor',cfg.textcol)

% paired comparison across subjects
p_mu = signrank(mu_fr(:,1),mu_fr(:,2));
fprintf('Mean iFR pre = %.3g +- %.3g Hz, odor = %.3g +- %.3g Hz (mean +- SEM, n=%d); signrank p = %.3g\n', ...
    mean(mu_fr(:,1)), sem(mu_fr(:,1)), mean(mu_fr(:,2)), sem(mu_fr(:,2)), nsubjects, p_mu)
fprintf('Fraction of frames < %.2g Hz: pre = %.3f, odor = %.3f\n', 10^edges(1), mean(frac0,1))

cfg.setFigure
cfg.saveFigure(gcf,'naive pre vs odor iFR PDF', saveType)
cfg = v.plotConfig;
v.dataFilter = dft;

%% raster baseline over trials

normalize = false; % scale each cell to its max across trials (else raw iFR)
v.dataFilter = dft;
v.dataFilter.subjectGroup = {'naïve'};
v.dataFilter.stims_allowed = 'all trials';
v.dataFilter.trial_sorting = 'chronological';
v.dataFilter.interval = [-22 -2]; % pre-stimulus baseline
[~,base_fr,labs] = ModeSelector(v).extract;

% avg baseline vector per trial -> [trials x N], cells sorted by peak trial
nsubjects = numel(base_fr);
base_raster = cell(nsubjects,1);
for i = 1:nsubjects
    B = squeeze(mean(base_fr{i},1,'omitmissing'))'; % [trials x N]
    [pk,pk_trial] = max(B,[],1,'omitmissing');
    [~,idx] = sortrows([pk_trial(:), -pk(:)]); % by peak trial, then peak value
    B = B(:,idx);
    if normalize
        B = B./max(B,[],1,'omitmissing');
    end
    base_raster{i} = B;
end

hf = figure;
C = [];
for i = 1:nsubjects
    C(:,:,i) = squareform(pdist(base_raster{i},'correlation'));
end
imagesc(mean(C,3,'omitmissing'))

% all fish side by side
hf = figure('Color',cfg.bgcol);
tl = tiledlayout('flow','TileSpacing','compact','Padding','compact');
for i = 1:nsubjects
    nexttile
    imagesc(nanzscore(base_raster{i},[],2)')
    colormap(cfg.colormapName)
    title(sprintf('fish #%d', i), 'Color', cfg.textcol)
    xticks([]); yticks([])
end
ylabel(tl,'Cell # (sorted by peak trial)')
xlabel(tl,'Trial #')
v.dataFilter = dft;

%% raster baseline over trials: single fish (run previous section first)

fishid = 13;
hf = figure;
imagesc(base_raster{fishid})
colormap(cfg.colormapName)
% a = colorbar('Color',cfg.axcol);
% if normalize
%     a.Label.String = 'Norm. baseline iFR';
% else
%     a.Label.String = 'Baseline iFR (Hz)';
% end
% a.Label.FontSize = cfg.fontSize;
colorbar off
axis square
xlabel('Cell # (sorted by peak trial)')
ylabel('Trial #')

cfg.setFigure
cfg.saveFigure(gcf,sprintf('naive baseline raster over trials fish%d', fishid), saveType)
cfg = v.plotConfig;
v.dataFilter = dft;

%% raster baseline over trials: cells sorted by relative activity on a given trial

sort_trial = 35; % trial whose relative baseline activity sets the cell order
normalize = false; % scale each cell to its max across trials (else raw iFR)
v.dataFilter = dft;
v.dataFilter.subjectGroup = {'naïve'};
v.dataFilter.stims_allowed = 'all trials';
v.dataFilter.trial_sorting = 'chronological';
v.dataFilter.interval = [-22 -2]; % pre-stimulus baseline
[~,base_fr,labs] = ModeSelector(v).extract;

% avg baseline vector per trial -> [trials x N], cells sorted (descending) by
% their activity on sort_trial relative to their own max across trials
nsubjects = numel(base_fr);
base_raster_rel = cell(nsubjects,1);
for i = 1:nsubjects
    B = squeeze(mean(base_fr{i},1,'omitmissing'))'; % [trials x N]
    rel = B(min(sort_trial,size(B,1)),:);%./max(B,[],1,'omitmissing'); % [1 x N]
    rel(~isfinite(rel)) = -inf; % silent / undefined cells go last
    [~,idx] = sort(rel,'descend');
    B = B(:,idx);
    if normalize
        B = B./max(B,[],1,'omitmissing');
    end
    base_raster_rel{i} = B;
end

% all fish side by side
hf = figure('Color',cfg.bgcol);
tl = tiledlayout('flow','TileSpacing','compact','Padding','compact');
for i = 1:nsubjects
    nexttile
    imagesc(nanzscore(base_raster_rel{i},[],2)')
    caxis([-2 2])
    colormap('vik')
    title(sprintf('fish #%d', i), 'Color', cfg.textcol)
    xticks([]); yticks([])
end
ylabel(tl,sprintf('Cell # (sorted by relative activity on trial %d)', sort_trial))
xlabel(tl,'Trial #')

% single fish
fishid = 13;
hf = figure;
imagesc(nanzscore(base_raster_rel{fishid},[],2)')
caxis([-2 2])
colorbar off
axis square
xlabel(sprintf('Cell # (sorted by relative activity on trial %d)', sort_trial))
ylabel('Trial #')

cfg.setFigure
% cfg.saveFigure(gcf,sprintf('naive baseline raster over trials sorted by trial%d fish%d', sort_trial, fishid), saveType)
% cfg = v.plotConfig;
v.dataFilter = dft;


%% firing rate distributions
v.dataFilter = dft;
v.dataFilter.subjectGroup = {'naïve','trained'};
v.dataFilter.stims_allowed = 'all trials';
v.dataFilter.traceType = 'pSpike';
v.dataFilter.interval  = []; % all data
[~,iFR_odor] = ModeSelector(v).extract;
iFR_odor = cellfun(@(x) permute(x,[2,1,3]),iFR_odor,'UniformOutput',false);
nsubjects = numel(iFR_odor);
edges = linspace(0,10,101);
Y = [];
for i = 1:nsubjects
    n = numel(iFR_odor{i});
    y = histcounts(iFR_odor{i},edges);
    Y = [Y; y(:)'./n];
end
figure;
hold on
plot(edges(1:end-1),Y,'k-','LineWidth',1)
xscale log; yscale log
xlabel('iFR (Hz)')
ylabel('Portion of frames')
axis square
% cfg.setFigure
% cfg.saveFigure(gcf,'naive firing rate distributions', saveType)
cfg = v.plotConfig;
v.dataFilter = dft;


%% 
close all