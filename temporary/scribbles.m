

%% intertrial correlations for trials of the same and different odors, quantification
v.dataFilter = dft;
stimclass = 'all';
v.dataFilter.stims_allowed = 'all stimuli';
% v.dataFilter.stims_allowed = {'Arg','Ala','His'};
% v.dataFilter.stims_allowed = {'Trp','Ser','Leu'};


% native units repetition correlations for same and different stimuli
v.dataFilter.subjectGroup = 'naïve';
% [C_naive, cv_naive] = provaEucl(v,saveType,'naive','',stimclass);
v.dataFilter.subjectGroup = 'trained';
[C_trained, cv_trained] = provaEucl(v,saveType,'trained','',stimclass);
v.dataFilter.subjectGroup = 'uncoupled';
[C_uncoupled, cv_uncoupled] = prova(v,saveType,'uncoupled','',stimclass);
close all

% correlation stability: compare CV across groups
cv_groups = {cv_naive, cv_trained, cv_uncoupled};
cv_names = {'naive','trained','uncoupled'};
cv_stats = statsUtils.pairwiseMannWhitney(cv_groups, cv_names, true);
disp('Correlation stability (CV) — pairwise Mann-Whitney:');
disp(struct2table(cv_stats));
hf = figure;
cv_all = [cv_naive; cv_trained; cv_uncoupled];
cv_labels = [repmat({'naive'},numel(cv_naive),1); repmat({'trained'},numel(cv_trained),1); ...
     repmat({'uncoupled'},numel(cv_uncoupled),1)];
boxplot(cv_all, cv_labels); hold on;
ylabel('CV of intertrial correlations');
cfg.figSize = 'small'; cfg.aspRatioType = 'square'; cfg.setFigure;
% cfg.saveFigure(gcf,['correlation stability CV ',stimclass], saveType);
cfg = v.plotConfig;

y = [C_naive;C_trained;C_uncoupled];
g = [repmat({'naive'},numel(C_naive),1); ...
    repmat({'trained'},numel(C_trained),1); ...
    repmat({'uncoupled'},numel(C_uncoupled),1)];
hf = figure;
boxplot(y,g);
ylim([-1 1]); ylabel('r')
cfg.figSize = 'tiny'; cfg.aspRatioType = 'tall'; cfg.setFigure;
% cfg.saveFigure(gcf,['same stim correlation ',stimclass], saveType);
cfg = v.plotConfig;
supp_stats = statsUtils.pairwiseMannWhitney({C_naive,C_trained}, {'naive','trained'}, true);
[p,~,stats] = kruskalwallis(y,g,'off');
figure;multcompare(stats,'Display','on')

%
% native units repetition correlations for same and different stimuli (early peak interval)
v.dataFilter.interval = [.5 3];
v.dataFilter.subjectGroup = 'naïve';
C_naive = prova(v,saveType,'naive','initpeak',stimclass);
v.dataFilter.subjectGroup = 'trained';
C_trained = prova(v,saveType,'trained','initpeak',stimclass);
v.dataFilter.subjectGroup = 'uncoupled';
C_uncoupled = prova(v,saveType,'uncoupled','initpeak',stimclass);
close all

%
% native units repetition correlations for same and different stimuli (main response body interval)
v.dataFilter.interval = [4 20];
v.dataFilter.subjectGroup = 'naïve';
C_naive = prova(v,saveType,'naive','body',stimclass);
v.dataFilter.subjectGroup = 'trained';
C_trained = prova(v,saveType,'trained','body',stimclass);
v.dataFilter.subjectGroup = 'uncoupled';
C_uncoupled = prova(v,saveType,'uncoupled','body',stimclass);
close all

%
% native units repetition correlations for same and different stimuli (early peak interval)
v.dataFilter.interval = [20.5 25];
v.dataFilter.subjectGroup = 'naïve';
prova(v,saveType,'naive','off',stimclass)
v.dataFilter.subjectGroup = 'trained';
prova(v,saveType,'trained','off',stimclass)
v.dataFilter.subjectGroup = 'uncoupled';
prova(v,saveType,'uncoupled','off',stimclass)


function [C_vals_same, cv_per_slice] = prova(v, saveType, groupname, tag,stimclass)
    if nargin<4; tag = ''; end
    cfg = v.plotConfig;
    hf = figure;
    subplot(311);
    C = v.plotDistancesHead('plotType','repetitions');
    xticks([]); yticks([]); xlabel(''); ylabel(''); title('')
    % compute per-slice CV of same-stimulus correlations
    nslices = size(C.distMat3d,3);
    utri = logical(triu(ones(size(C.distMat3d,1)),1));
    cv_per_slice = nan(nslices,1);
    for k = 1:nslices
        slice_corrs = 1 - C.distMat3d(:,:,k);
        vals_k = slice_corrs(utri);
        mu_k = mean(vals_k,'omitmissing');
        if abs(mu_k) > eps
            cv_per_slice(k) = std(vals_k,[],'omitmissing') / abs(mu_k);
        end
    end
    idx = repmat(~triu(ones(size(C.distMat3d,1))),1,1,size(C.distMat3d,3));
    C_vals_same = 1-C.distMat3d(idx);
    idx(:,1,:) = false(size(idx,1),1,size(idx,3));
    C_vals_same_noFTE = 1-C.distMat3d(idx);
    idx = false(size(idx));
    idx(2:end,1,:) = true(size(idx,1)-1,1,size(idx,3));
    C_vals_same_FTE = 1-C.distMat3d(idx);
    idx = logical(repmat(triu(ones(size(C.distMat3d,1)),1)-triu(ones(size(C.distMat3d,1)),2),1,1,size(C.distMat3d,3)));
    C_vals_adj = 1-C.distMat3d(idx);
    C_vals_adj = reshape(C_vals_adj,size(C.distMat3d,1)-1,[])';
    subplot(312);
    thisgroup = v.dataFilter.subjectGroup;
    v.dataFilter.subjectGroup = 'naïve';
    C_naive = v.plotDistancesHead('plotType','repetitions');
    C = mean(C_naive.distMat3d,3,'omitmissing') - mean(C.distMat3d,3,'omitmissing');
    hold on; imagesc(C);
    clim([-.2 .2])
    subplot(313);
    C = v.plotDistancesHead('plotType','diff_stimulus_repetitions');
    xticks([]); yticks([]); xlabel(''); ylabel(''); title('')
    C_vals_diff = 1-C.distMat3d(:);
    cfg.setFigure;
    cfg.saveFigure(gcf,[groupname, ' intertrial corr ',stimclass,' pooled',tag], saveType)
    cfg = v.plotConfig;

    hf = figure;
    mu = mean(C_vals_adj,1,'omitmissing'); err = std(C_vals_adj,[],1,'omitmissing');
    plotLineNShade(1:4, mu,err,'k', cfg)
    xticks([1:4]); ylim([0 1]); xlabel('Repetition #'); ylabel('r')
    cfg.figSize = 'tiny';
    cfg.aspRatioType = 'square';
    cfg.setFigure;
    % cfg.saveFigure(gcf,[groupname, ' intertrial corr ',stimclass,' pooled adjecent',tag], saveType)
    cfg = v.plotConfig;

    hf = figure;
    cdfplot(C_vals_same);hold on
    cdfplot(C_vals_same_noFTE)
    cdfplot(C_vals_same_FTE)
    cdfplot(C_vals_diff)
    legend({'same stimulus','same stimulus (2>5)','same stimulus (1)','different stimuli'})
    xlabel('r'); ylabel('CDF'); title('')
    xlim([-.2 1])
    view([90 -90])
    cfg.figSize = 'tiny';
    cfg.aspRatioType = 'square';
    cfg.setFigure;
    % cfg.saveFigure(gcf,[groupname, ' intertrial corr ',stimclass,' pooled CDF',tag], saveType)
    cfg = v.plotConfig;

    supp_stats = statsUtils.pairwiseMannWhitney({C_vals_same,C_vals_diff,C_vals_same_FTE}, {'same','diff','rep1'}, true);
    
end


function [C_vals_same, cv_per_slice] = provaEucl(v, saveType, groupname, tag,stimclass)
    if nargin<4; tag = ''; end
    cfg = v.plotConfig;
    hf = figure;
    subplot(311);
    C = v.plotDistancesHead('plotType','repetitions','method','euclidean');
    xticks([]); yticks([]); xlabel(''); ylabel(''); title('')
    % compute per-slice CV of same-stimulus correlations
    nslices = size(C.distMat3d,3);
    utri = logical(triu(ones(size(C.distMat3d,1)),1));
    cv_per_slice = nan(nslices,1);
    for k = 1:nslices
        slice_corrs = C.distMat3d(:,:,k);
        vals_k = slice_corrs(utri);
        mu_k = mean(vals_k,'omitmissing');
        if abs(mu_k) > eps
            cv_per_slice(k) = std(vals_k,[],'omitmissing') / abs(mu_k);
        end
    end
    idx = repmat(~triu(ones(size(C.distMat3d,1))),1,1,size(C.distMat3d,3));
    C_vals_same = C.distMat3d(idx);
    idx(:,1,:) = false(size(idx,1),1,size(idx,3));
    C_vals_same_noFTE = C.distMat3d(idx);
    idx = false(size(idx));
    idx(2:end,1,:) = true(size(idx,1)-1,1,size(idx,3));
    C_vals_same_FTE = C.distMat3d(idx);
    idx = logical(repmat(triu(ones(size(C.distMat3d,1)),1)-triu(ones(size(C.distMat3d,1)),2),1,1,size(C.distMat3d,3)));
    C_vals_adj = C.distMat3d(idx);
    C_vals_adj = reshape(C_vals_adj,size(C.distMat3d,1)-1,[])';
    subplot(312);
    thisgroup = v.dataFilter.subjectGroup;
    v.dataFilter.subjectGroup = 'naïve';
    C_naive = v.plotDistancesHead('plotType','repetitions','method','euclidean');
    C = -mean(C_naive.distMat3d,3,'omitmissing') + mean(C.distMat3d,3,'omitmissing');
    hold on; imagesc(C);
    clim([-.2 .2])
    subplot(313);
    C = v.plotDistancesHead('plotType','diff_stimulus_repetitions','method','euclidean');
    xticks([]); yticks([]); xlabel(''); ylabel(''); title('')
    C_vals_diff = C.distMat3d(:);
    cfg.setFigure;
    cfg.saveFigure(gcf,[groupname, ' intertrial corr ',stimclass,' pooled',tag], saveType)
    cfg = v.plotConfig;

    hf = figure;
    mu = mean(C_vals_adj,1,'omitmissing'); err = std(C_vals_adj,[],1,'omitmissing');
    plotLineNShade(1:4, mu,err,'k', cfg)
    xticks([1:4]); ylim([0 1]); xlabel('Repetition #'); ylabel('r')
    cfg.figSize = 'tiny';
    cfg.aspRatioType = 'square';
    cfg.setFigure;
    % cfg.saveFigure(gcf,[groupname, ' intertrial corr ',stimclass,' pooled adjecent',tag], saveType)
    cfg = v.plotConfig;

    hf = figure;
    cdfplot(C_vals_same);hold on
    cdfplot(C_vals_same_noFTE)
    cdfplot(C_vals_same_FTE)
    cdfplot(C_vals_diff)
    legend({'same stimulus','same stimulus (2>5)','same stimulus (1)','different stimuli'})
    xlabel('r'); ylabel('CDF'); title('')
    xlim([-.2 1])
    view([90 -90])
    cfg.figSize = 'tiny';
    cfg.aspRatioType = 'square';
    cfg.setFigure;
    % cfg.saveFigure(gcf,[groupname, ' intertrial corr ',stimclass,' pooled CDF',tag], saveType)
    cfg = v.plotConfig;

    supp_stats = statsUtils.pairwiseMannWhitney({C_vals_same,C_vals_diff,C_vals_same_FTE}, {'same','diff','rep1'}, true);
    
end


%% fig S2 row output
v.dataFilter.subjectGroup = {'naïve','trained'};
dft = v.dataFilter;
grouptag = 'allgroups(nu)';
ICset = 'IC1';

% PSTH curves
cfg.savePath = 'bin1';
v.dataFilter.interval = [-5 40];
v.plotAvgResponseTrace;
xlabel('Time (s)'); ylabel('Firing rate (Hz)'); title('')
cfg.setFigure;
cfg.saveFigure(gcf, [grouptag, ' PSTH ', ICset], saveType);
v.dataFilter = dft;
cfg = v.plotConfig;

% intertrial corrs
cfg.savePath = 'bin4';
hf = figure;
C = v.plotDistancesHead;
xticks([]); yticks([]); xlabel(''); ylabel(''); title(''); colorbar off
clim([.1 .7])
cfg.figSize = 'medium';
cfg.aspRatioType = 'square';
cfg.setFigure;
cfg.saveFigure(gcf,[grouptag,' stim intertrial corr full ',ICset], saveType)
% repetitions
hf = figure;
C = v.plotDistancesHead('plotType','repetitions');
xticks([]); yticks([]); xlabel(''); ylabel(''); title(''); colorbar off
clim([.1 .7])
cfg.figSize = 'small';
cfg.aspRatioType = 'wide';
cfg.setFigure;
cfg.saveFigure(gcf,[grouptag,' stim intertrial corr reps ',ICset], saveType)
v.dataFilter = dft;
cfg = v.plotConfig;


% unit firing distributions (repetitions)
cfg.savePath = 'bin3';
baseline_interval = [-22 -2];
odor_interval = dft.interval;
yrange = [-.025 .3];
yt = [0 .1 .2 .3];
v.dataFilter = dft;
v.dataFilter.trial_sorting = 'chronological';
v.dataFilter.stims_allowed = 'all stimuli';
[~,~, labs] = ModeSelector(v).extract; labs = labs{1};
% over reps
stims = unique(labs); nstims = numel(stims);
data_trained_allstim = [];
for i = 1:nstims
    v.dataFilter.stims_allowed = stims(i);
    v.dataFilter.interval = odor_interval;
    out = v.plotUnitActivityMetricHead('method','avg intensity');
    v.dataFilter.interval = baseline_interval;
    outbase = v.plotUnitActivityMetricHead('method','avg intensity');
    data_trained_allstim = [data_trained_allstim; cell2mat(out) - cell2mat(outbase)];
end
data = data_trained_allstim;
hf = figure;
subplot(121); b = prettyBoxplot(data,{'1','2','3','4','5'},'scatterSize',5,'plotLine',true);
ylabel('Cellwise delta iFR (Hz)')
ylim(yrange); yticks(yt)
% Leu
v.dataFilter.stims_allowed = {'Leu'};
v.dataFilter.interval = odor_interval;
out = v.plotUnitActivityMetricHead('method','avg intensity');
v.dataFilter.interval = baseline_interval;
outbase = v.plotUnitActivityMetricHead('method','avg intensity');
data_trained_leu = cell2mat(out) - cell2mat(outbase);
subplot(122); b = prettyBoxplot(data_trained_leu,{'1','2','3','4','5'},'scatterSize',5,'plotLine',true);
ylim(yrange); yticks(yt)
ylabel('Cellwise Δ firing rate (Hz)')
cfg.figSize = "medium";
cfg.aspRatioType = "square";
cfg.lineWidth = .5;
cfg.setFigure
cfg.saveFigure(gcf,[grouptag, ' unit delta firing distribution repetitions ', ICset], saveType)
v.dataFilter = dft;
cfg = v.plotConfig;

% PCA lines
cfg.savePath = 'bin7';
v.dataFilter = dft;
v.dataFilter.stims_allowed = 'all stimuli';
v.dataFilter.trial_sorting = 'chronological';
v.dataFilter.interval = [.5 20];
v.dataFilter.repetitions = 1:5;
cfg.useNatureColors = true;
[~,events,labs] = ModeSelector(v).extract;
proj = computeLDE(events,labs,'pooldata',true,'nans2zeros',true, 'method','pca');
figure; out = plotLDE(proj.embedding{1}.reduction(:,1:2,:),'lines',proj.labs{1},cfg, 'ldetype',proj.name); % plot
xlabel('PC 1'); ylabel('PC 2');
legend off
cfg.setLines = false;
cfg.figSize = 'small';
cfg.setFigure;
cfg.saveFigure(gcf,[grouptag, ' PCA 2d ', ICset], saveType)
v.dataFilter = dft;
cfg = v.plotConfig;

%% novelty related attenuation Leucine (multiple comparisons): 
% delta FR of Leu1 vs each trial of preceding block (no paired stats)

v.dataFilter = dft;
v.dataFilter.subjectGroup = 'trained';

% first Leu trial: #25 'all trials', #21 'all stimuli'
v.dataFilter.stims_allowed = 'all trials';
v.dataFilter.trial_sorting = 'chronological';
v.dataFilter.trial_nums = 1:35;
[~,events,labs] = ModeSelector(v).extract; % [arg4,ala4,his4,trp4,ser4,leu1]
v.dataFilter.interval = [-22 -2];
[~,base_events] = ModeSelector(v).extract; % baseline

% take time averaged iFR
events = cellfun(@(x) squeeze(mean(x,1,"omitmissing")),events,'UniformOutput',false);
base_events = cellfun(@(x) squeeze(mean(x,1,"omitmissing")),base_events,'UniformOutput',false);

% take delta iFR
events = cellfun(@(x,s) x-s, events, base_events, 'UniformOutput', false);

% pool fish and separate trials
events1 = cell2mat(events); % pool [N, trials]
[N, nT] = size(events1);
events1 = mat2cell(events1',ones(nT,1));

% stats
results = statsUtils.pairwiseMannWhitney(events1, {}, 1);
p = squareform([results.p_adj]');
figure; imagesc(log(p)); colorbar; axis square; clim([-50 0])
xticks(1:nT); xticklabels(labs{1})
yticks(1:nT); yticklabels(labs{1})
colormap(cfg.colormapName)

figure; plot(diag(p,1)); yscale log
xticks(1:nT); xticklabels(labs{1})

% take per-fish mean
events2 = cell2mat(cellfun(@mean, events,'UniformOutput',false));
[n, nT] = size(events2);
events2 = mat2cell(events2',ones(nT,1));

% stats
results = statsUtils.pairwiseMannWhitney(events2, {}, 1);
p = squareform([results.p_adj]');
figure; imagesc(p); colorbar; axis square; clim([0 .05])


%% novelty related attenuation Leucine: 
% (first trial - trial immediately before) vs (next trial - trial before) 
% + paired stats
v.dataFilter = dft;
v.dataFilter.subjectGroup = 'naïve';

% first Leu trial: #25 'all trials', #21 'all stimuli'
% v.dataFilter.stims_allowed = 'all trials';
v.dataFilter.trial_sorting = 'chronological';
v.dataFilter.trial_nums = 24:26;
[~,events,labs] = ModeSelector(v).extract; % [before, leu1, after]
v.dataFilter.interval = [-22 -2];
[~,base_events] = ModeSelector(v).extract; % baseline

% take time averaged iFR
events = cellfun(@(x) squeeze(mean(x,1,"omitmissing")),events,'UniformOutput',false);
base_events = cellfun(@(x) squeeze(mean(x,1,"omitmissing")),base_events,'UniformOutput',false);

% take delta iFR
events = cellfun(@(x,s) x-s, events, base_events, 'UniformOutput', false);

% for each cell, take the delta from 'before'
deltaLeu = cellfun(@(x) x(:,2)-x(:,1), events, 'UniformOutput',false);
deltaNext = cellfun(@(x) x(:,3)-x(:,1), events, 'UniformOutput',false);

% single fish averages
mu_leu = cellfun(@(x) mean(x,'omitmissing'), deltaLeu);
mu_next = cellfun(@(x) mean(x,'omitmissing'), deltaNext);

% split violin plot with single-fish paired average scatter overlay
hf = figure;
b = plotSplitViolin(gca, cell2mat(deltaLeu), cell2mat(deltaNext),...
    'gap',.01,'show_mean',true,'edges',linspace(-.1,.1,51),'stats',false);
yline(0,'--r','LineWidth',1)
out = pairedScatter(gca, [mu_leu, mu_next],'stats',true, ...
    'marker_size',1, 'colors',[0 0 0; 0 0 0], ...
    'xpos', 1+[-1 1].*.1, 'jitter',.05, 'line_alpha',.7);
xlim(1+[-1 1].*.5); ylim([-1 1].*.1)
xticks(1); xticklabels({'Leu-pre | next-pre'});
ylabel('Delta iFR [Hz]')

%% are the top drifters and novelty / identity coding cells non-overlapping sets 
% (probably not: mixed selectivity) -> correlation

v.dataFilter = dft;
v.dataFilter.subjectGroup = 'trained';

% --- Score cells by baseline drift ---
v.dataFilter.interval = [-22 -2];
v.dataFilter.stims_allowed = 'all trials';
method = 'linear';
bda    = BaselineDriftAnalysis(v);
scores = bda.getContributionScores(method);

% --- Cellwise novelty dPC loadings ---
v.dataFilter.interval = [1 20];
v.dataFilter.stims_allowed = 'all stimuli';
v.dataFilter.mode_name = 'dpca';
v.dataFilter.mode_OI = 'novelty';
v.dataFilter.mode_method = 'mode_values';
v.dataFilter.mode_file = 'dpca_trained.mat';
m = ModeSelector(v).extract;
loadings = cell(numel(m.coeffs),1);
for i= 1:numel(m.coeffs)
    thisdata = m.coeffs{i}(:,m.parseModeOI(i));
    loadings{i} = thisdata(:);
end

% scatter plot and correlation
hf=figure;
b = plotHeatmapAndIsoclines(cell2mat(scores),cell2mat(loadings),50,1,0,0);
xlabel('Drift score'); ylabel('Mode loading')
axis square


hf = figure;
nsubjects = numel(scores);
Drift_Nov_corr = zeros(nsubjects,1);

for i = 1:nsubjects
    Drift_Nov_corr(i) = 1-pdist([scores{i},loadings{i}]', 'spearman');
end

y = [Drift_Nov_corr];

boxplot(y)

xticks(1)
xticklabels({'Drift vs Novelty loadings'})
ylabel('Correlation')

box off

set(gca, 'color', cfg.bgcol, 'XColor',cfg.axcol, 'YColor',cfg.axcol);
set(gcf, 'color', cfg.bgcol);
set(gcf, "Position", [0 200 200 500])

% stats over full dataset
[rho,pval] = corr([cell2mat(scores),cell2mat(loadings)],'Type','Spearman','Rows','pairwise');
disp(['Drift vs Nov: corr=',num2str(rho(2)),', p=',num2str(pval(2))])

% linear mixed-effects model
[~,r_rm,pVal] = doLMEfit(scores,loadings);
fprintf('Repeated Measures Correlation (%s-%s): r = %.3f, p = %.4f\n','Drift','Novelty loadings', r_rm, pVal);

function [lme,r_rm,pVal] = doLMEfit(metric1,metric2)
    % metric1 = predictor (x), metric2 = response (y), both {nsubjects} cells
    result = statsUtils.lmeRegress(metric2, metric1);
    lme  = result.lme;
    r_rm = result.r_rm;
    pVal = result.p;
end

%% intertrial image correlation
iic = IntertrialImageCorrelation(v, 'trial_avg');
iic.neighborhood = 5;

% optional score-based cell selection
scores = BaselineDriftAnalysis(v).getContributionScores('linear');
iic.scores = scores;
iic.score_quantile_range = [0 .2];

iic = iic.compute();
iic.plot();


%% slice TCA

sla = SliceTCA_Analysis(v, 'slicetca');
results = sla.loadResults();
%opts.normalize=true;
hf = sla.plotSubject(results, 16);


%% baseline drift QC

v.dataFilter.subjectGroup = {'naïve','trained'};

% make sure v.dataFilter.interval is the baseline interval, if that's what
% you want to analyse
v.dataFilter.interval = [-22 -2];

% make sure v.dataFilter.stims_allowed is set to 'all trials', if that's what
% you want to analyse
v.dataFilter.stims_allowed = 'all trials';

% drift estimate
method = 'linear';


% --- Score cells by baseline drift ---
bda    = BaselineDriftAnalysis(v);
scores = bda.getContributionScores(method);
bda.plotScoreQC(scores, method);

% --- Visualize anatomy for top/bottom drifters ---
vca             = VisualizeCellAnatomy(v);
vca.n_cells     = 10;    % 5 from top + 5 from bottom  (default: 5)
vca.neighborhood = 10;  % px padding around ROI bbox   (default: 20)
vca.flattening = 'max'; % how to flatten the anatomy stack (default: 'max')

[hf_anat, hf_lcorr, hf_dff, hf_scores, anat_stacks, lcorr_stacks, dff_stacks, tbl] = vca.plot(scores,.9);

% --- Inspect the table ---
disp(tbl)
%   row  subject_name  cell_id  roi_id  score
%    1   'fish_003'       42      47    0.183
%    2   ...

% --- Random cells (no scores) ---
[hf_anat, hf_lcorr, hf_dff, hf_scores, anat_stacks, lcorr_stacks, dff_stacks, tbl] = vca.plot();

% --- Lower-level: extract anatomy for one specific cell manually ---
traces = v.filtered_traces{1};          % first filtered subject
eca    = ExtractCellAnatomy(traces, 42, 'neighborhood', 30);
[imgs, roi_mask, roi_label] = eca.getCroppedStack();
% imgs:     [H_c x W_c x T_total]  — all trials, unfiltered
% roi_mask: [H_c x W_c]            — logical ROI in crop coords
% roi_label: integer               — label in traces.ROImap

%% align anatomy low zoom
aa = AnatomyAlignment(experiment)
aa.px_sizes(:,1)      = [1
1.1
1.2
1.3
1.4
1.5
1.6
1.7
1.8
1.9
2
2.1
2.2]
aa.px_sizes(:,2) = [0.673
0.616
0.562
0.521
0.479
0.453
0.417
0.397
0.371
0.356
0.333
0.313
0.303]
aa.px_sizes(:,3) = [0.673
0.616
0.562
0.521
0.479
0.453
0.417
0.397
0.371
0.356
0.333
0.313
0.303]
aa.px_sizes_phys = aa.px_sizes
aa.px_sizes_phys(:,3) = aa.px_sizes_phys(:,3).*2
aa.px_sizes_phys
aa.close_up_zoom = 1.8
aa.loadStacks();
aa.glance
aa.selectMarkers({'NT_fold','vpDp_surface_center','vpDp/dpDp boundary'});
aa.affineAlign
aa.showAvgAnatomy;
aa.showReference;
[groups_all,~,i_all] = unique(aa.experiment.subjectTab.group,'stable');
ismember(groups_all, v.dataFilter.subjectGroup)
aa.showInnerAlignment(i_all);
aa.experiment.traces = {}
save('anatomy_aligned_01.mat','aa')


%% single tank behavior attribution

sids = cellfun(@(x) x.subject_locations.subject_ID, experiment.traces,'UniformOutput',false)';
nsubj = numel(sids);

day_st = cell(nsubj,1);
setupID = cell(nsubj,1);
sideID = zeros(nsubj,1);
tankID = zeros(nsubj,1);

for i = 1:nsubj
    [day_st{i}, setupID{i}, sideID(i), tankID(i)] = parseSingleTankCoords(sids{i});
end

singletank_coords = table(sids,day_st,setupID,sideID,tankID);

% look for day_st's in singletank_behavior.mat
stb = load('singletank_behavior.mat').res;
stb_days = stb(:,1);

has_bst = ~cellfun(@isempty,singletank_coords.day_st);
stcd = singletank_coords.day_st(has_bst);
[has_correspondance, idx] = ismember(stcd,stb_days);
disp('Behavioral data correspondance not found for:')
disp(unique(stcd(~has_correspondance)))

stc = singletank_coords(has_bst,:); stc = stc(has_correspondance,:);

% retrieve curves, param: {'Z'  'Speed'  'Dist'  'Peaks'  'Area'  'Patrol', 'Preference'}
[prefscore_CSplus, prefscore_CSminus, LIs] = retrieveMetricOverDays(stb,stc,7);

figure; plotLineNShade(1:5,mean(LIs,'omitmissing'),std(LIs,[],'omitmissing'),'k',cfg)
ylim([-1 3])
hold on
yline(0,'r--')
plot(LIs','k','LineWidth',.2)

figure; clear b
nsubjwdata = sum(~ismissing(prefscore_CSplus));
b(1) = plotLineNShade(1:5,mean(prefscore_CSplus,'omitmissing'),std(prefscore_CSplus,[],'omitmissing')./sqrt(nsubjwdata),cfg.c(1,:),cfg);
hold on
b(2) = plotLineNShade(1:5,mean(prefscore_CSminus,'omitmissing'),std(prefscore_CSminus,[],'omitmissing')./sqrt(nsubjwdata),cfg.c(2,:),cfg);
b(3) = plotLineNShade(1:5,mean(LIs,'omitmissing'),std(LIs,[],'omitmissing')./sqrt(nsubjwdata),'k',cfg);
yline(0,'r--')
legend(b,{'CS+','CS-','LI'})
ylim([-2 2])

nmetrics = 6;
CSplus = nan(2,nmetrics); % [mu ; err]
CSminus = nan(2,nmetrics); % [mu ; err]
CP = [];
for i = 1:nmetrics
    [h,beh_data,cp,cm] = plotMetric(stb,stc,i,cfg);
    CP(:,:,i) = cp;
    title(beh_data.param{i})
    n = sum(~ismissing(cp),"all");
    CSplus(:,i) = [mean(cp,"all",'omitmissing') ; std(cp,[],'all','omitmissing')];
    CSminus(:,i) = [mean(cm,"all",'omitmissing') ; std(cm,[],'all','omitmissing')];
end
err = {[CSplus(1,:)-CSplus(2,:); sum(CSplus)], ...
[CSminus(1,:)-CSminus(2,:); sum(CSminus)]};
lims = [min([err{1}(1,:);err{2}(1,:)]); max([err{1}(2,:);err{2}(2,:)])];
figure; spider_plot([CSplus(1,:);CSminus(1,:)],'AxesLabels',beh_data.param, ...
    'AxesShaded','on','AxesShadedLimits',err,'AxesShadedColor',{'b','r'}, ...
    'AxesLimits',lims)
legend({'CS+','CS-'})

% helpers
function [day_st, setupID, sideID, tankID] = parseSingleTankCoords(sid)
    day_st = []; setupID = []; sideID = 0; tankID = 0;

    coord_str = getFileNameSpecs(sid).subject;
    if isempty(coord_str) || ~ischar(coord_str) || ~contains(coord_str,'beh')
        return
    end

    % expected format: '240101beh1b2'
    % expected parts: day (240101), setup (b), side (1), tank (2)
    pattern = '(\d{6})beh(\d)([a-zA-Z])(\d)';
    tokens = regexp(coord_str, pattern, 'tokens');
    if isempty(tokens)
        warning('Could not parse coordinates from subject ID: %s', sid);
        return
    end
    tokens = tokens{1}; % extract from cell array
    day_st = parseDaySt(tokens{1}); % '240101' -> 2024_01_01
    setupID = tokens{3}; % 'b'
    sideID = str2double(tokens{2}); % 1
    tankID = str2double(tokens{4}); % 2
end

function day_st = parseDaySt(s)
    % eg. '240101' -> '2024_01_01'
    day_st = sprintf('20%s_%s_%s', s(1:2), s(3:4), s(5:6)); 
end

function [out_CSplus, out_CSminus, LIs, beh_data] = retrieveMetricOverDays(stb,stc,metricID)
    LIs = nan(height(stc),5);
    out_CSplus = nan(height(stc),5);
    out_CSminus = nan(height(stc),5);
    for i = 1:height(stc)
        beh_data = stb{ismember(stb(:,1),table2cell(stc(i,"day_st"))),table2array(stc(i,"sideID"))+1};
        LI = beh_data.LI(table2array(stc(i,"tankID")),:);
        prefscores = squeeze(beh_data.Ave(metricID,:,table2array(stc(i,"tankID")),:)); % [metrics, days, fish, odors] > [days, odors]
        ad = beh_data.available_days;
        if numel(LI)<numel(ad); ad = ad(1:numel(LI)); end
        LIs(i,ad) = LI;
        out_CSplus(i,ad) = mean(prefscores(:,beh_data.iscsplus),2,'omitmissing');
        out_CSminus(i,ad) = mean(prefscores(:,~beh_data.iscsplus),2,'omitmissing');
    end
    toexclude = abs(LIs)<0.05;
    LIs(toexclude) = nan; % it means that the fish had already been taken out by that day
    out_CSminus(toexclude) = nan;
    out_CSplus(toexclude) = nan;
end

function [h,beh_data,CSplus,CSminus] = plotMetric(stb,stc,metricID,cfg)
    [CSplus, CSminus,~,beh_data] = retrieveMetricOverDays(stb,stc,metricID);
    nsubjwdata = sum(~ismissing(CSplus));
    h= figure;
    b(1) = plotLineNShade(1:5,mean(CSplus,'omitmissing'),std(CSplus,[],'omitmissing')./sqrt(nsubjwdata),cfg.c(1,:),cfg);
    b(2) = plotLineNShade(1:5,mean(CSminus,'omitmissing'),std(CSminus,[],'omitmissing')./sqrt(nsubjwdata),cfg.c(2,:),cfg);
    legend(b,{'CS+','CS-'})
end

%%


% --- odor responsiveness ---
% 1. Compute baseline from full session
v.dataFilter.interval = [];
mu_cell  = v.plotUnitActivityMetricHead('method','avg intensity','plotType','none');
var_cell = v.plotUnitActivityMetricHead('method','variance',     'plotType','none');
bl_mu  = mean(cell2mat(mu_cell),  2, 'omitmissing');   % [nUnits x 1]
bl_std = mean(sqrt(cell2mat(var_cell)), 2, 'omitmissing');

% 2. Compute metric in odor window
v.dataFilter.interval = [1 20];
resp = extractActivityMetric(events, 'odor responsiveness', 'cells', ...
  'BaselineMu', bl_mu, 'BaselineStd', bl_std);



%%


v.dataFilter.traceType = 'pSpike';
v.dataFilter.interval  = [50 140];

bpp = Behavior2PPlotter(v);
bpp.n_std    = 2;
bpp.buffer_s = 1;


[onsets, thr] = bpp.getTailMotionOnsets();
hf            = bpp.plotPSTH(onsets, [-10 10]);

% --- motion tuning ---
[snips, ~, pre_fr] = bpp.getMotionSnippets(onsets, [-10 10]);
% snips{i}: [n_frames x n_units x n_events]                                                                                                                                                                                                                               

clear tuning
for i = 1:numel(snips)
  if isempty(snips{i}); continue; end
  tuning{i} = extractActivityMetric(snips{i}, 'motion tuning', 'cells', ...
      'PreEventFrames', pre_fr);
  % tuning{i}: [n_units x 1]
end
tuning = cell2mat(tuning');
hf = figure; histogram(tuning);
xlabel('motion tuning'); set(gcf,"Color",'w')


[offsets, thr] = bpp.getTailMotionOffsets();
hf            = bpp.plotPSTH(offsets, [-10 10]);

hf            = bpp.regressByBreathingRate();

v.dataFilter.traceType = 'tail_motion_2p';
v.dataFilter.interval  = [-10 50];

bpp = Behavior2PPlotter(v);
bpp.n_std    = 2;
bpp.buffer_s = 1;

hf = bpp.plotBehaviorImagesc('dozscore',false);

v.dataFilter.traceType = 'breathing_inst_freq_2p';

bpp = Behavior2PPlotter(v);
bpp.n_std    = 2;
bpp.buffer_s = 1;

hf = bpp.plotBehaviorImagesc('dozscore',true);




%% BEHAVIOR2P PLOTTING

% prep data
% trace_tag = ['breathing_events','breathing_ipis','breathing_inst_freq','tail_motion','breathing_inst_freq_2p','tail_motion_2p']
trange = [-5 50];
dozscore_per_subj = true;

% general filtering
v.dataFilter.trial_sorting = 'chronological';
v.dataFilter.stims_allowed = 'all trials';

% imagesc breathing
trace_tag = 'breathing_inst_freq_2p';
v.dataFilter.traceType = trace_tag;
printImagesc(v,trange,dozscore_per_subj);
ylabel('Time from stimulus onset (s)')

% breathing rhythm distribution
M = prepTraces(v,trange,false);
hf = figure; histogram(M, 100, 'FaceColor','k','EdgeAlpha',0)

% imagesc tail motion
trace_tag = 'tail_motion_2p';
v.dataFilter.traceType = trace_tag;
printImagesc(v,trange,dozscore_per_subj)
ylabel('Time from stimulus onset (s)')


% helpers

function printImagesc(v,trange,dozscore_per_subj)
    [M,t,ntrials,labs] = prepTraces(v,trange,dozscore_per_subj);
    figure; imagesc(1:ntrials,t,mean(M,3,'omitmissing'))
    xticks([1:ntrials]); xticklabels(labs{1})
    axis square; colorbar; colormap(v.plotConfig.colormapName)
end

function [M,t,ntrials,labs] = prepTraces(v,trange,dozscore_per_subj)
    % get full traces for mean and std
    v.dataFilter.interval = [];
    events = getTraces(v);
    nsubj = numel(events);
    if dozscore_per_subj
        mu = cell2mat(cellfun(@(x) mean(x(:),'omitmissing'),events,'UniformOutput',false));
        err = cell2mat(cellfun(@(x) std(x(:),'omitmissing'),events,'UniformOutput',false));
    else
        mu = zeros(nsubj,1);
        err = ones(nsubj,1);
    end
    
    
    % get traces of interest
    v.dataFilter.interval = trange;
    [events, labs] = getTraces(v);
    
    % metrics
    [L,ntrials] = size(events{1});
    nsubj = numel(events);
    t = linspace(trange(1),trange(2),L);
    
    % make 3D matrix
    M = nan(L,ntrials,nsubj);
    for i = 1:nsubj; M(:,:,i) = (events{i}-mu(i))./err(i); end
end

function [events, labs] = getTraces(v)
    [~,events,labs] = ModeSelector(v).extract;
    hasdata = ~logical(cell2mat(cellfun(@isempty,events,'UniformOutput',false)));
    events = events(hasdata); labs = labs(hasdata);
    events = cellfun(@squeeze,events,'UniformOutput',false);
end


%% MANUALLY CHECKING AND CORRECTING AVERAGE LED INTENSITIES FOR 2P BEHAVIOR MOVIES
fpath = 'tail_movies/rot/LED_vals';
fname = 'r_avg_intensities.mat';

% Skip if already corrected:
ai = fix_avg_led_intensities(fpath,fname,false,true);

% Force re-do (overwrite existing allchecked):
ai = fix_avg_led_intensities(fpath,fname,true,true);


%% UPDATE BEHAVIOR2PTRACES FOR ALL SUBJECTS
% experiment = experiment.updateBehavior2pTraces();
experiment = experiment.updateBehavior2pTraces('respiration_PCs.csv');

%% MANUAL SELECTION OF RESPIRATION PC FROM BEHAVIOR2P HEADPCA
close all

tr = experiment.traces;
nsubs = numel(tr);

respiration_PCs = nan(nsubs,1);

for i = 1:nsubs
    if isempty(tr{i}.behavior2p); continue; end
    disp(tr{i}.subject_locations.subject_ID)

    if isempty(tr{i}.behavior2p.headPCA)
        warning('tr{%d}.behavior2p.headPCA not found or empty', i)
    end

    % show all spatial PCs and the mean image for this subject

    U = tr{i}.behavior2p.headPCA.U;        % H x W x nSlices
    meanImg = tr{i}.behavior2p.headPCA.meanImage;

    % determine slices
    nSlices = size(U,3);
    if nSlices == 0
        warning('No slices to display for subject %d', i);
    else
        % consistent color limits across slices for comparability
        c = prctile(U(:),[1 99]);

        % layout: up to 5 columns
        nCols = min(5,nSlices);
        nRows = ceil(nSlices / nCols);

        figure;
        for s = 1:nSlices
            ax = subplot(nRows, nCols, s);
            imagesc(U(:,:,s));
            axis image off
            title(sprintf('PC %d', s))
            colormap(ax,'jet')
            clim(ax,c)
        end
        set(gcf, 'position', [100 400 120*nCols 200*nRows])
        sgtitle(sprintf('%s — headPCA spatial PCs', tr{i}.subject_locations.subject_ID), 'Interpreter','none')
    end

    % mean image in grayscale (separate figure)
    figure;
    imagesc(meanImg); axis image off
    colormap gray
    title('headPCA.meanImage')
    set(gcf, 'position', [100 100 200 200])

    % traces figure
    fs = tr{i}.behavior2p.framerate;
    L = height(tr{i}.behavior2p.headPCA.V);
    t = 0:1/fs:L/fs-1/fs;
    TraceViewer.plotStaggered(t, tr{i}.behavior2p.headPCA.V);
        set(gcf, 'position', [700 400 1000 500])

    % Prompt user to pick the respiration PC (1-10)
    maxIdx = min(10, size(U,3));
    if maxIdx < 1
        warning('No PCs available to select for subject %s', tr{i}.subject_locations.subject_ID);
        tr{i}.behavior2p.respiration_PC = [];
    else
        promptStr = sprintf('Select respiration PC index (1-%d) for subject %s: ', ...
            maxIdx, tr{i}.subject_locations.subject_ID);
        while true
            respIn = input(promptStr,'s');
            respIdx = str2double(respIn);
            if ~isnan(respIdx) && respIdx >= 1 && respIdx <= maxIdx && respIdx == floor(respIdx)
                tr{i}.behavior2p.respiration_PC = respIdx;
                respiration_PCs(i) = respIdx;
                fprintf('Set respiration PC = %d\n', respIdx);
                break;
            else
                fprintf('Invalid input. Please enter an integer between 1 and %d.\n', maxIdx);
            end
        end
    end

    close all
end

save('respiration_PCs.csv',"respiration_PCs")

%% sanity check for tail movies vs tail vals (number of files, first file name)
% Run from the parent folder
sp = 'tail_movies\rot';
pp = strsplit(sp, {'\','/'});
d = dir(pwd);
d = d([d.isdir] & ~startsWith({d.name}, '.'));

for i = 1:numel(d)
    rp = fullfile(d(i).folder, d(i).name, pp{:});
    if ~exist(rp, 'dir'), continue; end
    disp(d(i).name)

    av = dir(fullfile(rp, '*.avi'));
    tvp = fullfile(rp, 'Tail_vals');
    if ~exist(tvp, 'dir')
        fprintf('Tail_vals missing: %s\n', tvp);
        continue
    end
    tf = dir(fullfile(tvp, '*r.tif'));

    na = numel(av);
    nt = numel(tf);
    fprintf('AVI: %d | TIF: %d | Missing from Tail_vals: %d\n', na, nt, max(na - nt, 0))

    a = tf;
    if ~isempty(a)
        [~, idx] = sort({a.name});
        f = a(idx(1)).name;
        if startsWith(f, '_')
            fprintf('First file starts with "_": %s\n', f);
        end
    end

    % Check for missing files or invalid first file
    % if max(na - nt, 0) > 0 || (~isempty(a) && startsWith(f, '_'))
    %     subdirs = dir(fullfile(rp, '*'));
    %     subdirs = subdirs([subdirs.isdir] & ~ismember({subdirs.name}, {'.', '..'}));
    %     for j = 1:numel(subdirs)
    %         rmdir(fullfile(rp, subdirs(j).name), 's');
    %         fprintf('Deleted: %s\n', fullfile(sp, subdirs(j).name));
    %     end
    % end
end




%% extract avg intensity in time over tag-identified shards

tag = "df"; % Specify the tag name to identify shards
root = "W:\groups\scratch\gfriedri\processed-data\250129_TC_invivoCaIMG_odorexp004_005"; % Specify the root path
base = ""; % Specify the base name for input files
region = "Tail_vals"; % Specify the region folder name

% Dynamically define fpath based on the rule
subfolders = dir(root);
subfolders = subfolders([subfolders.isdir] & ~ismember({subfolders.name}, {'.', '..'}));

% Initialize a structure to store average intensities
avg_intensities = struct();

for i = 1:numel(subfolders)
    fpath = fullfile(root, subfolders(i).name, "tail_movies", "rot", region);
    if ~isfolder(fpath)
        continue;
    end
    
    fileout = fullfile(fpath, strcat(tag, "_avg_intensities.mat"));
    if isfile(fileout)
        disp(['File already exists: ', fileout]);
        % continue;
    end

    % List all shards with the specified tag
    shards = dir(fullfile(fpath, strcat(base, "*", tag, ".tif")));
    % Loop through each shard and calculate the average intensity over time
    all_intensities = []; % Initialize an array to store all intensities
    for j = 1:numel(shards)
        shard_path = fullfile(shards(j).folder, shards(j).name);
        video = Movie(shard_path).stack;
        avg_intensity = squeeze(mean(video, [1, 2], "omitmissing")); % Average over height and width
        
        % ONLY FOR DF
        avg_intensity = [nan; avg_intensity];

        % Store the average intensity in the structure
        % Ensure the field name starts with a valid character
        field_name = matlab.lang.makeValidName(shards(j).name);
        avg_intensities.(field_name) = avg_intensity;

        % Append the intensity values to the all_intensities array
        all_intensities = [all_intensities; avg_intensity];

        clear video avg_intensity
    end

    % Store concatenated intensity values for all shards
    avg_intensities.all = all_intensities;

    % Save the average intensities to a .mat file
    save(fileout, "avg_intensities");
end




%% heatmap of tank occupancy - singletank
basename = 'W:\groups\scratch\gfriedri\processed-data\250114_TC_Appetitive_Conditioning\2024_12_31\Setup1\Summary\Summary_tank3_CS';
cs = {'+Ala','+His','-Arg'};
intervals = {'pre','CS','US'};
binsize = 8;
figure;
nrow = numel(cs);
ncol = numel(intervals);

day = 2;
trials = 9*(day-1)+[1:9];

cfg = PlotConfig('theme','light');

tanklimits = [0 0];
for i_cs = 1:nrow
    load([basename,cs{i_cs},'.mat'])
    tanklimits(1) = max([tanklimits(1), max(X,[],'all')]);
    tanklimits(2) = max([tanklimits(2), max(Y,[],'all')]);
end

A = [];
n = 0;
for i_cs = 1:nrow
    load([basename,cs{i_cs},'.mat'])

    t_CS = 3600;
    t_US = t_CS + ceil(mean(diff(events(:,1:2),[],2)));
    T = 5500;
    
    for i_int = 1:ncol
        n = n+1;
        subplot(nrow,ncol,n)

        switch intervals{i_int}
            case 'pre'
                intv = 1:t_CS;
            case 'CS'
                intv = t_CS:t_US;
            case 'US'
                intv = t_US:T;
        end
        
        myx = X(trials,intv);
        myy = Y(trials,intv);
        xEdges = 0:binsize:tanklimits(1)*1.1;
        yEdges = 0:binsize:tanklimits(2)*1.1;
        a = plotHeatmapAndIsoclines2(myx(:),myy(:),xEdges,yEdges,1,0,0);
        imagesc(a./sum(a,"all"));
        A(:,:,n) = a./sum(a,"all");
        

        title(intervals{i_int})
        ylabel(cs{i_cs}); yticks([])
        xlabel(''); xticks([])
        colormap(flipud(gray))
        set(gca, 'color', cfg.bgcol, 'XColor',cfg.axcol, 'YColor',cfg.axcol, 'ZColor',cfg.axcol);
        % clim([0 0.1])
        colorbar
        axis equal tight
        % axis off
        box off
    end
end
set(gcf, 'color', cfg.bgcol);


%% BEHAVIOR MOVIE PREPROCESSING PIPELINE (with parallelization)
comp_mode = 'fiji';

rootpath = 'W:\groups\scratch\gfriedri\processed-data\250129_TC_invivoCaIMG_odorexp004_005';
moviepath = 'tail_movies';

cd(rootpath)

files = dir('TC_*');
c = {files.isdir}';
c = cellfun(@(x) logical(x),c);
files(~c) = [];
files = {files.name}';

files(1:4) = [];

files = files(10:floor(numel(files)))

for i = 1:numel(files)
    subjectID = files{i};

    if ~isfolder(fullfiletol(rootpath,subjectID,moviepath)), continue; end
    
    cd(fullfiletol(rootpath,subjectID,moviepath))
    if ~isfolder('oe4raw'), continue; end
    if isfolder('rot\Tail_vals'), continue; end % already done

    disp(['Processing subject ',subjectID,' (',num2str(i),' of ',num2str(numel(files)),')'])
    
    processSubject(subjectID,comp_mode);

    clear ang rois proj p
end

function processSubject(subjectID,comp_mode)
ref_shard = 'oe4raw\0000.avi';

if isfile('crop_coords.mat')
    load('crop_coords.mat','proj');
    ang = proj.ang;
    rois = proj.crops;
end

if ~exist('ang','var') || isempty(ang)
    ang = findRotationAngle(VideoReader(ref_shard));
    proj = CropProject(); proj.ang = ang;
    save('crop_coords.mat','proj','-mat');
end
if ~exist('rois','var') || isempty(rois)
    proj.set_rois(ref_shard,ang);        % name each ROI interactively
    rois = proj.crops;
    save('crop_coords.mat','proj','-mat');
end

switch comp_mode
    case 'none'
        disp('no image operations')
    case 'ffmpeg'
        p = ffmpegcomp();
    case 'fiji'
        p = fijicomp();
    case 'all'
        p = ffmpegcomp();
        p = fijicomp();
    otherwise
        error('unknown comp_mode')
end

function p = ffmpegcomp()
    p = Behavior2pPreprocessing();
    tic; outfiles = p.cut_avis_ffmpeg('oe4raw', 120, pwd); toc
    tic; outfiles = p.rotate_avis_ffmpeg('*.avi',-ang,'rot','r'); toc % flip angle (ffmpeg adapter)
end

function p = fijicomp()
    p = Behavior2pPreprocessing();
    p.run_fiji_batch(subjectID, rois);
end
end

%% (DEPRECATED) BEHAVIOR MOVIE PREPROCESSING PIPELINE
proj = CropProject('my_project');

ref_shard = 'raw/TC_230506_TC0003_230502beh2b2_sxpDp_odorexp004_RPB3144501500AG-0000.avi';
ang = findRotationAngle(VideoReader(ref_shard));
proj.set_rois(ref_shard,ang);        % name each ROI interactively

sh = dir('raw/*.avi');
sh = fullfile({sh.folder},{sh.name});
proj.crop_shards(sh);                          % writes into my_project/<name>/

proj.register_op('mean', MeanIntensityOp());
proj.register_op('binarize', BinarizeLargeObjectOp());

proj.run_op('mean','head');                    % by name
proj.run_op('ledp','led');                     % by name
proj.run_op_all('mean');                       % all named crops


%% UNIT TUNING STABILITY ACROSS REPS - EMBEDDING-BASED METRIC
[hf, out] = plotUnitTuningFigure(v,'pca');

p = out{1}
[N, nDims, nReps, nRefs] = size(p.embedding);

% stimulus labels
[~, ~, labs] = ModeSelector(v).extract;
labs = unique(labs{1});

avgd = squeeze(mean(p.d,2,'omitmissing')); % [N x refs]

figure;
for i_ref = 1:nRefs
    thisavgd = avgd(:,i_ref); % [N x 1]
    thisgammas = p.gammas(:,i_ref); % [N x 1]

    stimcols = unique(p.cols(:,:,1),'rows');
    nstims = height(stimcols);
    favstim = zeros(N,1); % classes
    for i = 1:nstims
        idx = ismember(p.cols(:,:,1),stimcols(i,:),'rows'); % fav stim on rep of ref
        favstim(idx) = i;
    end

    % get distribution means
    thismeans = zeros(nstims,1);
    for i = 1:nstims
        thismeans(i) = mean(thisavgd(favstim==i),1,'omitmissing');
    end

    % plotting 
    subplot(1,nRefs,i_ref)

    % x coords reflect class (favorite stimulus) [N x 1]
    x = favstim + randn(N,1)*.2;
    
    % gamma is selectivity of tuning
    g = thisgammas;

    % y coords is the average distance traveled across reps in the
    % embedding space (another measure of unit tuning stability) <-- # TODO
    % : correlate this with the tuning stability metric
    y = thisavgd;

    % scatter plot
    scatter(x,y,15,'b','filled','o','AlphaData',g,'MarkerFaceAlpha','flat');
    hold on
    for i = 1:nstims
        line(i+[-.4 .4], repelem(thismeans(i),1,2),'Color','r','LineWidth',4);
    end

    % labels
    xticks(1:nstims); xticklabels(labs)
    ylabel('average inter-rep tuning distance (embedding)')
    set(gca, 'color', cfg.bgcol, 'XColor',cfg.axcol, 'YColor',cfg.axcol, 'ZColor',cfg.axcol);

end
set(gcf, 'color', cfg.bgcol); 




%% DATA FILTER SETTINGS
v.dataFilter.mode_name = 'native_units';
v.dataFilter.mode_OI = 'all';
v.dataFilter.mode_file = '';
v.dataFilter.mode_method = 'mode_values';
% v.dataFilter.mode_params.nfactors = 15;

v.dataFilter.subjectGroup = 'trained';
v.dataFilter.interval = [1 20];
v.dataFilter.repetitions = 1:5;
v.dataFilter.stims_allowed = 'all stimuli';


%% CELL-LEVEL TUNING STABILITY ACROSS REPS

metric = 'correlation';

tc = v.plotUnitActivityMetricHead('plotType', 'none', ...
                        'method', 'tuning curves', ...
                        'n_equals', 'cells', ...
                        'do_normalize', false); % cell, each [units x stims x reps]

tc = cell2mat(tc);
[nUnits, nstims, nReps] = size(tc);

C = zeros(nReps, nReps,nUnits);
Cvals = zeros(nUnits,1);
for i = 1:nUnits
    thisunit = squeeze(tc(i,:,:)); % [nStims x nReps]
    C(:,:,i) = 1 - squareform(pdist(thisunit',metric));
    Cvals(i) = 1 - mean(pdist(thisunit',metric),'all','omitmissing');
end

figure;

subplot(131)
histogram(Cvals,'FaceColor','k')
hold on
line([.5,.5],[0 300],'Color','r','LineStyle','--','LineWidth',2)
set(gca, 'color', cfg.bgcol, 'XColor',cfg.axcol, 'YColor',cfg.axcol, 'ZColor',cfg.axcol);
axis square
box off
xlabel(['avg inter-rep ',metric])

subplot(132)
imagesc(mean(C,3,'omitmissing')); axis square
a = colorbar('Color',cfg.axcol);
a.Label.String = metric;
a.Label.FontSize= gca().FontSize;
title('all units or modes')

subplot(133)
idx = Cvals>.5;
imagesc(mean(C(:,:,idx),3,'omitmissing')); axis square
a = colorbar('Color',cfg.axcol);
a.Label.String = metric;
a.Label.FontSize= gca().FontSize;
title(['avg inter-rep',metric,' >50%'])

set(gcf, 'color', cfg.bgcol);
set(gcf,'position',[1 1 1000 500])


%% save spike probabilities
folder = 'traces\raw';
if ~exist('a','var'); a = experiment; end

% save traces for cascade (pwd = cascade folder)
for i = 1:numel(a.traces)
    disp(['fish #',num2str(i)])

    loc = a.traces{i}.subject_locations;
    
    fname = ['traceslight.mat'];
    FileIn = fullfiletol(loc.subject_datapath,folder,fname);
    dFoverF = load(FileIn).traces.dFoverF;
    dF_traces = transpose(ActivityTraces.format(dFoverF));

    FileOut = [loc.subject_ID,'.mat'];
    save(FileOut,'dF_traces')
end

% RUN PYTHON BATCH SCRIPT

% read cascade results and save to traces and experiment files
for i = 1:numel(a.traces)
    disp(['fish #',num2str(i)])

    loc = a.traces{i}.subject_locations;

    FileIn = ['predictions_',loc.subject_ID,'.mat'];
    spike_prob = load(FileIn).spike_prob;

    a.traces{i}.pSpike = ActivityTraces.format(spike_prob',35);

    fname = ['traceslight.mat'];
    FileOut = fullfiletol(loc.subject_datapath,folder,fname);
    a.traces{i}.save(FileOut,'light',true);
end

cd ..

disp('Saving Experiment object')
a.name = "odorexp004_manICraw_150726";
save(a.name,'a','-v7.3')

disp('Saving back-compatible experiment file')
exp_name = char(a.name);
s.experiment = a.convert2BackwardCompatibleStruct;
s.experiment.name = exp_name;
robust_io('save',['exp_',exp_name,'.mat'],s,'-mat','-v7.3')

disp('DONE.')


%% extract calcium traces from all
tracesfolder = fullfiletol('traces\manICliberal');

for i=1:numel(files)
cd(fullfiletol(drive,datafolder))
cd(files{i})
if ~isfolder('OFreg_stacks_clahe2raw_IC'); continue; end
p = Preprocessing;
p.autosave = true;
load('fish1.mat')
fish1.locations = fish1.locations.setDrive(drive);
fish1.locations = fish1.locations.setDataFolder(datafolder);
p.sj = fish1; clear fish1
src = p.sj.locations.rawtrials_opticflowwarp_fromhisteq_corrected_noIC;
p = p.updateSubject(src);
if ~isfolder(tracesfolder);mkdir(tracesfolder);end
p = p.extractCalciumTraces(tracesfolder,true);

close all
end


%% (FOR JULIAN) CORRELATION OF FIRST VS LAST STIMULUS RESPONSE PER CELL ACROSS FISH
nfish = numel(experiment.series);
nstims = 6;
nblocks = 5;
ycorr = zeros(nstims,nfish);
for i_fish = 1:nfish
    data = experiment.series{i_fish}.data;
    fs = data.meta.framerate;
    FindTopUnits
    cellresponse = cellresponse(:,2:34);
    m = zeros(height(cellresponse),nstims,nblocks);
    for i = 1:nblocks
        m(:,:,i) = cellresponse(:,(i-1)*nstims+[1:nstims]);
    end
    m = permute(m,[1,3,2]);
    % y = [m(:,1,:) , diff(m(:,[1,end],:),[],2)];
    y = m(:,[1,end],:);
    figure
    for i = 1:nstims
        scatter(y(:,1,i),y(:,2,i)); hold on
    end
    title(num2str(i_fish))
    for i = 1:nstims
        thiscorr = corrcoef(y(:,1,i),y(:,2,i));
        ycorr(i,i_fish) = thiscorr(2);
    end
end

figure; 
subplot(121); imagesc(ycorr); colorbar
title('corrcoef of last response to first response intensity per cell')
xlabel('fish #')
ylabel('stimulus')
subplot(122); histogram(ycorr,15);
ylabel('hist')
xlabel('corr coef')
