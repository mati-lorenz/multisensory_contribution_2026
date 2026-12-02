% Script to plot Fig. 3C (calcium traces, old experimental design) of
% Zanchi et al. (2026) Multisensory contribution to texture discrimination
% in head-fixed mice
%
% HIERARCHICAL VERSION (reviewer comment 8: mice as the unit of biological replication).
% Same pooling, trial shuffles and figures as c_trace_old_design.m. With stats_to_use =
% 'hierarchical' (default) or 'hier_threshold':
%   - population means (No-go, Go, Go - No-go) = mean over mice of the mouse means
%     (hb.weighting = 'mouse'; 'cell' weighs cells equally, as in the submitted figure);
%   - error bands = 95% hierarchical-bootstrap CI, resampling mice -> sessions -> cells
%     (hb.levels = 2: mice -> cells);
%   - Go - No-go significance per frame (two-tailed), then BH-FDR 'dep' over t >= 0 as submitted:
%       'hierarchical'   p = 2 min(P*(D* <= 0), P*(D* >= 0)), D* = M* - N*: M* = population mean
%                        difference of a bootstrap resample, N* = population mean of trial-shuffled
%                        differences of the same resampled cells (one random shuffle x frame per drawn
%                        cell; frames pooled as in the submitted null);
%       'hier_threshold' observed mean difference against the distribution of N*;
%   - difference panel: single-mouse lines, mean with CI, hierarchical null (green band: 2.5th-97.5th
%     percentile of N*).
% stats_to_use = 'permutation' or 'ttest' reproduces the submitted statistics.
% Raster and lick histograms are unchanged.
% Requires hier_boot.m (tools folder) on the path.

clear all; close all; clc;

% [locscript, ~, ~]   = fileparts(mfilename('fullpath'));
locscript = 'C:\Users\User\Documents\GitHub\multisensory_contribution_2026\1_code';
tmp_params.mainPath     = fullfile(locscript, '..');
tmp_params.dataPath     = fullfile(tmp_params.mainPath,"0_data","external");
tmp_params.neuralPath   = fullfile(tmp_params.dataPath,'citeON_Results');
tmp_params.behaviorPath = fullfile(tmp_params.dataPath,'Behavior_Data');
% params.resultsPath  = fullfile(params.mainPath,'2_results');
tmp_params.resultsPath  = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\2_results';
tmp_params.plotsPath    = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\plots\';

RESULTS_FILE = fullfile(tmp_params.resultsPath, 'old_design_results.mat');
load(RESULTS_FILE);

% load() overwrites params with the one saved in the results file: restore the paths defined above
fnames = fieldnames(tmp_params);
for idx = find(contains(fnames,'Path'))'
    params.(fnames{idx}) = tmp_params.(fnames{idx});
end

if isfolder(fullfile(locscript, 'tools')), addpath(genpath(fullfile(locscript, 'tools'))); end
assert(exist('hier_boot', 'file') == 2 && exist('lme_intercept', 'file') == 2 && exist('plot_window_bars', 'file') == 2, ...
    'hier_boot.m, lme_intercept.m and plot_window_bars.m must be on the MATLAB path (tools folder).');

%% ---------------- statistics settings (hierarchical version) ----------------
stats_to_use = 'hierarchical';    % 'hierarchical' (default) | 'hier_threshold' | submitted: 'permutation' | 'ttest'
hb.B         = 20000;             % bootstrap resamples (smallest p = 1/(B+1): must be below the BY-FDR threshold of a single frame, ~6e-5)
hb.weighting = 'mouse';           % 'mouse': mice weigh equally (default) | 'cell': cells weigh equally (as submitted)
hb.levels    = 2;                 % 3: mice -> sessions -> cells (default) | 2: mice -> cells
hb.seed      = 0;                 % random seed (condition k uses hb.seed + k)
nullFramesTr = [];                % frames of the shuffled differences used as null; [] = all frames (as submitted)
barWin       = 'medianRT';               % bar plot window: [t0 t1] s from stimulus onset (stimulus window), or 'medianRT':
                                          % from stimulus onset to the median RT of each mouse in that condition
barRTfallback =   'error';               % 'medianRT', mouse without RTs: 'error' (stop) | 'condition' (condition median, with a warning)
lmeOpts.formula  = 'y ~ 1 + (1|mouse)';   % LME, cells = samples, random intercept per mouse ('+ (1|mouse:session)' adds sessions)
lmeOpts.dfMethod = 'satterthwaite';       % intercept test df: 'satterthwaite' (~ nMice - 1) | 'residual' (nCells - 1: cells as independent replicates)
lmeOpts.tail     = 'both';                % Go - No-go: two-sided
if isnumeric(barWin), barWinLabel = sprintf('%.2g-%.2g s', barWin); else, barWinLabel = '0 s to median RT (per mouse)'; end
% ------------------------------------------------------------------------------
useHB = any(strcmp(stats_to_use, {'hierarchical', 'hier_threshold'}));
assert(useHB || any(strcmp(stats_to_use, {'permutation', 'ttest'})), 'Unknown stats_to_use: %s', stats_to_use);
if useHB
    outSuffix = sprintf('_%s_%sW_%dlev', stats_to_use, hb.weighting, hb.levels);
else
    outSuffix = ['_' stats_to_use];
end

%% PLOT NEURAL RESULTS

%% Pooling neural resutls across sessions
rng(1)
clear pooled_i_sr pooled_i_rc experimental_groups

pooled_i_sr = [];
pooled_i_rc = [];
pooled_ii = [];

pooled_calcium_traces = [];
pooledRTs = [];
experimental_groups = {'pre','expertWithWhiskers','trim',{'fan','expertWithWhiskersfan'},'trimfan','trimmmz'}; % Experimental conditions that we want to pool and plot
plot_labels = {'Pre-eW', 'eW', 'eWTrim', 'eW + fan ipsi','eWTrim + fan ipsi', 'eWTrim + mmz'};

for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    pooled_i_sr.(groupLabel) = [];
    pooled_i_sr_fixedLick.(groupLabel) = [];
    pooled_i_sr_L_licks.(groupLabel) = [];
    pooled_i_sr_H_licks.(groupLabel) = [];
    pooled_i_rc.(groupLabel) = [];
    pooled_ii.(groupLabel) = [];
    i_sr_session.(groupLabel) = [];
    i_sr_fixedLick_session.(groupLabel) = [];
    i_sr_L_licks_session.(groupLabel) = [];
    i_sr_H_licks_session.(groupLabel) = [];

    i_rc_session.(groupLabel) = [];
    ii_session.(groupLabel) = [];

    pooled_calcium_traces.(groupLabel).PSTH.S0 = [];
    pooled_calcium_traces.(groupLabel).PSTH.S1 = [];
    pooled_calcium_traces.(groupLabel).PSTH.S0Sh = [];
    pooled_calcium_traces.(groupLabel).PSTH.S1Sh = [];
    pooled_aid.(groupLabel) = strings(0,1);   % mouse of each pooled cell
    pooled_sid.(groupLabel) = strings(0,1);   % session of each pooled cell
    BP_condition.(groupLabel) = [];
    pooledRTs_condition.(groupLabel) = [];
    pooled_rtVal.(groupLabel) = [];            % RTs of the condition (s from stimulus onset)
    pooled_rtMouse.(groupLabel) = strings(0,1); % mouse of each RT
    nLicksStim_condition.(groupLabel) = [];
    nLicksPost_condition.(groupLabel) = [];
    stim_per_trial.(groupLabel) = [];
end

n_shuffles = 35;
% pool information results within condition (pool neurons)
subjects = fieldnames(calcium_traces);
%subjects = subjects(4:end);
for subj = 1:numel(subjects)
    subjLab = subjects{subj};
    sessions_subj =  fieldnames(calcium_traces.(subjLab));
    for sess = 1:numel(sessions_subj)
        sessLab = sessions_subj{sess};
        if strcmp(sessLab,'sess20240813_trim2'); continue; end

        if isfield(sessInfo.(subjLab).(sessLab),'condition')
            expCondition = sessInfo.(subjLab).(sessLab).condition;
            if sum(strcmp([experimental_groups{:}],expCondition)) > 0
                if strcmp(expCondition,'expertWithWhiskersfan')
                    expCondition = 'fan';
                end
                disp(expCondition)
                disp(datetime('now','TimeZone','local','Format','HH:mm:ss.SSS'))

                s0idx = calcium_traces.(subjLab).(sessLab).idx.S0;
                s1idx = calcium_traces.(subjLab).(sessLab).idx.S1;

                tmpPSTH_S0 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s0idx),3);
                pooled_calcium_traces.(expCondition).PSTH.S0 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S0,tmpPSTH_S0);
                tmpPSTH_S1 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s1idx),3);
                pooled_calcium_traces.(expCondition).PSTH.S1 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S1,tmpPSTH_S1);

                nCellsSess = size(tmpPSTH_S0, 1);
                pooled_aid.(expCondition) = [pooled_aid.(expCondition); repmat(string(subjLab), nCellsSess, 1)];
                pooled_sid.(expCondition) = [pooled_sid.(expCondition); repmat(string(subjLab) + "/" + string(sessLab), nCellsSess, 1)];

                tmpPSTH_S0Sh = zeros(size(tmpPSTH_S0,1), size(tmpPSTH_S0,2), n_shuffles);
                tmpPSTH_S1Sh = zeros(size(tmpPSTH_S1,1), size(tmpPSTH_S1,2), n_shuffles);
                all_indices = [squeeze(s0idx); squeeze(s1idx)];
                all_shuffled_indices = arrayfun(@(x) randperm(length(all_indices)), 1:n_shuffles, 'UniformOutput', false);
                dff0 = calcium_traces.(subjLab).(sessLab).dF_F0;

                for is =1:n_shuffles
                    all_shuffled = all_shuffled_indices{is}; %randperm(length(all_indices));
                    s0idxsh = all_shuffled(1:length(s0idx));
                    s1idxsh = all_shuffled(length(s0idx)+1:end);
                    tmpPSTH_S0Sh(:,:,is) = mean(dff0(:,:,s0idxsh),3);
                    tmpPSTH_S1Sh(:,:,is) = mean(dff0(:,:,s1idxsh),3);
                end

                pooled_calcium_traces.(expCondition).PSTH.S0Sh = cat(1,pooled_calcium_traces.(expCondition).PSTH.S0Sh,tmpPSTH_S0Sh);
                pooled_calcium_traces.(expCondition).PSTH.S1Sh = cat(1,pooled_calcium_traces.(expCondition).PSTH.S1Sh,tmpPSTH_S1Sh);


                if params.remBaselineTrials
                    BP_condition.(expCondition) = [BP_condition.(expCondition), sessInfo.(subjLab).(sessLab).performanceNoBaseline];
                else
                    BP_condition.(expCondition) = [BP_condition.(expCondition), sessInfo.(subjLab).(sessLab).performance];
                end

                pooledRTs = [pooledRTs, sessInfo.(subjLab).(sessLab).RTs'];
                pooledRTs_condition.(expCondition) = [pooledRTs_condition.(expCondition), sessInfo.(subjLab).(sessLab).RTs'];
                rts = sessInfo.(subjLab).(sessLab).RTs(:);
                pooled_rtVal.(expCondition)   = [pooled_rtVal.(expCondition); rts];
                pooled_rtMouse.(expCondition) = [pooled_rtMouse.(expCondition); repmat(string(subjLab), numel(rts), 1)];
                nLicksStim_condition.(expCondition) = [ ...
                    nLicksStim_condition.(expCondition), ...
                    sessInfo.(subjLab).(sessLab).nLicksStim'];

                nLicksPost_condition.(expCondition) = [ ...
                    nLicksPost_condition.(expCondition), ...
                    sessInfo.(subjLab).(sessLab).nLicksPost'];

                stim_per_trial.(expCondition) = [ ...
                    stim_per_trial.(expCondition), ...
                    sessInfo.(subjLab).(sessLab).S'];
            end
        end
    end
end



%% Plot Neural Results - Conditional PSTHs (Tight Layout + Shared Y-Axis + Clean Y-Labels)

% Parameters
% xLimits = [.5,3.1]; % seconds
TW_start = 1.5;
stim_start_frame = floor(params.tFrames * TW_start / params.trial_duration);
time_axe = params.times;

TW_start = 0;
TW_end = 1.5;
stim_start_frame = stim_start_frame - 1.5;
time_axe = time_axe - 1.5;
xLimits = [-.1, 1.6];
% Colors
color_S0   = [0.8 0.1 0.1];   % red
color_S1   = [0.1 0.2 0.9];   % blue
color_stim = [0.5 0.5 0.5];   % gray
color_resp = [0.2 0.7 0.2];   % green
lineWidth  = 2;

experimental_groups = {'expertWithWhiskers','trim',{'fan','expertWithWhiskersfan'},'trimfan','trimmmz'}; % Experimental conditions that we want to pool and plot
plot_labels = {'eW', 'eWTrim', 'eW + fan ipsi','eWTrim + fan ipsi', 'eWTrim + mmz'};

% Mouse colours, consistent across conditions
allMice = strings(0,1);
for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl), gl = gl{1}; end
    allMice = [allMice; pooled_aid.(gl)]; %#ok<AGROW>
end
allMice   = unique(allMice, 'stable');
mouseCols = 0.75*lines(numel(allMice)) + 0.25;

% Figure and layout
figPSTH_andDiff = figure('Color', 'w', 'Position', [16,71,1227,600]);
t = tiledlayout(2, numel(experimental_groups), 'TileSpacing', 'compact', 'Padding', 'compact');

% Compute y-axis limits
ymin = inf; ymax = -inf;
yminDiff = inf; ymaxDiff = -inf;

for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel); groupLabel = groupLabel{1}; end

    S0 = pooled_calcium_traces.(groupLabel).PSTH.S0*100;
    S1 = pooled_calcium_traces.(groupLabel).PSTH.S1*100;
    diffTr = S1 - S0;

    tmpMeanAll = [mean(S0,1); mean(S1,1)];
    tmpDiffMean = mean(diffTr,1);

    ymin = min([ymin, min(tmpMeanAll(:))]);
    ymax = max([ymax, max(tmpMeanAll(:))]);

    yminDiff = min([yminDiff, min(tmpDiffMean(:))]);
    ymaxDiff = max([ymaxDiff, max(tmpDiffMean(:))]);
end

yRange     = [-3, 10];
yRangeDiff = [-5, 3];  % Fixed top

% Store axes for linking
axPSTH = gobjects(1, numel(experimental_groups));
axDiff = gobjects(1, numel(experimental_groups));
hSigDiff = gobjects(1, numel(experimental_groups));
trStats = struct();
mask  = (time_axe >= 0);   % BH-FDR over post-stimulus window
q_fdr = 0.05;

% Plotting
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel); groupLabel = groupLabel{1}; end

    medianRT = prctile(pooledRTs_condition.(groupLabel), 50);
    TW_end = TW_start + medianRT;

    % --- Difference Panel ---

    S0 = pooled_calcium_traces.(groupLabel).PSTH.S0*100;
    S1 = pooled_calcium_traces.(groupLabel).PSTH.S1*100;
    S0Sh = pooled_calcium_traces.(groupLabel).PSTH.S0Sh*100;
    S1Sh = pooled_calcium_traces.(groupLabel).PSTH.S1Sh*100;
    diffSh = S1Sh - S0Sh;
    aid = pooled_aid.(groupLabel); sid = pooled_sid.(groupLabel);
    nMice = numel(unique(aid)); nSess = numel(unique(sid)); nCells = size(S0,1);
    if isempty(nullFramesTr), frTr = 1:size(diffSh,2); else, frTr = nullFramesTr; end

    switch stats_to_use
        case {'hierarchical', 'hier_threshold'}
            Zd   = reshape(diffSh(:, frTr, :), nCells, []);       % per-cell null: frames x shuffles
            opts = hb; opts.tail = 'both'; opts.seed = hb.seed + expIdx;
            hbo  = hier_boot({S1 - S0, S0, S1}, {Zd, [], []}, aid, sid, opts);
            clear Zd
            mDiff = hbo(1).M; ciDiff = hbo(1).ci;
            mS0 = hbo(2).M; ebS0 = [hbo(2).ci(2,:) - mS0; mS0 - hbo(2).ci(1,:)];   % 95% bootstrap CI
            mS1 = hbo(3).M; ebS1 = [hbo(3).ci(2,:) - mS1; mS1 - hbo(3).ci(1,:)];
            mouseDiff = hbo(1).mouseMean; mice = hbo(1).mice;
            nullBand  = hbo(1).nullBand;                                              % [2.5; 97.5] percentile of N*
            if strcmp(stats_to_use, 'hierarchical'), p_diff = hbo(1).p; else, p_diff = hbo(1).p_thr; end
            trStats(expIdx).h3   = fdrMask(hbo(1).p,     mask, q_fdr);
            trStats(expIdx).hthr = fdrMask(hbo(1).p_thr, mask, q_fdr);
            trStats(expIdx).p3 = hbo(1).p; trStats(expIdx).pthr = hbo(1).p_thr; trStats(expIdx).ci = ciDiff;
        otherwise
            % submitted computation: mean and SEM over cells
            mS0 = mean(S0,1); semS0 = std(S0)/sqrt(size(S0,1)); ebS0 = 1.96*semS0;
            mS1 = mean(S1,1); semS1 = std(S1)/sqrt(size(S1,1)); ebS1 = 1.96*semS1;
            mDiff = mS1-mS0; semDiff = std(S1-S0)/sqrt(size(S0,1)); ciDiff = [];
            [mice, ~, ai] = unique(aid, 'stable');
            mouseDiff = zeros(numel(mice), numel(mDiff));
            for a = 1:numel(mice), mouseDiff(a,:) = mean(S1(ai==a,:) - S0(ai==a,:), 1); end
            meanDiffSh = squeeze(mean(diffSh,1));
            switch stats_to_use
                case 'ttest'
                    nTime = size(S0,2);
                    p_diff = nan(1, nTime);
                    for tt = 1:nTime
                        [~, p] = ttest(S1(:,tt), S0(:,tt)); % two-tailed paired ttest
                        p_diff(tt) = p;
                    end
                case 'permutation'
                    N_null   = numel(meanDiffSh(:));
                    p_diff = 2*min([(sum(mDiff<meanDiffSh(:))+1)/(N_null + 1); (sum(mDiff>=meanDiffSh(:))+1)/(N_null + 1)]);
            end
            nullBand = [prctile(meanDiffSh(:),2.5); prctile(meanDiffSh(:),97.5)];
    end
    trStats(expIdx).gl = groupLabel; trStats(expIdx).mDiff = mDiff; trStats(expIdx).mouseDiff = mouseDiff;
    trStats(expIdx).mice = mice; trStats(expIdx).nullBand = nullBand;
    trStats(expIdx).nMice = nMice; trStats(expIdx).nSess = nSess; trStats(expIdx).nCells = nCells;
    [trStats(expIdx).winDiff, trStats(expIdx).barWinTbl] = cell_window_mean(S1 - S0, aid, time_axe, barWin, ...
        pooled_rtVal.(groupLabel), pooled_rtMouse.(groupLabel), barRTfallback, plot_labels{expIdx});   % per-cell Go - No-go, bar window
    trStats(expIdx).aid = aid; trStats(expIdx).sid = sid;

    % BH-FDR over post-stimulus window only
    h_diff = fdrMask(p_diff, mask, q_fdr);
    sigPts = h_diff;
    trStats(expIdx).sig = sigPts;

    % --- PSTH Panel ---
    axPSTH(expIdx) = nexttile(expIdx); hold on;

    h1 = shadedErrorBar(time_axe, mS0, ebS0, 'LineProps', {'Color', color_S0, 'LineWidth', lineWidth},'PatchSaturation',0.3);
    h2 = shadedErrorBar(time_axe, mS1, ebS1, 'LineProps', {'Color', color_S1, 'LineWidth', lineWidth},'PatchSaturation',0.3);
    plot(time_axe(sigPts), 3*ones(1,nnz(sigPts)), 'ko', 'MarkerSize',4, 'MarkerFaceColor','k');


    x1 = xline(TW_start, '--', 'Color', color_stim, 'LineWidth', 1.5);
    x2 = xline(TW_end, '--', 'Color', color_resp, 'LineWidth', 1.5);
    xline(1.5, '--', 'Color', color_stim, 'LineWidth', 1.5);
    xline(3, '--', 'Color', color_stim, 'LineWidth', 1.5);
    yline(0, 'k--');

    xlabel('Time [s]');
    if expIdx == 1
        ylabel('\DeltaF/F_0 [%]');
    else
        set(gca, 'YTickLabel', []);
    end
    title(sprintf('%s, %d mice, %d cells', plot_labels{expIdx}, nMice, nCells));
    xlim(xLimits); %ylim(yRange);
    set(gca, 'FontSize', 11); box off;

    if expIdx == 1
        legend([h1.mainLine, h2.mainLine, x1, x2], ...
            'No-go', 'Go', 'Stimulus Onset', 'Median RT', ...
            'Location', 'best', 'FontSize', 9);
    end
    axDiff(expIdx) = nexttile(expIdx + numel(experimental_groups)); hold on;

    f = [1 2 3 4];
    v = [time_axe(1) nullBand(1); time_axe(end) nullBand(1); time_axe(end) nullBand(2); time_axe(1) nullBand(2)];
    hNull = patch('Faces',f,'Vertices',v,'FaceColor',[25, 204, 22]/255,'FaceAlpha',0.2);

    if isempty(ciDiff)
        hMean = plot(time_axe, mDiff, 'Color', 'k', 'LineWidth', lineWidth);
    else
        hm = shadedErrorBar(time_axe, mDiff, [ciDiff(2,:) - mDiff; mDiff - ciDiff(1,:)], ...
            'LineProps', {'Color', 'k', 'LineWidth', lineWidth}, 'PatchSaturation', 0.15);
        hMean = hm.mainLine;
    end
    for a = 1:size(mouseDiff,1)      % single-mouse lines
        plot(time_axe, mouseDiff(a,:), 'Color', mouseCols(strcmp(allMice, mice(a)),:), 'LineWidth', 0.8);
    end
    uistack(hMean, 'top');

    if sum(sigPts)
        hSigDiff(expIdx) = plot(time_axe(sigPts), 2.5 * ones(1, sum(sigPts)), 'ko', ...
            'MarkerSize', 4, 'MarkerFaceColor', 'k');
    end

    xline(TW_start, '--', 'Color', color_stim, 'LineWidth', 1.5);
    xline(TW_end, '--', 'Color', color_resp, 'LineWidth', 1.5);
    xline(1.5, '--', 'Color', color_stim, 'LineWidth', 1.5);
    yline(0, 'k--');

    xlabel('Time [s]');
    if expIdx == 1
        ylabel('Go - No-go  [%]');
    else
        set(gca, 'YTickLabel', []);
    end
    title(sprintf('\\DeltaF/F_0 diff, %d sess., %d cells', nSess, nCells));
    xlim(xLimits); %ylim(yRangeDiff);
    set(gca, 'FontSize', 11); box off;

    if expIdx == numel(experimental_groups)
        hMouse = gobjects(1, numel(allMice));
        for a = 1:numel(allMice)
            hMouse(a) = plot(NaN, NaN, 'Color', mouseCols(a,:), 'LineWidth', 1.5);
        end
        lgd = legend([hMean, hNull, hMouse], ...
            [{'Mean', 'Null 2.5th-97.5th pct.'}, cellstr(strrep(allMice, 'subject', 'mouse '))'], 'FontSize', 9);
        try, lgd.Layout.Tile = 'east'; catch, lgd.Location = 'eastoutside'; end
    end
end

% Link axes across each row
linkaxes(axPSTH, 'y');
% difference row: common limits covering the single-mouse lines, markers just below the top
ylD = cell2mat(get(axDiff, 'YLim'));
ylD = [min(ylD(:,1)), max(ylD(:,2))]; ylD(2) = ylD(2) + 0.1*diff(ylD);
set(axDiff, 'YLim', ylD);
linkaxes(axDiff, 'y');
for expIdx = 1:numel(experimental_groups)
    try
        if ~isempty(hSigDiff(expIdx).XData)
            hSigDiff(expIdx).YData = (ylD(2) - 0.05*diff(ylD)) * ones(size(hSigDiff(expIdx).XData));
        end
    catch
    end
end

% Overall title
plot_filename = [params.plotsPath, 'traces_old_design', outSuffix];
print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

%% Bar plot: Go - No-go averaged over the bar window, one dot per mouse, LME with cells as samples
% bars = mean of mouse means +- SEM across mice (plot_window_bars opts.errorbar); dots = mouse means; label = LME intercept test
nG = numel(experimental_groups);
lmeTbl = table(); stB = struct([]);
for expIdx = 1:nG
    s = trStats(expIdx);
    o = lmeOpts; o.labels = {'Go - No-go'}; o.group = plot_labels{expIdx};
    [st1, tb] = lme_intercept(s.winDiff, s.aid, s.sid, o);
    trStats(expIdx).lme = st1;
    if isempty(stB), stB = st1; else, stB(expIdx) = st1; end
    lmeTbl = [lmeTbl; tb]; %#ok<AGROW>
end
vals  = [vertcat(stB.mouseMean); reshape([stB.ci], [], 1); [stB.est]'];
vals  = [vals(~isnan(vals)); 0];
spanB = max(vals) - min(vals) + eps;
ylB   = [min(vals) - 0.08*spanB, max(vals) + 0.30*spanB];
bar_fig = figure('Color', 'w', 'Position', [100, 100, 560, 400]);
tlB = tiledlayout(1, 1, 'Padding', 'compact');
ax  = nexttile(tlB);
bo  = struct('colors', repmat([0.35 0.35 0.35], nG, 1), 'labels', {plot_labels}, 'allMice', allMice, ...
    'mouseCols', mouseCols, 'ylim', ylB, 'mouseLegend', true, ...
    'ylabel', sprintf('Go - No-go \\DeltaF/F_0, %s [%%]', barWinLabel));
plot_window_bars(ax, stB, bo);
title(ax, sprintf('Bars: mean ± SEM across mice. Dots: mice. p: LME intercept, %s, %s df, %s-tailed', ...
    lmeOpts.formula, lmeOpts.dfMethod, lmeOpts.tail), 'FontSize', 9, 'FontWeight', 'normal', 'Interpreter', 'none');
set(bar_fig, 'Renderer', 'painters');
plot_filename = [params.plotsPath, 'traces_window_bars_old_design', outSuffix];
print(bar_fig,'-dsvg',plot_filename);
exportgraphics(bar_fig,[plot_filename, '.png'],'Resolution',300);
exportgraphics(bar_fig,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

fprintf('\nLME on Go - No-go averaged over %s, cells as samples: %s, %s df, %s-tailed\n', ...
    barWinLabel, lmeOpts.formula, lmeOpts.dfMethod, lmeOpts.tail);
disp(lmeTbl);
fprintf('Bar-plot window per mouse:\n');
disp(vertcat(trStats.barWinTbl));
lmeCsv = fullfile(params.resultsPath, ['lme_window_traces_old_design', outSuffix, '.csv']);
writetable(lmeTbl, lmeCsv);
fprintf('Saved %s\n', lmeCsv);

% Summary: significant Go - No-go frames in the stimulus window (0-1.5 s)
stimWin = time_axe >= 0 & time_axe < 1.5;
fprintf('\nOld design traces, Go - No-go, stimulus window 0-1.5 s: significant frames (of %d) after BH-FDR\n', nnz(stimWin));
fprintf('%-18s %5s %5s %6s %12s %12s %12s\n', 'condition', 'mice', 'sess', 'cells', 'plotted', 'hierarchical', 'threshold');
for expIdx = 1:numel(experimental_groups)
    s = trStats(expIdx);
    if useHB, s3 = sprintf('%d', nnz(s.h3(stimWin))); st = sprintf('%d', nnz(s.hthr(stimWin))); else, s3 = '-'; st = '-'; end
    fprintf('%-18s %5d %5d %6d %12d %12s %12s\n', plot_labels{expIdx}, s.nMice, s.nSess, s.nCells, nnz(s.sig(stimWin)), s3, st);
end
statsFile = fullfile(params.resultsPath, ['hier_stats_traces_old_design', outSuffix, '.mat']);
hbSettings = hb; hbSettings.stats_to_use = stats_to_use; hbSettings.nullFramesTr = nullFramesTr;
save(statsFile, 'trStats', 'hbSettings', 'plot_labels', 'time_axe');
fprintf('Saved %s\n', statsFile);

% Plot activity differences raster
plot_filename = [params.plotsPath, 'go_nogo_activity_raster_old_design'];
mRT = prctile(pooledRTs_condition.expertWithWhiskers, 50);
figure('Position',[2654,15,306,420]);
single_cell_diff = (pooled_calcium_traces.expertWithWhiskers.PSTH.S1-pooled_calcium_traces.expertWithWhiskers.PSTH.S0)*100;
[val,idxs] = max(abs(single_cell_diff),[],2);
rows = (1:size(single_cell_diff,1))';
linIdx = sub2ind(size(single_cell_diff), rows, idxs);

vals_nonabs = single_cell_diff(linIdx);
[~,sort_idxs] = sort(vals_nonabs);

imagesc(time_axe,1:size(pooled_calcium_traces.expertWithWhiskers.PSTH.S1,1),single_cell_diff(sort_idxs,:))
cmap = minmax_colormap_br();
colormap(cmap)
c=colorbar();
c.Label.String = 'Go - nogo activity';
clim([-50,50])
xline(0,'k')
xline(mRT,'g')
xline(1.5,'k')
xlabel('time [s]')
ylabel('cells')
xlim(xLimits);
title('Expert with whiskers go - no-go raster')

print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

%% Histograms
%% N licks distributions
% Note: uses the 5-condition experimental_groups and plot_labels redefined above
% (i.e. without 'pre'), matching the PSTH plots in this script.
xLims = [0, 18];
edges = linspace(xLims(1), xLims(2), 15);

% --- Stimulus window ---
figure('Color', 'w', 'Position', [200, 200, 1200, 300])
for expIdx = 1:numel(experimental_groups)
    expCondition = experimental_groups{expIdx};
    if iscell(expCondition)
        expCondition = expCondition{1};
    end

    subplot(1, 5, expIdx)
    hold on

    nogo_stim = nLicksStim_condition.(expCondition)( ...
        stim_per_trial.(expCondition) == 0 & ...
        ~isnan(nLicksStim_condition.(expCondition)));
    go_stim   = nLicksStim_condition.(expCondition)( ...
        stim_per_trial.(expCondition) == 1 & ...
        ~isnan(nLicksStim_condition.(expCondition)));

    histogram(nogo_stim, edges, 'Normalization', 'probability',  'FaceColor', color_S0, 'LineWidth', 1.5)
    histogram(go_stim,   edges, 'Normalization', 'probability',  'FaceColor', color_S1, 'LineWidth', 1.5)

    [~, p] = ttest2(nogo_stim, go_stim);

    if expIdx == 1
        legend('No-go', 'Go')
    end
    title([plot_labels{expIdx}, ', p = ', num2str(p)])
    xlabel('# licks')
    ylabel('Prob.')
    xlim([xLims(1), xLims(2)])
end
sgtitle('Number of licks distributions for the go and no-go stimuli, stimulus window')

% --- Post-stimulus window ---
figure('Color', 'w', 'Position', [200, 200, 1200, 300])
for expIdx = 1:numel(experimental_groups)
    expCondition = experimental_groups{expIdx};
    if iscell(expCondition)
        expCondition = expCondition{1};
    end

    subplot(1, 5, expIdx)
    hold on

    nogo_post = nLicksPost_condition.(expCondition)( ...
        stim_per_trial.(expCondition) == 0 & ...
        ~isnan(nLicksPost_condition.(expCondition)));
    go_post   = nLicksPost_condition.(expCondition)( ...
        stim_per_trial.(expCondition) == 1 & ...
        ~isnan(nLicksPost_condition.(expCondition)));

    histogram(nogo_post, edges, 'Normalization', 'probability',  'FaceColor', color_S0, 'LineWidth', 1.5)
    histogram(go_post,   edges, 'Normalization', 'probability',  'FaceColor', color_S1, 'LineWidth', 1.5)

    [~, p] = ttest2(nogo_post, go_post);

    if expIdx == 1
        legend('No-go', 'Go')
    end
    title([plot_labels{expIdx}, ', p = ', num2str(p)])
    xlabel('# licks')
    ylabel('Prob.')
    xlim([xLims(1), xLims(2)])
end
sgtitle('Number of licks distributions for the go and no-go stimuli, post stimulus')

%% =================== Helpers ===================
function h = fdrMask(p, mask, q)
% BH-FDR ('dep') over the frames in mask
h = false(size(p));
[hm, ~] = bh_fdr(p(mask), q, 'dep');
h(mask) = hm;
end