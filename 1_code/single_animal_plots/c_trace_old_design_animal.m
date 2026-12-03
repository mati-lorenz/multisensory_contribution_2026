% Script to plot Fig. 3C (calcium traces, old experimental design) of 
% Zanchi et al. (2026) Multisensory contribution to texture discrimination 
% in head-fixed mice
%
% [ANIMAL] version: same analysis for each individual mouse (one figure per
% mouse) and with stats across animals instead of across cells. Edits tagged [ANIMAL].
%

clear all; close all; clc;

[locscript, ~, ~]   = fileparts(mfilename('fullpath'));
params.mainPath     = fullfile(locscript, '..'); 
params.dataPath     = fullfile(params.mainPath,"0_data","external");
params.neuralPath   = fullfile(params.dataPath,'citeON_Results');
params.behaviorPath = fullfile(params.dataPath,'Behavior_Data');
% params.resultsPath  = fullfile(params.mainPath,'2_results');
params.resultsPath = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\2_results';

% Revised results (b_analysis_old_design_patch.m): submitted sessions + 102/20211126, 863/20221207
% (no reaction times: sessInfo.RTs = NaN). 'old_design_results.mat' = submitted set.
RESULTS_FILE = fullfile(params.resultsPath, 'old_design_results_revised.mat');
load(RESULTS_FILE);
params.plotsPath = 'C:\Users\User\MIT Dropbox\Marco Celotto\Various\Zanchi\plots\';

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
    animal_id.(groupLabel) = strings(0,1); % [ANIMAL] animal ID of each pooled cell
    BP_condition.(groupLabel) = [];
    pooledRTs_condition.(groupLabel) = [];
    nLicksStim_condition.(groupLabel) = [];
    nLicksPost_condition.(groupLabel) = [];
    stim_per_trial.(groupLabel) = [];
    rt_id.(groupLabel)   = strings(1,0); % [ANIMAL] animal ID of each pooled RT
    lick_id.(groupLabel) = strings(1,0); % [ANIMAL] animal ID of each pooled lick-count trial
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
                animal_id.(expCondition) = [animal_id.(expCondition); repmat(string(subjLab), size(tmpPSTH_S0,1), 1)]; % [ANIMAL]
                tmpPSTH_S1 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s1idx),3);
                pooled_calcium_traces.(expCondition).PSTH.S1 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S1,tmpPSTH_S1);

                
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
                rt_id.(expCondition) = [rt_id.(expCondition), repmat(string(subjLab), 1, numel(sessInfo.(subjLab).(sessLab).RTs))]; % [ANIMAL]
                nLicksStim_condition.(expCondition) = [ ...
                    nLicksStim_condition.(expCondition), ...
                    sessInfo.(subjLab).(sessLab).nLicksStim'];
                
                nLicksPost_condition.(expCondition) = [ ...
                    nLicksPost_condition.(expCondition), ...
                    sessInfo.(subjLab).(sessLab).nLicksPost'];
                
                stim_per_trial.(expCondition) = [ ...
                    stim_per_trial.(expCondition), ...
                    sessInfo.(subjLab).(sessLab).S'];
                lick_id.(expCondition) = [lick_id.(expCondition), repmat(string(subjLab), 1, numel(sessInfo.(subjLab).(sessLab).S))]; % [ANIMAL]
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
stats_to_use = 'permutation'; % either 'ttest' or 'permutation'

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

%% [ANIMAL] Units: one figure per mouse (individual animals) + one figure
% with stats across animals (rows = per-animal means over cells; t-test across animals)
units = [string(subjects(:))', "animals"];
stats_to_use_cells = stats_to_use;

for u = 1:numel(units) % ===== [ANIMAL] BEGIN unit loop =====
unit = units(u);
if unit == "animals"
    stats_to_use = 'ttest';   % random effects: n = animals
else
    stats_to_use = stats_to_use_cells;
    hasData = false;          % skip mice with no cells in the plotted conditions
    for expIdx = 1:numel(experimental_groups)
        gl = experimental_groups{expIdx}; if iscell(gl); gl = gl{1}; end
        hasData = hasData || any(animal_id.(gl) == unit);
    end
    if ~hasData, continue; end
end

% Figure and layout
figPSTH_andDiff = figure('Color', 'w', 'Position', [16,71,1227,600]);
t = tiledlayout(2, numel(experimental_groups), 'TileSpacing', 'compact', 'Padding', 'compact');
title(t, char(unit), 'Interpreter', 'none'); % [ANIMAL]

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

% Plotting
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel); groupLabel = groupLabel{1}; end

    rt_u = pooledRTs_condition.(groupLabel);                                  % [ANIMAL]
    if unit ~= "animals", rt_u = rt_u(rt_id.(groupLabel) == unit); end
    medianRT = prctile(rt_u, 50);
    TW_end = TW_start + medianRT;

    % --- Difference Panel ---
    
    S0 = pooled_calcium_traces.(groupLabel).PSTH.S0*100;
    S1 = pooled_calcium_traces.(groupLabel).PSTH.S1*100;
    S0Sh = pooled_calcium_traces.(groupLabel).PSTH.S0Sh*100;
    S1Sh = pooled_calcium_traces.(groupLabel).PSTH.S1Sh*100;
    % [ANIMAL] restrict to one mouse, or collapse to one row per animal
    aid  = animal_id.(groupLabel);
    S0   = applyUnit(S0,   aid, unit);  S1   = applyUnit(S1,   aid, unit);
    S0Sh = applyUnit(S0Sh, aid, unit);  S1Sh = applyUnit(S1Sh, aid, unit);
    if size(S0,1) < 2, continue; end
    if unit == "animals", zc = tinv(0.975, size(S0,1)-1); nLab = ' animals'; else, zc = 1.96; nLab = ' cells'; end
    mS0 = mean(S0,1); semS0 = std(S0)/sqrt(size(S0,1));
    mS1 = mean(S1,1); semS1 = std(S1)/sqrt(size(S1,1));

    mDiff = mS1-mS0; semDiff = std(S1-S0)/sqrt(size(S0,1));
    diffSh = S1Sh - S0Sh;

    meanDiffSh = squeeze(mean(diffSh,1)); % [ANIMAL] also needed for the null band when stats_to_use = 'ttest'
    switch stats_to_use
        case 'ttest'
            nTime = size(S0,2);
            p_diff = nan(1, nTime);
            
            for t = 1:nTime
                [~, p] = ttest(S1(:,t), S0(:,t)); % two-tailed paired ttest
                p_diff(t) = p;
            end
        case 'permutation'
            meanDiffSh = squeeze(mean(diffSh,1));
            N_null   = numel(meanDiffSh(:));
            p_diff = 2*min([(sum(mDiff<meanDiffSh(:))+1)/(N_null + 1); (sum(mDiff>=meanDiffSh(:))+1)/(N_null + 1)]);
            % p_diff   = arrayfun(@(v) (sum(abs(nullDist) >= abs(v)) + 1) / (N_null + 1), mDiff);
    end
% % % 

            
% % % 

    % BH-FDR over post-stimulus window only
    % mask = (time_axe >= TW_start) & (time_axe <= 1.5);
    mask = (time_axe >= 0);
    q_fdr = 0.05;
    h_diff = false(size(p_diff));
    [h_sig, ~] = bh_fdr(p_diff(mask), q_fdr, 'dep');
    h_diff(mask) = h_sig;
    sigPts = h_diff;

    % --- PSTH Panel ---
    axPSTH(expIdx) = nexttile(expIdx); hold on;
    
    % h1 = shadedErrorBar(time_axe, mS0, 1.96 * semS0, {'Color', color_S0, 'LineWidth', lineWidth});
    % h2 = shadedErrorBar(time_axe, mS1, 1.96 * semS1, {'Color', color_S1, 'LineWidth', lineWidth});
    % plot(time_axe(sigPts), 10 * ones(1, sum(sigPts)), 'o', ...
    %     'MarkerSize', 4, 'MarkerEdgeColor',color_resp);

    h1 = shadedErrorBar(time_axe, mS0, zc*semS0, 'LineProps', {'Color', color_S0, 'LineWidth', lineWidth},'PatchSaturation',0.3);
    h2 = shadedErrorBar(time_axe, mS1, zc*semS1, 'LineProps', {'Color', color_S1, 'LineWidth', lineWidth},'PatchSaturation',0.3);
    plot(time_axe(sigPts), 3*ones(1,nnz(sigPts)), 'ko', 'MarkerSize',4, 'MarkerFaceColor','k');


    x1 = xline(TW_start, '--', 'Color', color_stim, 'LineWidth', 1.5);
    if isfinite(TW_end)
        x2 = xline(TW_end, '--', 'Color', color_resp, 'LineWidth', 1.5);
    else   % no reaction times for this mouse/condition (102/20211126 is its only eWTrim + fan session)
        x2 = plot(NaN, NaN, '--', 'Color', color_resp, 'LineWidth', 1.5);
    end
    xline(1.5, '--', 'Color', color_stim, 'LineWidth', 1.5);
    xline(3, '--', 'Color', color_stim, 'LineWidth', 1.5);
    yline(0, 'k--');

    xlabel('Time [s]');
    if expIdx == 1
        ylabel('\DeltaF/F_0 [%]');
    else
        set(gca, 'YTickLabel', []);
    end
    title([plot_labels{expIdx}, ', ', num2str(size(S0,1)), nLab]);
    xlim(xLimits); %ylim(yRange);
    set(gca, 'FontSize', 11); box off;

    if expIdx == 1
        legend([h1.mainLine, h2.mainLine, x1, x2], ...
            'No-go', 'Go', 'Stimulus Onset', 'Median RT', ...
            'Location', 'best', 'FontSize', 9);
    end
    axDiff(expIdx) = nexttile(expIdx + numel(experimental_groups)); hold on;

    plot(time_axe, mDiff, 'Color', 'k', 'LineWidth', lineWidth)
    % shadedErrorBar(time_axe, mDiff, 1.96*semDiff, 'LineProps', {'Color', 'k', 'LineWidth', lineWidth}, 'PatchSaturation', 0.5);

    f = [1 2 3 4];
    prc2_5 = prctile(meanDiffSh(:),2.5);
    prc97_5 = prctile(meanDiffSh(:),97.5);
    v = [time_axe(1) prc2_5; time_axe(end) prc2_5; time_axe(end) prc97_5; time_axe(1) prc97_5];
    patch('Faces',f,'Vertices',v,'FaceColor',[25, 204, 22]/255,'FaceAlpha',0.2)

    plot(time_axe(sigPts), 2.5 * ones(1, sum(sigPts)), 'ko', ...
        'MarkerSize', 4, 'MarkerFaceColor', 'k');

    xline(TW_start, '--', 'Color', color_stim, 'LineWidth', 1.5);
    if isfinite(TW_end), xline(TW_end, '--', 'Color', color_resp, 'LineWidth', 1.5); end
    xline(1.5, '--', 'Color', color_stim, 'LineWidth', 1.5);
    yline(0, 'k--');

    xlabel('Time [s]');
    if expIdx == 1
        ylabel('Go - No-go  [%]');
    else
        set(gca, 'YTickLabel', []);
    end
    title(['\DeltaF/F_0 diff, ', num2str(size(S1,1)), nLab]);
    xlim(xLimits); %ylim(yRangeDiff);
    set(gca, 'FontSize', 11); box off;
end

% Link axes across each row
linkaxes(axPSTH(isgraphics(axPSTH)), 'y');
linkaxes(axDiff(isgraphics(axDiff)), 'y');

% Overall title
plot_filename = [params.plotsPath, 'traces_old_design_', char(unit)];
print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');

% Plot activity differences raster
if unit ~= "animals" && any(animal_id.expertWithWhiskers == unit) % [ANIMAL] raster per mouse only
plot_filename = [params.plotsPath, 'go_nogo_activity_raster_old_design_', char(unit)];
mRT = prctile(pooledRTs_condition.expertWithWhiskers(rt_id.expertWithWhiskers == unit), 50); % [ANIMAL]
figure('Position',[2654,15,306,420]); 
single_cell_diff = (pooled_calcium_traces.expertWithWhiskers.PSTH.S1-pooled_calcium_traces.expertWithWhiskers.PSTH.S0)*100;
single_cell_diff = applyUnit(single_cell_diff, animal_id.expertWithWhiskers, unit); % [ANIMAL]
[val,idxs] = max(abs(single_cell_diff),[],2);
rows = (1:size(single_cell_diff,1))';
linIdx = sub2ind(size(single_cell_diff), rows, idxs);

vals_nonabs = single_cell_diff(linIdx);
[~,sort_idxs] = sort(vals_nonabs);

imagesc(time_axe,1:size(single_cell_diff,1),single_cell_diff(sort_idxs,:))
cmap = minmax_colormap_br();
colormap(cmap)
c=colorbar();
c.Label.String = 'Go - nogo activity';
clim([-50,50])
xline(0,'k')
if isfinite(mRT), xline(mRT,'g'); end
xline(1.5,'k')
xlabel('time [s]')
ylabel('cells')
xlim(xLimits);
title(['Expert with whiskers go - no-go raster, ', char(unit)], 'Interpreter', 'none')

print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');
end % [ANIMAL] raster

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
    selU = true(size(stim_per_trial.(expCondition)));                     % [ANIMAL]
    if unit ~= "animals", selU = lick_id.(expCondition) == unit; end
 
    nogo_stim = nLicksStim_condition.(expCondition)( ...
        selU & stim_per_trial.(expCondition) == 0 & ...
        ~isnan(nLicksStim_condition.(expCondition)));
    go_stim   = nLicksStim_condition.(expCondition)( ...
        selU & stim_per_trial.(expCondition) == 1 & ...
        ~isnan(nLicksStim_condition.(expCondition)));
 
    histogram(nogo_stim, edges, 'Normalization', 'probability',  'FaceColor', color_S0, 'LineWidth', 1.5)
    histogram(go_stim,   edges, 'Normalization', 'probability',  'FaceColor', color_S1, 'LineWidth', 1.5)
 
    if unit == "animals"   % [ANIMAL] paired t-test across animals on per-animal mean licks
        p = pairedAcrossAnimals(nLicksStim_condition.(expCondition), stim_per_trial.(expCondition), lick_id.(expCondition));
    else
        [~, p] = ttest2(nogo_stim, go_stim);
    end
 
    if expIdx == 1
        legend('No-go', 'Go')
    end
    title([plot_labels{expIdx}, ', p = ', num2str(p)])
    xlabel('# licks')
    ylabel('Prob.')
    xlim([xLims(1), xLims(2)])
end
sgtitle(['Number of licks distributions for the go and no-go stimuli, stimulus window, ', char(unit)], 'Interpreter', 'none')
 
% --- Post-stimulus window ---
figure('Color', 'w', 'Position', [200, 200, 1200, 300])
for expIdx = 1:numel(experimental_groups)
    expCondition = experimental_groups{expIdx};
    if iscell(expCondition)
        expCondition = expCondition{1};
    end
 
    subplot(1, 5, expIdx)
    hold on
    selU = true(size(stim_per_trial.(expCondition)));                     % [ANIMAL]
    if unit ~= "animals", selU = lick_id.(expCondition) == unit; end
 
    nogo_post = nLicksPost_condition.(expCondition)( ...
        selU & stim_per_trial.(expCondition) == 0 & ...
        ~isnan(nLicksPost_condition.(expCondition)));
    go_post   = nLicksPost_condition.(expCondition)( ...
        selU & stim_per_trial.(expCondition) == 1 & ...
        ~isnan(nLicksPost_condition.(expCondition)));
 
    histogram(nogo_post, edges, 'Normalization', 'probability',  'FaceColor', color_S0, 'LineWidth', 1.5)
    histogram(go_post,   edges, 'Normalization', 'probability',  'FaceColor', color_S1, 'LineWidth', 1.5)
 
    if unit == "animals"   % [ANIMAL] paired t-test across animals on per-animal mean licks
        p = pairedAcrossAnimals(nLicksPost_condition.(expCondition), stim_per_trial.(expCondition), lick_id.(expCondition));
    else
        [~, p] = ttest2(nogo_post, go_post);
    end
 
    if expIdx == 1
        legend('No-go', 'Go')
    end
    title([plot_labels{expIdx}, ', p = ', num2str(p)])
    xlabel('# licks')
    ylabel('Prob.')
    xlim([xLims(1), xLims(2)])
end
sgtitle(['Number of licks distributions for the go and no-go stimuli, post stimulus, ', char(unit)], 'Interpreter', 'none')

end % ===== [ANIMAL] END unit loop =====

%% =================== [ANIMAL] Helpers ===================
function X = applyUnit(X, aid, unit)
% X   : [rows x ...] array pooled across sessions (cells x time [x shuffles])
% aid : [rows x 1] string, animal ID of each row of X
% unit: "animals" -> one row per animal (mean over that animal's cells)
%       <subjLab> -> only that animal's cells
if isempty(X), return; end
sz = size(X);
if unit == "animals"
    G = findgroups(aid);
    sz(1) = max(G);
    Y = zeros(sz, 'like', X);
    for k = 1:max(G)
        Y(k,:) = mean(X(G==k,:), 1);   % trailing dims linearized (N-D safe)
    end
    X = Y;
else
    sel = (aid == unit);
    X = reshape(X(sel,:), [nnz(sel), sz(2:end)]);
end
end

function p = pairedAcrossAnimals(x, s, aid)
% [ANIMAL] per-animal mean of x for no-go (s==0) and go (s==1) trials,
% two-tailed paired t-test across animals
ok = ~isnan(x); x = x(ok); s = s(ok); aid = aid(ok);
A = unique(aid); m0 = nan(numel(A),1); m1 = m0;
for k = 1:numel(A)
    m0(k) = mean(x(aid==A(k) & s==0));
    m1(k) = mean(x(aid==A(k) & s==1));
end
[~, p] = ttest(m1, m0);
end
