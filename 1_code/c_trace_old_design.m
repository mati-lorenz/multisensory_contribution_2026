%% Pool behavioral results across sessions
% script used to analyze behaviroal performances, errors distributions and reaction times
% for the old experimental design

clear all; clc;

[locscript, ~, ~]   = fileparts(mfilename('fullpath'));
params.mainPath     = fullfile(locscript, '..'); 
params.dataPath     = fullfile(params.mainPath,"0_data","external");
params.neuralPath   = fullfile(params.dataPath,'citeON_Results');
params.behaviorPath = fullfile(params.dataPath,'Behavior_Data');
params.resultsPath  = fullfile(params.mainPath,'2_results');


load([params.resultsPath,'/old_design_results.mat'])

params.plotsPath    = fullfile(params.mainPath,'3_plots');

%% PLOT NEURAL RESULTS

%% Pooling neural resutls across sessions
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
    BP_condition.(groupLabel) = [];
    pooledRTs_condition.(groupLabel) = [];
end

n_shuffles = 20;
% pool information resulta within condition (pool neurons)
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

                % pooled_i_sr.(expCondition) = cat(1,pooled_i_sr.(expCondition),i_sr.(subjLab).(sessLab));
                % % pooled_i_sr_fixedLick.(expCondition) = cat(1,pooled_i_sr_fixedLick.(expCondition),i_sr_fixedLick.(subjLab).(sessLab));
                % % pooled_i_sr_L_licks.(expCondition) = cat(1,pooled_i_sr_L_licks.(expCondition),i_sr_L_licks.(subjLab).(sessLab));
                % % pooled_i_sr_H_licks.(expCondition) = cat(1,pooled_i_sr_H_licks.(expCondition),i_sr_H_licks.(subjLab).(sessLab));
                % pooled_i_rc.(expCondition) = cat(1,pooled_i_rc.(expCondition),i_rc.(subjLab).(sessLab));
                % pooled_ii.(expCondition) = cat(1,pooled_ii.(expCondition),ii.(subjLab).(sessLab));
                % i_sr_session.(expCondition) = cat(1,i_sr_session.(expCondition),mean(i_sr.(subjLab).(sessLab),1));
                % % i_sr_fixedLick_session.(expCondition) = cat(1,i_sr_fixedLick_session.(expCondition),mean(i_sr_fixedLick.(subjLab).(sessLab),1));
                % % i_sr_L_licks_session.(expCondition) = cat(1,i_sr_L_licks_session.(expCondition),mean(i_sr_L_licks.(subjLab).(sessLab),1));
                % % i_sr_H_licks_session.(expCondition) = cat(1,i_sr_H_licks_session.(expCondition),mean(i_sr_H_licks.(subjLab).(sessLab),1));

                % i_rc_session.(expCondition) = cat(1,i_rc_session.(expCondition),mean(i_rc.(subjLab).(sessLab),1));
                % ii_session.(expCondition) = cat(1,ii_session.(expCondition),mean(ii.(subjLab).(sessLab),1));
                
                s0idx = calcium_traces.(subjLab).(sessLab).idx.S0;
                s1idx = calcium_traces.(subjLab).(sessLab).idx.S1;

                tmpPSTH_S0 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s0idx),3);
                pooled_calcium_traces.(expCondition).PSTH.S0 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S0,tmpPSTH_S0);
                tmpPSTH_S1 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s1idx),3);
                pooled_calcium_traces.(expCondition).PSTH.S1 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S1,tmpPSTH_S1);

                
                tmpPSTH_S0Sh = zeros(size(tmpPSTH_S0,1), size(tmpPSTH_S0,2), n_shuffles);
                tmpPSTH_S1Sh = zeros(size(tmpPSTH_S1,1), size(tmpPSTH_S1,2), n_shuffles);
                all_indices = [squeeze(s0idx); squeeze(s1idx)];
                all_shuffled_indices = arrayfun(@(x) randperm(length(all_indices)), 1:n_shuffles, 'UniformOutput', false);
                dff0 = calcium_traces.(subjLab).(sessLab).dF_F0;
                
                parfor is =1:n_shuffles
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
threshold_percentile = 99.9;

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

% Figure and layout
figPSTH_andDiff = figure('Color', 'w', 'Position', [200, 200, 1200, 600]);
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

% Plotting
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel); groupLabel = groupLabel{1}; end

    medianRT = prctile(pooledRTs_condition.(groupLabel), 50);
    TW_end = TW_start + medianRT;

    % --- Difference Panel ---
    diffTr = S1 - S0;
    diffSh = S1Sh(:,15:stim_start_frame,:)  - S0Sh(:,15:stim_start_frame,:);
    mDiff = mean(diffTr,1); semDiff = std(diffTr)/sqrt(size(diffTr,1));


    baselineMean = mean(diffSh,1);
    nullDist = baselineMean(:);
    N_null   = numel(baselineMean);
    p_diff   = arrayfun(@(v) (sum(abs(nullDist) >= abs(v)) + 1) / (N_null + 1), mDiff);

    % thrLow = prctile(baselineMean(:), 100 - threshold_percentile);
    % thrHigh = prctile(baselineMean(:), threshold_percentile);
    % thrabs = prctile(abs(baselineMean(:)), threshold_percentile);
    % sigPts = (mDiff < thrLow) | (mDiff > thrHigh);
    % sigPts = abs(mDiff)>thrabs;

    % BH-FDR over post-stimulus window only
    mask = (time_axe >= TW_start) & (time_axe <= 1.5);
    q_fdr = 0.05;
    h_diff = false(size(p_diff));
    [h_sig, ~] = bh_fdr(p_diff(mask), q_fdr, 'dep');
    h_diff(mask) = h_sig;
    sigPts = h_diff;

    % --- PSTH Panel ---
    axPSTH(expIdx) = nexttile(expIdx); hold on;
    S0 = pooled_calcium_traces.(groupLabel).PSTH.S0*100;
    S1 = pooled_calcium_traces.(groupLabel).PSTH.S1*100;
    S0Sh = pooled_calcium_traces.(groupLabel).PSTH.S0Sh*100;
    S1Sh = pooled_calcium_traces.(groupLabel).PSTH.S1Sh*100;
    mS0 = mean(S0,1); semS0 = std(S0)/sqrt(size(S0,1));
    mS1 = mean(S1,1); semS1 = std(S1)/sqrt(size(S1,1));

    h1 = shadedErrorBar(time_axe, mS0, 1.96 * semS0, {'Color', color_S0, 'LineWidth', lineWidth});
    h2 = shadedErrorBar(time_axe, mS1, 1.96 * semS1, {'Color', color_S1, 'LineWidth', lineWidth});
    plot(time_axe(sigPts), 10 * ones(1, sum(sigPts)), 'o', ...
        'MarkerSize', 4, 'MarkerEdgeColor',color_resp);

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
    title([plot_labels{expIdx}, ', ', num2str(size(S0,1)), ' cells']);
    xlim(xLimits); %ylim(yRange);
    set(gca, 'FontSize', 11); box off;

    if expIdx == 1
        legend([h1.mainLine, h2.mainLine, x1, x2], ...
            'No-go', 'Go', 'Stimulus Onset', 'Median RT', ...
            'Location', 'best', 'FontSize', 9);
    end
    axDiff(expIdx) = nexttile(expIdx + numel(experimental_groups)); hold on;

    shadedErrorBar(time_axe, mDiff, 1.96 * semDiff, {'Color', 'k', 'LineWidth', lineWidth});
    plot(time_axe(sigPts), 2.5 * ones(1, sum(sigPts)), 'ko', ...
        'MarkerSize', 4, 'MarkerFaceColor', 'k');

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
    title(['\DeltaF/F_0 diff, ', num2str(size(S1,1)), ' cells']);
    xlim(xLimits); %ylim(yRangeDiff);
    set(gca, 'FontSize', 11); box off;
end

% Link axes across each row
linkaxes(axPSTH, 'y');
linkaxes(axDiff, 'y');

% Overall title
plot_filename = [params.plotsPath, 'traces_old_design'];
print(gcf,'-dsvg',plot_filename);
exportgraphics(gcf,[plot_filename, '.png'],'Resolution',300);
exportgraphics(gcf,[plot_filename, '.pdf'],'ContentType','vector','BackgroundColor','white');
