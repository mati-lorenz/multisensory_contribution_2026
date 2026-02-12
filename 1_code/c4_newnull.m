%% Pool behavioral results across sessions
% script used to analyze behaviroal performances, errors distributions and reaction times
% for the old experimental design

clear all; clc;

params.mainPath = '/Users/mlorenz/Documents/Projects/texture_discrimination';
params.dataPath = '/Users/mlorenz/Documents/Projects/texture_discrimination/empirical/0_data/external';
params.neuralPath = [params.dataPath,'/citeON_Results'];
params.behaviorPath = [params.dataPath,'/Behavior_Data'];
params.resultsPath = [params.mainPath,'/2_results'];

% load([params.resultsPath,'/info_analysis_remBaseline_26-Nov-2024.mat'])
% load([params.resultsPath,'/info_analysis_batch_109_short_IIqe_allshuff_v4_2025-06-13.mat'])

% params.mainPath = '/Users/mlorenz/Documents/Projects/texture_discrimination';
% params.dataPath = '/Users/mlorenz/Documents/Projects/text_discrimination/empirical/0_data/external';
% params.neuralPath = [params.dataPath,'/citeON_Results'];
% params.behaviorPath = [params.dataPath,'/Behavior_Data'];
% params.resultsPath = [params.mainPath,'/2_results'];
%
% % load([params.resultsPath,'/info_analysis_remBaseline_26-Nov-2024.mat'])
% load([params.resultsPath,'/info_analysis_batch_109_short_IIqe_allshuff_v4_2025-06-13.mat'])
% load([params.resultsPath,'/info_analysis_remBaseline_II_bignull11-Mar-2025.mat'])
% load([params.resultsPath,'/results_old_design_qe01-Jul-2025.mat'])

% load([params.resultsPath,'/oldresults_improvednull14-Aug-2025.mat'])
load([params.resultsPath,'/oldresults_lick_info02-Oct-2025.mat'])
% load([params.resultsPath,'/oldresults_lick_info_newbaseline23-Oct-2025.mat'])
% load([params.resultsPath,'/oldresults_lick_info_halfsecond27-Oct-2025.mat'])



%% PLOT NEURAL RESULTS

%% Pooling neural resutls across sessions
clear pooled_i_sr pooled_i_rc pooled_i_rl experimental_groups

pooled_i_sr = [];
pooled_i_rc = [];
pooled_i_rl = [];
pooled_i_rlsmall = [];
pooled_ii = [];

pooled_calcium_traces = [];
pooledRTs = [];
experimental_groups = {'expertWithWhiskers','trim',{'fan','expertWithWhiskersfan'},'trimfan','trimmmz'}; % Experimental conditions that we want to pool and plot
plot_labels = {'eW', 'eWTrim', 'eW + fan ipsi','eWTrim + fan ipsi', 'eWTrim + mmz'};

for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    pooled_i_sr.(groupLabel) = [];
    % pooled_i_sr_fixedLick.(groupLabel) = [];
    % pooled_i_sr_L_licks.(groupLabel) = [];
    % pooled_i_sr_H_licks.(groupLabel) = [];
    pooled_i_rc.(groupLabel) = [];
    pooled_i_rl.(groupLabel) = [];
    pooled_i_rlsmall.(groupLabel) = [];
    pooled_ii.(groupLabel) = [];
    i_sr_session.(groupLabel) = [];
    % i_sr_fixedLick_session.(groupLabel) = [];
    % i_sr_L_licks_session.(groupLabel) = [];
    % i_sr_H_licks_session.(groupLabel) = [];

    i_rc_session.(groupLabel) = [];
    i_rl_session.(groupLabel) = [];
    i_rlsmall_session.(groupLabel) = [];
    ii_session.(groupLabel) = [];

    pooled_calcium_traces.(groupLabel).PSTH.S0 = [];
    pooled_calcium_traces.(groupLabel).PSTH.S1 = [];
    pooled_calcium_traces.(groupLabel).PSTH.S0Sh = [];
    pooled_calcium_traces.(groupLabel).PSTH.S1Sh = [];
    BP_condition.(groupLabel) = [];
    pooledRTs_condition.(groupLabel) = [];
end

n_shuffles = 200;
% pool information resulta within condition (pool neurons)
subjects = fieldnames(i_sr);
for subj = 1:numel(subjects)
    subjLab = subjects{subj};
    sessions_subj =  fieldnames(i_sr.(subjLab));
    for sess = 1:numel(sessions_subj)
        sessLab = sessions_subj{sess};
        if isfield(sessInfo.(subjLab).(sessLab),'condition')
            expCondition = sessInfo.(subjLab).(sessLab).condition;
            if sum(strcmp([experimental_groups{:}],expCondition)) > 0
                if strcmp(expCondition,'expertWithWhiskersfan')
                    expCondition = 'fan';
                end
                disp(expCondition)
                disp(datetime('now','TimeZone','local','Format','HH:mm:ss.SSS'))

                pooled_i_sr.(expCondition) = cat(1,pooled_i_sr.(expCondition),i_sr.(subjLab).(sessLab));
                % pooled_i_sr_fixedLick.(expCondition) = cat(1,pooled_i_sr_fixedLick.(expCondition),i_sr_fixedLick.(subjLab).(sessLab));
                % pooled_i_sr_L_licks.(expCondition) = cat(1,pooled_i_sr_L_licks.(expCondition),i_sr_L_licks.(subjLab).(sessLab));
                % pooled_i_sr_H_licks.(expCondition) = cat(1,pooled_i_sr_H_licks.(expCondition),i_sr_H_licks.(subjLab).(sessLab));
                pooled_i_rc.(expCondition) = cat(1,pooled_i_rc.(expCondition),i_rc.(subjLab).(sessLab));
                % pooled_i_rl.(expCondition) = cat(1,pooled_i_rl.(expCondition),i_rl.(subjLab).(sessLab));
                % pooled_i_rlsmall.(expCondition) = cat(1,pooled_i_rlsmall.(expCondition),i_rlsmall.(subjLab).(sessLab));

                pooled_ii.(expCondition) = cat(1,pooled_ii.(expCondition),ii.(subjLab).(sessLab));
                i_sr_session.(expCondition) = cat(1,i_sr_session.(expCondition),mean(i_sr.(subjLab).(sessLab),1));
                % i_sr_fixedLick_session.(expCondition) = cat(1,i_sr_fixedLick_session.(expCondition),mean(i_sr_fixedLick.(subjLab).(sessLab),1));
                % i_sr_L_licks_session.(expCondition) = cat(1,i_sr_L_licks_session.(expCondition),mean(i_sr_L_licks.(subjLab).(sessLab),1));
                % i_sr_H_licks_session.(expCondition) = cat(1,i_sr_H_licks_session.(expCondition),mean(i_sr_H_licks.(subjLab).(sessLab),1));

                i_rc_session.(expCondition) = cat(1,i_rc_session.(expCondition),mean(i_rc.(subjLab).(sessLab),1));
                % i_rl_session.(expCondition) = cat(1,i_rl_session.(expCondition),mean(i_rl.(subjLab).(sessLab),1));
                % i_rlsmall_session.(expCondition) = cat(1,i_rlsmall_session.(expCondition),mean(i_rlsmall.(subjLab).(sessLab),1));
                ii_session.(expCondition) = cat(1,ii_session.(expCondition),mean(ii.(subjLab).(sessLab),1));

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

%% Plot stimulus and choice information plots (across cells)
medianRT = median(pooledRTs,'omitnan');
xLimits = [1.4,3.1]; %s
yLimits = [-0.01, 0.13];
yLimits_fixedLick = [-0.01, 0.1];
tMin = floor(params.tFrames*xLimits(1)/params.trial_duration); % convert to frames
tMax = floor(params.tFrames*xLimits(2)/params.trial_duration); % convert to frames

threshold_percentile = 99.5;
% Find maximum vals
maxInfo = 0;
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    maxInfo = max([maxInfo, max(mean(pooled_i_sr.(groupLabel)(:,:,1),1))]);
    maxInfo = max([maxInfo, max(mean(pooled_i_rc.(groupLabel)(:,:,1),1))]);
end
time_axe = params.times;

figure()
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    disp('Shuffle repetitions')
    disp(size(pooled_i_sr.(groupLabel),3)-1)
    %medianRT_condition.(groupLabel) = median(pooledRTs_condition.(groupLabel),'omitnan');
    medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
    subplot(2,numel(experimental_groups),expIdx)
    hold on
    tmpMEAN = mean(pooled_i_sr.(groupLabel)(:,:,1),1);
    tmpSh = mean(mean(pooled_i_sr.(groupLabel)(:,4:4:end,2:end),3),'all');
    disp('shuffle size')
    disp(numel(mean(pooled_i_sr.(groupLabel)(:,4:4:end,2:end),1)))
    plot(params.times,tmpMEAN-tmpSh)
    tmpSEM=std(pooled_i_sr.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
    %plot(params.times,prctile(squeeze(mean(pooled_i_sr.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
    stim_start = floor(params.tFrames*1.5/params.trial_duration);
    null_pool =mean(pooled_i_sr.(groupLabel)(:,1:stim_start,1),1);
    % null_pool = mean(pooled_i_sr.(groupLabel)(:,4:4:end,2:end),1); % - mean(pooled_i_sr.(groupLabel)(:,:,2:end),'all');
    significant_points = squeeze(tmpMEAN) > prctile(null_pool,threshold_percentile);
    y = tmpMEAN-tmpSh;
    plot(time_axe,y); hold on
    plot(time_axe(significant_points),y(significant_points), 'o')
    yline(0,'--')
    h1=xline(1.5,'r--');
    h2=xline(1.5+medianRT_condition.(groupLabel),'--', 'Color',[.5 .5 .5]);
    h3=xline(3,'b--');
    if expIdx == 1
        legend([h1 h2],'Stimulus onset', 'Median RT')
    end
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1),yLimits(2)])
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ' I(S;R) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])

    subplot(2,numel(experimental_groups),numel(experimental_groups)+expIdx)
    hold on

    tmpMEAN = mean(pooled_i_rc.(groupLabel)(:,:,1),1);
    tmpSh = mean(mean(pooled_i_rc.(groupLabel)(:,4:4:end,2:end),3),'all');
    % tmpMEAN = mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,1),1);
    % tmpSh = mean(mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,2:end),3),'all');

    % plot(params.times,tmpMEAN-tmpSh)
    tmpSEM=std(pooled_i_rc.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_rc.(groupLabel),1));
    % tmpSEM=std(pooled_i_sr_fixedLick.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr_fixedLick.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
    %plot(params.times,prctile(squeeze(mean(pooled_i_rc.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
    significant_points = squeeze(tmpMEAN) > prctile(null_pool,threshold_percentile);
    y = tmpMEAN-tmpSh;
    plot(time_axe,y)
    plot(time_axe(significant_points),y(significant_points), 'o')
    yline(0,'--')
    xline(1.5,'r--')
    xline(1.5+medianRT_condition.(groupLabel),'b--')
    xline(3,'b--');
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1),yLimits(2)])
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ' I(R;C) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])

end
sgtitle(['I(S;R) and I(R;C) over time per experimental condition'])
exportgraphics(gcf, 'information_newnull_old.png')



medianRT = median(pooledRTs,'omitnan');
xLimits = [1.4,3.1]; %s
yLimits = [-0.01, 0.13];
yLimits_fixedLick = [-0.01, 0.1];
tMin = floor(params.tFrames*xLimits(1)/params.trial_duration); % convert to frames
tMax = floor(params.tFrames*xLimits(2)/params.trial_duration); % convert to frames

threshold_percentile = 99.9;
% Find maximum vals
maxInfo = 0;
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    maxInfo = max([maxInfo, max(mean(pooled_i_sr.(groupLabel)(:,:,1),1))]);
    maxInfo = max([maxInfo, max(mean(pooled_i_rc.(groupLabel)(:,:,1),1))]);
end
time_axe = params.times;

figure()
tiledlayout('horizontal')
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    %medianRT_condition.(groupLabel) = median(pooledRTs_condition.(groupLabel),'omitnan');
    medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
    nexttile
    hold on
    tmpMEAN = median(pooled_ii.(groupLabel)(:,:,1),1);
    tmpSh = median(median(pooled_ii.(groupLabel)(:,:,2:end),3),'all');
    plot(params.times,tmpMEAN-tmpSh)
    tmpSEM=2*std(pooled_ii.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_ii.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
    stim_start = floor(params.tFrames*1.5/params.trial_duration);
    null_pool =median(pooled_ii.(groupLabel)(:,1:stim_start,1),1);
    significant_points = squeeze(tmpMEAN) > prctile(null_pool,threshold_percentile);
    y = tmpMEAN-tmpSh;
    plot(time_axe,y); hold on
    plot(time_axe(significant_points),y(significant_points), 'o')
    yline(0,'--')
    h1=xline(1.5,'r--');
    h2=xline(1.5+medianRT_condition.(groupLabel),'b--');
    h3=xline(3,'b--');
    if expIdx == 1
        legend([h1 h2],'Stimulus onset', 'Median RT')
    end
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1),yLimits(2)])
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ' II(S;R;C) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])

end
sgtitle('II(S;R;C) over time per experimental condition')
exportgraphics(gcf, 'intersection_newnull_old.png')

% saveas(gcf,'intersection_old_design', 'eps')


%%
figure()
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
    subplot(1,numel(experimental_groups),expIdx)
    hold on
    tmpMEAN = mean(pooled_i_sr.(groupLabel)(:,:,1),1);
    tmpSh = mean(mean(pooled_i_sr.(groupLabel)(:,4:4:end,2:end),3),'all');
    plot(params.times,tmpMEAN-tmpSh)
    tmpSEM=std(pooled_i_sr.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
    stim_start = floor(params.tFrames*1.5/params.trial_duration);
    null_pool =mean(pooled_i_sr.(groupLabel)(:,1:stim_start,1),1);
    significant_points = squeeze(tmpMEAN) > prctile(null_pool,threshold_percentile);
    y = tmpMEAN-tmpSh;
    plot(time_axe,y); hold on
    plot(time_axe(significant_points),y(significant_points), 'o')
    yline(0,'--')
    h1=xline(1.5,'r--');
    h2=xline(1.5+medianRT_condition.(groupLabel),'b--');
    h3=xline(3,'b--');
    if expIdx == 1
        legend([h1 h2 h3],'Stimulus onset', 'Median RT', 'Stimulus offset')
    end
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1),yLimits(2)])
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ' I(S;R) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])

    tmpMEAN = mean(pooled_i_rc.(groupLabel)(:,:,1),1);
    tmpSh = mean(mean(pooled_i_rc.(groupLabel)(:,4:4:end,2:end),3),'all');
    % tmpMEAN = mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,1),1);
    % tmpSh = mean(mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,2:end),3),'all');

    % plot(params.times,tmpMEAN-tmpSh)
    tmpSEM=std(pooled_i_rc.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_rc.(groupLabel),1));
    % tmpSEM=std(pooled_i_sr_fixedLick.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr_fixedLick.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
    %plot(params.times,prctile(squeeze(mean(pooled_i_rc.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
    significant_points = squeeze(tmpMEAN) > prctile(null_pool,threshold_percentile);
    y = tmpMEAN-tmpSh;
    plot(time_axe,y)
    plot(time_axe(significant_points),y(significant_points), 'o')
    yline(0,'--')
    xline(1.5,'r--')
    xline(1.5+medianRT_condition.(groupLabel),'b--')
    h3=xline(3,'b--');
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1),yLimits(2)])
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ' I(R;C) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
    tmpMEAN = mean(pooled_ii.(groupLabel)(:,:,1),1);
    tmpSh = mean(mean(pooled_ii.(groupLabel)(:,:,2:end),3),'all');
    plot(params.times,tmpMEAN-tmpSh)
    tmpSEM=2*std(pooled_ii.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_ii.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
    %plot(params.times,prctile(squeeze(mean(pooled_i_sr.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
    stim_start = floor(params.tFrames*1.5/params.trial_duration);
    null_pool =mean(pooled_ii.(groupLabel)(:,1:stim_start,1),1);
    significant_points = squeeze(tmpMEAN) > prctile(null_pool,threshold_percentile);
    y = tmpMEAN-tmpSh;
    plot(time_axe,y); hold on
    plot(time_axe(significant_points),y(significant_points), 'o')
end
sgtitle(['I(S;R) and I(R;C) over time per experimental condition'])
exportgraphics(gcf, 'everything_newnull_old.png')

%%
figure();
tiledlayout(1, numel(experimental_groups), 'Padding', 'compact', 'TileSpacing', 'compact');

for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end

    medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel), 50);
    nexttile(expIdx)
    hold on

    % Constants
    stim_onset = 1.5;
    stim_start_frame = floor(params.tFrames * stim_onset / params.trial_duration);
    time = params.times;
    nCells = size(pooled_i_sr.(groupLabel), 1);
    BP_avg = mean(BP_condition.(groupLabel), 2);

    % --- I(S;R)
    tmpMean   = mean(pooled_i_sr.(groupLabel)(:,:,1), 1);
    tmpShift  = mean(mean(pooled_i_sr.(groupLabel)(:,4:4:end,2:end), [2 3], 'omitnan'));
    tmpSEM    = std(pooled_i_sr.(groupLabel)(:,:,1), [], 1) / sqrt(nCells);
    null_pool = mean(pooled_i_sr.(groupLabel)(:,1:stim_start_frame,1), 1);

    y = squeeze(tmpMean - tmpShift);
    plotWithShadedError(time, y, squeeze(tmpSEM), 'b', [0.6 0.6 1]);
    sigPts = tmpMean > prctile(null_pool, threshold_percentile);
    plot(time(sigPts), y(sigPts), 'bo')

    % --- I(R;C)
    tmpMean  = mean(pooled_i_rc.(groupLabel)(:,:,1), 1);
    tmpShift = mean(mean(pooled_i_rc.(groupLabel)(:,4:4:end,2:end), [2 3], 'omitnan'));
    tmpSEM   = std(pooled_i_rc.(groupLabel)(:,:,1), [], 1) / sqrt(nCells);
    % null_pool = mean(pooled_i_rc.(groupLabel)(:,1:stim_start_frame,1), 1);

    y = squeeze(tmpMean - tmpShift);
    plotWithShadedError(time, y, squeeze(tmpSEM), 'r', [1 0.6 0.6]);
    sigPts = tmpMean > prctile(null_pool, threshold_percentile);
    plot(time(sigPts), y(sigPts), 'ro')

    % --- II
    tmpMean = mean(pooled_ii.(groupLabel)(:,:,1), 1);
    tmpShift = mean(mean(pooled_ii.(groupLabel)(:,:,2:end), [2 3], 'omitnan'));
    tmpSEM = 2 * std(pooled_ii.(groupLabel)(:,:,1), [], 1) / sqrt(nCells);
    null_pool = mean(pooled_ii.(groupLabel)(:,1:stim_start_frame,1), 1);

    y = squeeze(tmpMean - tmpShift);
    plotWithShadedError(time, y, squeeze(tmpSEM), 'k', [0.8 0.8 0.8]);
    sigPts = tmpMean > prctile(null_pool, threshold_percentile);
    plot(time(sigPts), y(sigPts), 'ko')

    % --- Reference lines
    yline(0, '--k');
    h1 = xline(stim_onset, 'r--', 'LineWidth', 1.2);
    h2 = xline(stim_onset + medianRT_condition.(groupLabel), 'b--', 'LineWidth', 1.2);
    h3=xline(3,'b--');

    % --- Labels and title
    if expIdx == 1
        legend([h1 h2 h3], {'Stimulus Onset', 'Median RT', 'STimulus Offset'}, 'Location', 'northeast');
    end
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1), yLimits(2)])
    xlim([xLimits(1), xLimits(2)])
    title(sprintf('%s\nn=%d cells; avg BP=%.2f', plot_labels{expIdx}, nCells, BP_avg));
end

sgtitle('I(S;R), I(R;C), and II over time per experimental condition')
exportgraphics(gcf, 'everything2_newnull_old.png')

%% ---- Helper Function: Native Shaded Error Plot ----
function plotWithShadedError(x, y, err, lineSpec, shadeColor)
if nargin < 4, lineSpec = 'k'; end
if nargin < 5, shadeColor = [0.8 0.8 0.8]; end

% Shaded area
fill([x, fliplr(x)], [y+err, fliplr(y-err)], ...
    shadeColor, 'EdgeColor', 'none', 'FaceAlpha', 0.3); hold on;

% Line
plot(x, y, lineSpec, 'LineWidth', 1.5);
end


%% Plot: Stimulus, Choice, and Intersection Info Together
% figure('Position', [100, 100, 1000, 400]);
% set(gcf, 'Color', 'w');

% Define colors (colorblind-friendly)
colors = [...
    0.35, 0.70, 0.90;  % Light Blue (stim)
    0.90, 0.60, 0.0;   % Orange (choice)
    0.56, 0.0, 1.0     % Purple (intersection)
    ];
experimental_groups = {'expertWithWhiskers','trim',{'fan','expertWithWhiskersfan'},'trimfan','trimmmz'}; % Experimental conditions that we want to pool and plot

titles = {'eW', 'eWTrim', 'eW + fan ipsi','eWTrim + fan ipsi', 'eWTrim + mmz'};

figure('Position', [100, 100, 300*numel(experimental_groups), 400]);
tiledlayout(1, numel(experimental_groups), 'Padding', 'compact', 'TileSpacing', 'compact');

for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    nexttile()

    % Smoothed shaded error bars using standard error
    stim_mean = mean(pooled_i_sr.(groupLabel)(:,:,1), 1);
    stim_sem = std(pooled_i_sr.(groupLabel)(:,:,1), [], 1) / sqrt(size(pooled_i_sr.(groupLabel),1));
    % null_pool = mean(pooled_ii.(groupLabel)(:,1:stim_start_frame,1), 1);
    % stim_null = mean(pooled_i_sr.(groupLabel)(:,1:stim_start_frame,1),1);
    stim_null = mean(mean(mean(pooled_i_sr.(groupLabel)(:,1:stim_start_frame,1),3), 1));

    choice_mean = mean(pooled_i_rc.(groupLabel)(:,:,1), 1);
    choice_sem = std(pooled_i_rc.(groupLabel)(:,:,1), [], 1) / sqrt(size(pooled_i_rc.(groupLabel),1));
    choice_null = mean(mean(mean(pooled_i_rc.(groupLabel)(:,1:stim_start_frame,1),3), 1));
    % choice_null = stim_null;

    inter_mean = mean(pooled_ii.(groupLabel)(:,:,1), 1);
    inter_sem = std(pooled_ii.(groupLabel)(:,:,1), [], 1) / sqrt(size(pooled_ii.(groupLabel),1));
    inter_null = mean(mean(mean(pooled_ii.(groupLabel)(:,1:stim_start_frame,1),3), 1));
    % inter_null = stim_null;
    hold on

    % Plot each info type
    h1=shadedErrorBar(time_axe, stim_mean - stim_null, stim_sem, ...
        {'Color', colors(1,:), 'LineWidth', 2}, true);

    h2=shadedErrorBar(time_axe, choice_mean - choice_null, choice_sem, ...
        {'Color', colors(2,:), 'LineWidth', 2}, true);

    h3=shadedErrorBar(time_axe, inter_mean - inter_null, inter_sem, ...
        {'Color', colors(3,:), 'LineWidth', 2}, true);

    % Significant points (example only shown for stim)
    % null_pool = stim_null;
    stim_null = mean(mean(mean(pooled_i_sr.(groupLabel)(:,1:45,:),3), [1 3]));
    null_pool = mean(pooled_i_sr.(groupLabel)(:,1:stim_start_frame,:), [1 3])-mean(stim_null);
    null_pool_ii = mean(pooled_ii.(groupLabel)(:,1:stim_start_frame,:), [1 3]);

    sig_stim = (stim_mean - stim_null) > prctile(null_pool, threshold_percentile);
    plot(time_axe(sig_stim), 0.128*ones(size(time_axe(sig_stim))), 'o', 'Color', colors(1,:), 'MarkerSize', 5, 'LineWidth', 1.2);
    sig_choi = (choice_mean - choice_null) > prctile(null_pool, threshold_percentile);
    plot(time_axe(sig_choi), 0.124*ones(size(time_axe(sig_choi))), 'o', 'Color', colors(2,:), 'MarkerSize', 5, 'LineWidth', 1.2);
    sig_inter = (inter_mean - inter_null) > prctile(null_pool, threshold_percentile);
    plot(time_axe(sig_inter), 0.12*ones(size(time_axe(sig_inter))), 'o', 'Color', colors(3,:), 'MarkerSize', 5, 'LineWidth', 1.2);

    % Time markers
    x1 = xline(1.5, '--', 'Color', [0.3, 0.3, 0.3], 'LineWidth', 1); % Stim On
    x2 = xline(3, '--', 'Color', [0.3, 0.3, 0.3], 'LineWidth', 1);   % Stim Off
    x3 = xline(1.5+medianRT_condition.(groupLabel), '--', 'Color', [0.2, 0.7, 0.2], 'LineWidth', 1); % Resp Window Start


    % Aesthetics
    xlabel('Time [s]', 'FontSize', 14)
    ylabel('Information [bits]', 'FontSize', 14)
    if expIdx==1
        legend([h1.mainLine, h2.mainLine, h3.mainLine, x1, x3], ...
            {'Stimulus I(S;R)', 'Choice I(R;C)', 'Intersection II(S;R;C)', ...
            'Stim. Onset and Offset', 'Median Reaction Time'}, ...
            'Location', 'northeast', 'FontSize', 12)
    end
    title(titles{expIdx}, 'FontSize', 16)
    xlim([1.4, 3.1])
    ylim([-0.002, 0.13])
    grid on
    box off
    set(gca, 'FontSize', 12)
end
set(gcf, 'Renderer', 'painters');
print(gcf, '-dsvg', 'all_info_old_design');

%% Plot: Stimulus, Choice, and Intersection Info Together (CLEAN)
% Requirements: pooled_i_sr, pooled_i_rc, pooled_ii, experimental_groups,
% params.times, pooledRTs_condition (optional), threshold_percentile

% --- Config
colors = [0.35,0.70,0.90; 0.90,0.60,0.0; 0.56,0.0,1.0]; % stim / choice / intersection
titles = {'eW', 'eWTrim', 'eW + fan ipsi','eWTrim + fan ipsi', 'eWTrim + mmz'};

time = params.times(:)';                                  % ensure row vector
stim_on  = 1.5;
stim_off = 3.0;

% Pre-stim index (guarded)
pre_idx = find(time <= stim_on);
if isempty(pre_idx), pre_idx = 1; end
pre_last = pre_idx(end);

% Median RT per condition if available
medianRT_condition = struct();
if exist('pooledRTs_condition','var')
    for ii = 1:numel(experimental_groups)
        gl = experimental_groups{ii}; if iscell(gl), gl = gl{1}; end
        if isfield(pooledRTs_condition, gl) && ~isempty(pooledRTs_condition.(gl))
            medianRT_condition.(gl) = prctile(pooledRTs_condition.(gl), 50);
        else
            medianRT_condition.(gl) = NaN;
        end
    end
end

% --- Figure
figure('Position', [100, 100, 300*numel(experimental_groups), 400], 'Color','w');
tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact');

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl), gl = gl{1}; end
    nexttile; hold on;

    % Sizes / guards
    nS = size(pooled_i_sr.(gl),1); nC = size(pooled_i_rc.(gl),1); nI = size(pooled_ii.(gl),1);
    nS = max(nS,1); nC = max(nC,1); nI = max(nI,1);

    % --- Means & SEMs (over cells)
    stim_mean   = squeeze(mean(pooled_i_sr.(gl)(:,:,1),1));
    stim_sem    = squeeze(std(pooled_i_sr.(gl)(:,:,1),[],1)) / sqrt(nS);

    choice_mean = squeeze(mean(pooled_i_rc.(gl)(:,:,1),1));
    choice_sem  = squeeze(std(pooled_i_rc.(gl)(:,:,1),[],1)) / sqrt(nC);

    inter_mean  = squeeze(mean(pooled_ii.(gl)(:,:,1),1));
    inter_sem   = squeeze(std(pooled_ii.(gl)(:,:,1),[],1)) / sqrt(nI);

    % --- Baseline/null (scalar per info type): mean of shuffled within pre-stim
    % falls back to real pre-stim if no shuffles
    % has_shuff_S = (size(pooled_i_sr.(gl),3) > 1);
    % has_shuff_C = (size(pooled_i_rc.(gl),3) > 1);
    % has_shuff_I = (size(pooled_ii.(gl),3) > 1);

    stim_null   = mean(pooled_i_sr.(gl)(:,1:pre_last,:), 'all');
    choice_null = mean(pooled_i_rc.(gl)(:,1:pre_last,:), 'all');
    inter_null  = mean(pooled_ii.(gl)(:,1:pre_last,:), 'all');

    % --- Baseline-corrected signals
    y_stim   = stim_mean   - mean(stim_mean(1:pre_last));   %stim_null;
    y_choice = choice_mean - mean(choice_mean(1:pre_last)); %choice_null;
    y_inter  = inter_mean  - mean(inter_mean(1:pre_last));  %inter_null;

    % --- Null pools for significance (centered pre-stim across cells/shuffles)
    null_stim  = mean(pooled_i_sr.(gl)(:,1:pre_last,:),1)  - mean(stim_mean(1:pre_last));    % mean(pooled_i_sr.(gl)(:,1:pre_last,:),'all');
    null_choice= mean(pooled_i_rc.(gl)(:,1:pre_last,:),1)  - mean(choice_mean(1:pre_last));  % mean(pooled_i_rc.(gl)(:,1:pre_last,:),'all');
    null_inter = mean(pooled_ii.(gl)(:,1:pre_last,:),1)    - mean(inter_mean(1:pre_last));   % mean(pooled_ii.(gl)(:,1:pre_last,:),'all');

    % --- Plot with shadedErrorBar; hide patches in legend
    hStim   = shadedErrorBar(time, y_stim,   stim_sem,   {'Color',colors(1,:), 'LineWidth',2}, true);
    hChoice = shadedErrorBar(time, y_choice, choice_sem, {'Color',colors(2,:), 'LineWidth',2}, true);
    hInter  = shadedErrorBar(time, y_inter,  inter_sem,  {'Color',colors(3,:), 'LineWidth',2}, true);
    if isfield(hStim,'patch'),   set(hStim.patch,  'HandleVisibility','off');   end
    if isfield(hChoice,'patch'), set(hChoice.patch,'HandleVisibility','off');   end
    if isfield(hInter,'patch'),  set(hInter.patch, 'HandleVisibility','off');   end

    % --- Significance markers
    sig_stim   = y_stim   > prctile(null_stim(:),   threshold_percentile);
    sig_choice = y_choice > prctile(null_choice(:), threshold_percentile);
    sig_inter  = y_inter  > prctile(null_inter(:),  threshold_percentile);
    sig_inter  = sig_stim & sig_choice & sig_inter;
    plot(time(sig_stim),   0.128*ones(nnz(sig_stim),1),   'o', 'Color', colors(1,:), 'MarkerSize',5, 'LineWidth',1.2);
    plot(time(sig_choice), 0.124*ones(nnz(sig_choice),1), 'o', 'Color', colors(2,:), 'MarkerSize',5, 'LineWidth',1.2);
    plot(time(sig_inter),  0.120*ones(nnz(sig_inter),1),  'o', 'Color', colors(3,:), 'MarkerSize',5, 'LineWidth',1.2);

    % --- Event lines
    xStimOn  = xline(stim_on,  '--', 'Color', [.3 .3 .3], 'LineWidth', 1.2);
    xStimOff = xline(stim_off, '--', 'Color', [.3 .3 .3], 'LineWidth', 1.2);

    hasRT = isfield(medianRT_condition, gl) && ~isnan(medianRT_condition.(gl));
    if hasRT
        xResp   = xline(stim_on + medianRT_condition.(gl), '--', 'Color', [.2 .7 .2], 'LineWidth', 1.2);

    end

    % --- Axes & title
    xlabel('Time [s]'); ylabel('Information [bits]');
    xlim([1.4, 3.1]); ylim([-0.002, 0.13]);
    grid on; box off;
    title(titles{expIdx});

    % --- Legend (bind to actual handles, once)
    if expIdx == 1
        if hasRT
            legend([hStim.mainLine, hChoice.mainLine, hInter.mainLine, xStimOn, xStimOff, xResp], ...
                {'Stimulus I(S;R)', 'Choice I(R;C)', 'Intersection II(S;R;C)', ...
                'Stimulus on', 'Stimulus off', 'Median RT'}, ...
                'Location','northeast');
        else
            legend([hStim.mainLine, hChoice.mainLine, hInter.mainLine, xStimOn, xStimOff], ...
                {'Stimulus I(S;R)', 'Choice I(R;C)', 'Intersection II(S;R;C)', ...
                'Stimulus on', 'Stimulus off'}, ...
                'Location','northeast');
        end
    end
end

set(gcf,'Renderer','painters');
print(gcf,'-dsvg','all_info_old_design');
exportgraphics(gcf,'all_info_old_design.png','Resolution',300);


%% ======= Two-line combined plot with SHARED Y-AXIS =======
% Plots: (I(S;R) − II) and (I(R;C) − II) for each condition
% Assumes: experimental_groups, plot_labels, pooled_i_sr, pooled_i_rc, pooled_ii,
%          params.times, pooledRTs_condition (optional), threshold_percentile.

if ~exist('threshold_percentile','var') || isempty(threshold_percentile)
    threshold_percentile = 99.9;
end

time = params.times(:)';        % ensure row
stim_on  = 1.5;
stim_off = 3.0;

time = time - stim_on;        % ensure row
stim_on  = 0;
stim_off = 1.5;


% Pre-stim indices (strictly before stim_on)
pre_idx = find(time < stim_on); if isempty(pre_idx), pre_idx = 1; end
pre_last = pre_idx(end);

% Median RT per condition (if available)
medianRT_condition = struct();
for ii = 1:numel(experimental_groups)
    gl = experimental_groups{ii}; if iscell(gl), gl = gl{1}; end
    if exist('pooledRTs_condition','var') && isfield(pooledRTs_condition, gl) && ~isempty(pooledRTs_condition.(gl))
        medianRT_condition.(gl) = prctile(pooledRTs_condition.(gl), 50);
    else
        medianRT_condition.(gl) = NaN;
    end
end

% Colors: [Stimulus−Intersection; Choice−Intersection]
colors = [0.35, 0.70, 0.90;   % S−I
    0.90, 0.60, 0.00];  % C−I

% -------- Pre-pass: compute curves & SEMs, and global y-limits --------
curves = struct();        % store per-group data to avoid recomputation
global_min = +inf;
global_max = -inf;

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl), gl = gl{1}; end

    % Means over cells (real = 3rd-dim index 1)
    stim_mean   = squeeze(mean(pooled_i_sr.(gl)(:,:,1),1));
    choice_mean = squeeze(mean(pooled_i_rc.(gl)(:,:,1),1));
    lick_mean   = squeeze(mean(pooled_i_rl.(gl)(:,:,1),1));
    inter_mean  = squeeze(mean(pooled_ii.(gl)(:,:,1),1));

    % SEMs over cells
    nS = max(1, size(pooled_i_sr.(gl),1));
    nC = max(1, size(pooled_i_rc.(gl),1));
    nL = max(1, size(pooled_i_rl.(gl),1));
    nI = max(1, size(pooled_ii.(gl),1));
    stim_sem   = squeeze(std(pooled_i_sr.(gl)(:,:,1),[],1)) / sqrt(nS);
    choice_sem = squeeze(std(pooled_i_rc.(gl)(:,:,1),[],1)) / sqrt(nC);
    lick_sem   = squeeze(std(pooled_i_rl.(gl)(:,:,1),[],1)) / sqrt(nL);
    inter_sem  = squeeze(std(pooled_ii.(gl)(:,:,1),[],1))   / sqrt(nI);
    stim_bl     = mean(pooled_i_sr.(gl)(:,1:stim_start_frame,1),'all');
    choice_bl   = mean(pooled_i_rc.(gl)(:,1:stim_start_frame,1),'all');
    % lick_bl     = mean(pooled_i_rl.(gl)(:,1:stim_start_frame,1),'all');
    inter_bl    = mean(pooled_ii.(gl)(:,1:stim_start_frame,1),'all');

    stim_mean   = stim_mean   - stim_bl;
    choice_mean = choice_mean - choice_bl;
    % lick_mean   = lick_mean - lick_bl;
    inter_mean  = inter_mean  - inter_bl;

    % Differences and SEM via root-sum-of-squares
    y_SmI   = stim_mean   - inter_mean;
    y_CmI   = choice_mean - inter_mean;
    sem_SmI = sqrt(stim_sem.^2   + inter_sem.^2);
    sem_CmI = sqrt(choice_sem.^2 + inter_sem.^2);
    y_SmIsh = mean(pooled_i_sr.(gl)(:,1:stim_start_frame,2:end) - ...
        pooled_ii.(gl)(:,1:stim_start_frame,2:end),1);
    y_SmIsh = y_SmIsh - stim_bl + inter_bl;
    y_CmIsh = mean(pooled_i_rc.(gl)(:,1:stim_start_frame,2:end) - ...
        pooled_ii.(gl)(:,1:stim_start_frame,2:end),1);
    y_CmIsh = y_CmIsh  - choice_bl + inter_bl;
    y_SmIsh = y_SmIsh(:);
    y_CmIsh = y_CmIsh(:);


    % Baseline subtraction using pre-stim window
    % y_SmI = y_SmI - mean(y_SmI(1:pre_last));
    % y_CmI = y_CmI - mean(y_CmI(1:pre_last));

    % Save
    curves(expIdx).gl      = gl;
    curves(expIdx).y_SmI   = y_SmI;
    curves(expIdx).y_CmI   = y_CmI;
    curves(expIdx).sem_SmI = sem_SmI;
    curves(expIdx).sem_CmI = sem_CmI;
    curves(expIdx).y_SmIsh = y_SmIsh;
    curves(expIdx).y_CmIsh = y_CmIsh;

    % Track global min/max including SEM bands
    global_min = min(global_min, min([y_SmI - sem_SmI, y_CmI - sem_CmI]));
    global_max = max(global_max, max([y_SmI + sem_SmI, y_CmI + sem_CmI]));
end

% Nice padding
pad = 0.06 * (global_max - global_min + eps);
common_ylim = [global_min - pad, global_max + pad];

% -------- Plot with shared y-axis --------
figure('Position',[100,100,300*numel(experimental_groups),400],'Color','w');
tl = tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact');

for expIdx = 1:numel(experimental_groups)
    gl = curves(expIdx).gl;
    nexttile; hold on;

    % Curves
    hSmI = shadedErrorBar(time, curves(expIdx).y_SmI, curves(expIdx).sem_SmI, ...
        {'Color',colors(1,:), 'LineWidth',2}, true);
    hCmI = shadedErrorBar(time, curves(expIdx).y_CmI, curves(expIdx).sem_CmI, ...
        {'Color',colors(2,:), 'LineWidth',2}, true);

    % Significance markers vs. own pre-stim distribution
    thr_SmI = prctile(abs(curves(expIdx).y_SmIsh), threshold_percentile,'all');
    thr_CmI = prctile(abs(curves(expIdx).y_CmIsh), threshold_percentile,'all');
    sig_SmI = abs(curves(expIdx).y_SmI) > thr_SmI;
    sig_CmI = abs(curves(expIdx).y_CmI) > thr_CmI;

    % --- Two-sided equal-tail empirical p-values with +1 smoothing ---
    mask = (time >= 1.4) & (time <= 3.1);

    null_S = abs(curves(expIdx).y_SmIsh(:));  % vector of baseline/shuffle diffs (S−I)
    null_C = abs(curves(expIdx).y_CmIsh(:));  % vector of baseline/shuffle diffs (C−I)

    obs_S  = abs(curves(expIdx).y_SmI(:))';   % 1×T
    obs_C  = abs(curves(expIdx).y_CmI(:))';   % 1×T

    NnullS = numel(null_S);
    NnullC = numel(null_C);

    % Empirical two-sided p = P( |null| >= |obs| )
    p_S = arrayfun(@(v) (sum(null_S >= v) + 1) / (NnullS + 1), obs_S);
    p_C = arrayfun(@(v) (sum(null_C >= v) + 1) / (NnullC + 1), obs_C);

    % --- FDR in post-stim window only ---
    q_S_win = mafdr(p_S(mask), 'BHFDR', true);
    q_C_win = mafdr(p_C(mask), 'BHFDR', true);

    alpha_q = 0.001;
    h_S = (p_S<(1-threshold_percentile/100)); %false(size(time)); h_S(mask) = q_S_win < alpha_q;
    h_C = (p_C<(1-threshold_percentile/100)); %false(size(time)); h_C(mask) = q_C_win < alpha_q;
    h_S = abs(curves(expIdx).y_SmI) > prctile(abs(curves(expIdx).y_SmIsh(:)), threshold_percentile);
    h_C = abs(curves(expIdx).y_CmI) > prctile(abs(curves(expIdx).y_CmIsh(:)), threshold_percentile);
    % yline(prctile(abs(curves(expIdx).y_SmIsh(:)),threshold_percentile))
    % yline(prctile(abs(curves(expIdx).y_CmIsh(:)),threshold_percentile))


    ylim(common_ylim); xlim([1.4 - 1.5, 3.1 - 1.5]);
    yl = ylim; yTop = yl(2); ySpan = yl(2)-yl(1);

    plot(time(h_S), (yTop - 0.05*ySpan) * ones(nnz(h_S),1), 'o', ...
         'Color', colors(1,:), 'MarkerSize',5, 'LineWidth',1.1);
    plot(time(h_C), (yTop - 0.09*ySpan) * ones(nnz(h_C),1), 'o', ...
         'Color', colors(2,:), 'MarkerSize',5, 'LineWidth',1.1);

    % Event lines
    xStimOn  = xline(stim_on,'--','Color',[.3 .3 .3], 'LineWidth',1.2);
    xStimOff = xline(stim_off,'--','Color',[.3 .3 .3], 'LineWidth',1.2);
    medRT = medianRT_condition.(gl);
    if ~isnan(medRT)
        xRT = xline(stim_on + medRT,'--','Color',[.2 .7 .2], 'LineWidth',1.2);
    else
        xRT = gobjects(1);
    end

    % Labels & title
    grid on; box off;
    xlabel('Time [s]'); ylabel('Information [bits]');
    title(plot_labels{expIdx});

    % Legend on first panel only
    if expIdx == 1
        if isgraphics(xRT)
            legend([hSmI.mainLine, hCmI.mainLine, xStimOn, xStimOff, xRT], ...
                {'Pure Stimulus Information', 'Pure Choice Information', ...
                'Stimulus on', 'Stimulus off', 'Median RT'}, ...
                'Location','northeast');
        else
            legend([hSmI.mainLine, hCmI.mainLine, xStimOn, xStimOff], ...
                {'Pure Stimulus Information', 'Pure Choice Information', ...
                'Stimulus on', 'Stimulus off'}, ...
                'Location','northeast');
        end
    end
end

% sgtitle('I(S;R)−II and I(R;C)−II over time per experimental condition (shared y-axis)');
set(gcf,'Renderer','painters');
print(gcf,'-dsvg','all_info_minus_intersection_old_design');
exportgraphics(gcf,'all_info_minus_intersection_old_design.png','Resolution',300);
%% Plot: Stimulus, Choice, Lick, and Intersection Info Together (CLEAN)
% Requirements: pooled_i_sr, pooled_i_rc, pooled_i_rl, pooled_ii, experimental_groups,
% params.times, pooledRTs_condition (optional), threshold_percentile

% --- Config
colors = [ ...
    0.35, 0.70, 0.90;   % stim (S;R)
    0.90, 0.60, 0.00;   % choice (R;C)
    0.20, 0.70, 0.20;   % lick (R;L)
    0.56, 0.00, 1.00];  % intersection II
titles = {'eW', 'eWTrim', 'eW + fan ipsi','eWTrim + fan ipsi', 'eWTrim + mmz'};

time = params.times(:)';          % ensure row vector
stim_on  = 1.5;
stim_off = 3.0;

time = time - stim_on;          % ensure row vector
stim_on  = 0;
stim_off = stim_off - stim_on;

% Pre-stim index (guarded)
pre_idx = find(time <= stim_on);
if isempty(pre_idx), pre_idx = 1; end
pre_last = pre_idx(end);

% Median RT per condition if available
medianRT_condition = struct();
if exist('pooledRTs_condition','var')
    for ii = 1:numel(experimental_groups)
        gl = experimental_groups{ii}; if iscell(gl), gl = gl{1}; end
        if isfield(pooledRTs_condition, gl) && ~isempty(pooledRTs_condition.(gl))
            medianRT_condition.(gl) = prctile(pooledRTs_condition.(gl), 50);
        else
            medianRT_condition.(gl) = NaN;
        end
    end
end

% --- Figure
figure('Position', [100, 100, 300*numel(experimental_groups), 400], 'Color','w');
tiledlayout(1, numel(experimental_groups), 'Padding','compact','TileSpacing','compact');

for expIdx = 1:numel(experimental_groups)
    gl = experimental_groups{expIdx}; if iscell(gl), gl = gl{1}; end
    nexttile; hold on;

    % Sizes / guards
    nS = size(pooled_i_sr.(gl),1); nS = max(nS,1);
    nC = size(pooled_i_rc.(gl),1); nC = max(nC,1);
    % nL = size(pooled_i_rl.(gl),1); nL = max(nL,1);
    nI = size(pooled_ii.(gl),1);   nI = max(nI,1);

    % --- Means & SEMs (over cells)
    stim_mean   = squeeze(mean(pooled_i_sr.(gl)(:,:,1),1));
    stim_sem    = squeeze(std(pooled_i_sr.(gl)(:,:,1),[],1)) / sqrt(nS);

    choice_mean = squeeze(mean(pooled_i_rc.(gl)(:,:,1),1));
    choice_sem  = squeeze(std(pooled_i_rc.(gl)(:,:,1),[],1)) / sqrt(nC);

    % lick_mean   = squeeze(mean(pooled_i_rlsmall.(gl)(:,:,1),1));
    % lick_sem    = squeeze(std(pooled_i_rlsmall.(gl)(:,:,1),[],1)) / sqrt(nL);

    inter_mean  = squeeze(mean(pooled_ii.(gl)(:,:,1),1));
    inter_sem   = squeeze(std(pooled_ii.(gl)(:,:,1),[],1)) / sqrt(nI);

    % --- Baseline-corrected signals (center to each trace's own pre-stim mean)
    y_stim   = stim_mean   - mean(stim_mean(15:pre_last));
    y_choice = choice_mean - mean(choice_mean(15:pre_last));
    % y_lick   = lick_mean   - mean(lick_mean(15:pre_last));
    y_inter  = inter_mean  - mean(inter_mean(15:pre_last));

    % --- Null pools for significance (centered pre-stim across cells/shuffles)
    null_stim   = mean(pooled_i_sr.(gl)(:,15:pre_last,:),1)  - mean(stim_mean(15:pre_last));
    null_choice = mean(pooled_i_rc.(gl)(:,15:pre_last,:),1)  - mean(choice_mean(15:pre_last));
    % null_lick   = mean(pooled_i_rl.(gl)(:,15:pre_last,:),1)  - mean(lick_mean(15:pre_last));
    null_inter  = mean(pooled_ii.(gl)(:,15:pre_last,:),1)    - mean(inter_mean(15:pre_last));

    % --- Plot with shadedErrorBar; hide patches in legend
    hStim   = shadedErrorBar(time, y_stim,   stim_sem,   {'Color',colors(1,:), 'LineWidth',2}, true);
    hChoice = shadedErrorBar(time, y_choice, choice_sem, {'Color',colors(2,:), 'LineWidth',2}, true);
    % hLick   = shadedErrorBar(time, y_lick,   lick_sem,   {'Color',colors(3,:), 'LineWidth',2}, true);
    hInter  = shadedErrorBar(time, y_inter,  inter_sem,  {'Color',colors(4,:), 'LineWidth',2}, true);
    if isfield(hStim,'patch'),   set(hStim.patch,  'HandleVisibility','off');   end
    if isfield(hChoice,'patch'), set(hChoice.patch,'HandleVisibility','off');   end
    % if isfield(hLick,'patch'),   set(hLick.patch,  'HandleVisibility','off');   end
    if isfield(hInter,'patch'),  set(hInter.patch, 'HandleVisibility','off');   end

    % --- Significance markers
    sig_stim   = y_stim   > prctile(null_stim(:),   threshold_percentile);
    sig_choice = y_choice > prctile(null_choice(:), threshold_percentile);
    % sig_lick   = y_lick   > prctile(null_lick(:),   threshold_percentile);
    sig_inter  = y_inter  > prctile(null_inter(:),  threshold_percentile);

    plot(time(sig_stim),   0.128*ones(nnz(sig_stim),1),   'o', 'Color', colors(1,:), 'MarkerSize',5, 'LineWidth',1.2);
    plot(time(sig_choice), 0.124*ones(nnz(sig_choice),1), 'o', 'Color', colors(2,:), 'MarkerSize',5, 'LineWidth',1.2);
    % plot(time(sig_lick),   0.120*ones(nnz(sig_lick),1),   'o', 'Color', colors(3,:), 'MarkerSize',5, 'LineWidth',1.2);
    plot(time(sig_inter),  0.116*ones(nnz(sig_inter),1),  'o', 'Color', colors(4,:), 'MarkerSize',5, 'LineWidth',1.2);

    % --- Event lines
    xStimOn  = xline(stim_on,  '--', 'Color', [.3 .3 .3], 'LineWidth', 1.2);
    xStimOff = xline(stim_off, '--', 'Color', [.3 .3 .3], 'LineWidth', 1.2);
    hasRT = isfield(medianRT_condition, gl) && ~isnan(medianRT_condition.(gl));
    if hasRT
        xResp   = xline(stim_on + medianRT_condition.(gl), '--', 'Color', [.2 .7 .2], 'LineWidth', 1.2);
    else
        xResp = gobjects(1);
    end

    % --- Axes & title
    xlabel('Time [s]'); ylabel('Information [bits]');
    xlim([1.4 - 1.5, 3.1 - 1.5]); ylim([-0.002, 0.13]);
    grid on; box off;
    title(titles{expIdx});

    % --- Legend on first panel only
    if expIdx == 1
        if isgraphics(xResp)
            legend([hStim.mainLine, hChoice.mainLine, hLick.mainLine, hInter.mainLine, xStimOn, xStimOff, xResp], ...
                {'Stimulus I(S;R)', 'Choice I(R;C)', 'Lick I(R;L)', 'Intersection II(S;R;C)', ...
                 'Stimulus on', 'Stimulus off', 'Median RT'}, 'Location','northeast');
        else
            legend([hStim.mainLine, hChoice.mainLine, hLick.mainLine, hInter.mainLine, xStimOn, xStimOff], ...
                {'Stimulus I(S;R)', 'Choice I(R;C)', 'Lick I(R;L)', 'Intersection II(S;R;C)', ...
                 'Stimulus on', 'Stimulus off'}, 'Location','northeast');
        end
    end
end

set(gcf,'Renderer','painters');
print(gcf,'-dsvg','all_info_old_design_with_lick');
exportgraphics(gcf,'all_info_old_design_with_lick.png','Resolution',300);
