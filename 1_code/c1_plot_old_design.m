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
load([params.resultsPath,'/info_analysis_remBaseline_II_bignull11-Mar-2025.mat'])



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
                pooled_i_sr_fixedLick.(expCondition) = cat(1,pooled_i_sr_fixedLick.(expCondition),i_sr_fixedLick.(subjLab).(sessLab));
                pooled_i_sr_L_licks.(expCondition) = cat(1,pooled_i_sr_L_licks.(expCondition),i_sr_L_licks.(subjLab).(sessLab));
                pooled_i_sr_H_licks.(expCondition) = cat(1,pooled_i_sr_H_licks.(expCondition),i_sr_H_licks.(subjLab).(sessLab));
                pooled_i_rc.(expCondition) = cat(1,pooled_i_rc.(expCondition),i_rc.(subjLab).(sessLab));
                pooled_ii.(expCondition) = cat(1,pooled_ii.(expCondition),ii.(subjLab).(sessLab));
                i_sr_session.(expCondition) = cat(1,i_sr_session.(expCondition),mean(i_sr.(subjLab).(sessLab),1));
                i_sr_fixedLick_session.(expCondition) = cat(1,i_sr_fixedLick_session.(expCondition),mean(i_sr_fixedLick.(subjLab).(sessLab),1));
                i_sr_L_licks_session.(expCondition) = cat(1,i_sr_L_licks_session.(expCondition),mean(i_sr_L_licks.(subjLab).(sessLab),1));
                i_sr_H_licks_session.(expCondition) = cat(1,i_sr_H_licks_session.(expCondition),mean(i_sr_H_licks.(subjLab).(sessLab),1));

                i_rc_session.(expCondition) = cat(1,i_rc_session.(expCondition),mean(i_rc.(subjLab).(sessLab),1));
                ii_session.(expCondition) = cat(1,ii_session.(expCondition),mean(ii.(subjLab).(sessLab),1));
                
                s0idx = calcium_traces.(subjLab).(sessLab).idx.S0;
                s1idx = calcium_traces.(subjLab).(sessLab).idx.S1;

                tmpPSTH_S0 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s0idx),3);
                pooled_calcium_traces.(expCondition).PSTH.S0 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S0,tmpPSTH_S0);
                tmpPSTH_S1 = mean(calcium_traces.(subjLab).(sessLab).dF_F0(:,:,s1idx),3);
                pooled_calcium_traces.(expCondition).PSTH.S1 = cat(1,pooled_calcium_traces.(expCondition).PSTH.S1,tmpPSTH_S1);

                
                tmpPSTH_S0Sh = zeros(size(tmpPSTH_S0,1), size(tmpPSTH_S0,2), n_shuffles);
                tmpPSTH_S1Sh = zeros(size(tmpPSTH_S1,1), size(tmpPSTH_S1,2), n_shuffles);
                % all_indices = [squeeze(s0idx); squeeze(s1idx)];
                % all_shuffled_indices = arrayfun(@(x) randperm(length(all_indices)), 1:n_shuffles, 'UniformOutput', false);
                dff0 = calcium_traces.(subjLab).(sessLab).dF_F0;
                
                % parfor is =1:n_shuffles
                %     all_shuffled = all_shuffled_indices{is}; %randperm(length(all_indices));
                %     s0idxsh = all_shuffled(1:length(s0idx));
                %     s1idxsh = all_shuffled(length(s0idx)+1:end);
                %     tmpPSTH_S0Sh(:,:,is) = mean(dff0(:,:,s0idxsh),3);
                %     tmpPSTH_S1Sh(:,:,is) = mean(dff0(:,:,s1idxsh),3);
                % end
                % 
                % pooled_calcium_traces.(expCondition).PSTH.S0Sh = cat(1,pooled_calcium_traces.(expCondition).PSTH.S0Sh,tmpPSTH_S0Sh);
                % pooled_calcium_traces.(expCondition).PSTH.S1Sh = cat(1,pooled_calcium_traces.(expCondition).PSTH.S1Sh,tmpPSTH_S1Sh);


                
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
plot_sess = true;
medianRT = median(pooledRTs,'omitnan');
xLimits = [0,4]; %s
yLimits = [-0.01, 0.13];
yLimits_fixedLick = [-0.01, 0.1];
tMin = floor(params.tFrames*xLimits(1)/params.trial_duration); % convert to frames
tMax = floor(params.tFrames*xLimits(2)/params.trial_duration); % convert to frames

threshold_percentile = 95;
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
    %medianRT_condition.(groupLabel) = median(pooledRTs_condition.(groupLabel),'omitnan');
    medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
    subplot(numel(experimental_groups),2,2*expIdx-1)
    hold on
    tmpMEAN = mean(pooled_i_sr.(groupLabel)(:,:,1),1);
    tmpSh = mean(mean(pooled_i_sr.(groupLabel)(:,4:4:end,2:end),3),'all');
    plot(params.times,tmpMEAN-tmpSh)
    tmpSEM=std(pooled_i_sr.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
    %plot(params.times,prctile(squeeze(mean(pooled_i_sr.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
    stim_start = floor(params.tFrames*1.5/params.trial_duration);
    null_pool =mean(pooled_i_sr.(groupLabel)(:,1:stim_start,1),1);
    % null_pool = mean(pooled_i_sr.(groupLabel)(:,4:4:end,2:end),1); % - mean(pooled_i_sr.(groupLabel)(:,:,2:end),'all');
    significant_points = squeeze(tmpMEAN) > prctile(null_pool,threshold_percentile,[2, 3]);
    y = tmpMEAN-tmpSh;
    plot(time_axe,y); hold on
    plot(time_axe(significant_points),y(significant_points), 'o')
    yline(0,'--')
    h1=xline(1.5,'r--');
    h2=xline(1.5+medianRT_condition.(groupLabel),'b--');
    if expIdx == 1
        legend([h1 h2],'Stimulus onset', 'Median RT')
    end
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1),yLimits(2)])
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ' I(S;R) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
    
    subplot(numel(experimental_groups),2,(expIdx*2))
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
    % null_pool = mean(pooled_i_rc.(groupLabel)(:,4:4:end,2:end),1); % - mean(pooled_i_sr.(groupLabel)(:,:,2:end),'all');
    significant_points = squeeze(tmpMEAN) > prctile(null_pool,threshold_percentile,[2, 3]);
    y = tmpMEAN-tmpSh;
    plot(time_axe,y)
    plot(time_axe(significant_points),y(significant_points), 'o')
    yline(0,'--')
    xline(1.5,'r--')
    xline(1.5+medianRT_condition.(groupLabel),'b--')
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1),yLimits(2)])
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ' I(R;C) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
    
end
sgtitle(['I(S;R) and I(R;C) over time per experimental condition'])

figure()
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    %medianRT_condition.(groupLabel) = median(pooledRTs_condition.(groupLabel),'omitnan');
    medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
    subplot(numel(experimental_groups),2,2*expIdx-1)
    hold on
    tmpMEAN = mean(pooled_i_sr.(groupLabel)(:,:,1),1);
    tmpSh = mean(mean(pooled_i_sr.(groupLabel)(:,4:4:end,2:end),3),'all');
    plot(params.times,tmpMEAN-tmpSh)
    tmpSEM=std(pooled_i_sr.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
    %plot(params.times,prctile(squeeze(mean(pooled_i_sr.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
    null_pool = mean(pooled_i_sr.(groupLabel)(:,4:4:end,2:end),1); % - mean(pooled_i_sr.(groupLabel)(:,:,2:end),'all');
    significant_points = squeeze(tmpMEAN) > prctile(null_pool,threshold_percentile,[2, 3]);
    y = tmpMEAN-mean(tmpSh(4:4:end));
    plot(time_axe,y)
    plot(time_axe(significant_points),y(significant_points), 'o')
    yline(0,'--')
    h1=xline(1.5,'r--');
    h2=xline(1.5+medianRT_condition.(groupLabel),'b--');
    if expIdx == 1
        legend([h1 h2],'Stimulus onset', 'Median RT')
    end
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1),yLimits(2)])
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ' I(S;R) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
    
    subplot(numel(experimental_groups),2,(expIdx*2))
    hold on
    
%     tmpMEAN = mean(pooled_i_rc.(groupLabel)(:,:,1),1);
%     tmpSh = mean(mean(pooled_i_rc.(groupLabel)(:,:,2:end),3),1);
    tmpMEAN = mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,1),1);
    tmpSh = mean(mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,2:end),3),'all');

    plot(params.times,tmpMEAN-tmpSh)
    %tmpSEM=std(pooled_i_rc.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_rc.(groupLabel),1));
    tmpSEM=std(pooled_i_sr_fixedLick.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr_fixedLick.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
    %plot(params.times,prctile(squeeze(mean(pooled_i_rc.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
    
    yline(0,'--')
    xline(1.5,'r--')
    xline(1.5+medianRT_condition.(groupLabel),'b--')
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1),yLimits(2)])
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ' fixed lick I(S;R) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
    
end
%sgtitle(['I(S;R) and I(R;C) over time per experimental condition'])
sgtitle(['Stimulus information over time per experimental condition'])

% Plot fixed Lick stimulus
figure()
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    %medianRT_condition.(groupLabel) = median(pooledRTs_condition.(groupLabel),'omitnan');
    subplot(numel(experimental_groups),1,expIdx)
    hold on
    tmpMEAN = mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,1),1);
    tmpSh = mean(mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,2:end),3),'all');
    plot(params.times,tmpMEAN-tmpSh)
    tmpSEM=std(pooled_i_sr_fixedLick.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr_fixedLick.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM)
    %plot(params.times,prctile(squeeze(mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
    yline(0,'--')
    xline(1.5,'r--')
    xline(1.5+medianRT_condition.(groupLabel),'b--')
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits_fixedLick(1),yLimits_fixedLick(2)])
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ' Fixed Lick I(S;R) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
end
sgtitle(['I(S;R) for fixed licking per experimental condition'])

% Plot low vs high licking stimulus info
figure()
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    %medianRT_condition.(groupLabel) = median(pooledRTs_condition.(groupLabel),'omitnan');
    subplot(numel(experimental_groups),1,expIdx)
    hold on
    tmpMEAN = mean(pooled_i_sr_L_licks.(groupLabel)(:,:,1),1);
    tmpSh = mean(mean(pooled_i_sr_L_licks.(groupLabel)(:,:,2:end),3),'all');
    h1=plot(params.times,tmpMEAN-tmpSh,'b');
    tmpSEM=std(pooled_i_sr_L_licks.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr_L_licks.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM,'b')
    
    tmpMEAN = mean(pooled_i_sr_H_licks.(groupLabel)(:,:,1),1);
    tmpSh = mean(mean(pooled_i_sr_H_licks.(groupLabel)(:,:,2:end),3),'all');
    h2=plot(params.times,tmpMEAN-tmpSh,'r');
    tmpSEM=std(pooled_i_sr_H_licks.(groupLabel)(:,:,1),[],1)/sqrt(size(pooled_i_sr_H_licks.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpSh,tmpSEM,'r')
    %plot(params.times,prctile(squeeze(mean(pooled_i_sr_fixedLick.(groupLabel)(:,:,2:end),1)),params.nullPrctile,2))
    yline(0,'--')
    xline(1.5,'r--')
    xline(1.5+medianRT_condition.(groupLabel),'b--')
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits_fixedLick(1),yLimits_fixedLick(2)])
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ' Fixed Lick I(S;R) - ',num2str(size(pooled_i_sr.(groupLabel),1)),' cells; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
    
    if expIdx == 1
        legend([h1,h2],'Low lick','High lick')
    end
end
sgtitle(['I(S;R) for high and low licking rate'])
%% Plot conditional PSTHs (activity for go and no go tones separately)
xLimits = [1.3,3]; %s
TW_start = 1.5;

figPSTH_andDiff = figure();
figPSTH = figure(); figCascadePSTHdiff = figure();
% Initialize an array to store axes handles
axPSTH_andDiffleft  = gobjects(1, numel(experimental_groups));
axPSTH_andDiffright = gobjects(1, numel(experimental_groups));
clear h
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
    TW_end = TW_start + medianRT_condition.(groupLabel);
    
    figure(figPSTH_andDiff);
    axPSTH_andDiffleft(expIdx)  = subplot(numel(experimental_groups),2,(2*expIdx)-1);
    hold on
    tmpMEAN_S0 = mean(pooled_calcium_traces.(groupLabel).PSTH.S0,1);
    tmpMEAN_S1 = mean(pooled_calcium_traces.(groupLabel).PSTH.S1,1);
    h{1}=plot(params.times,tmpMEAN_S0,'r');
    h{2}=plot(params.times,tmpMEAN_S1,'b');
    tmpSEM_S0=std(pooled_calcium_traces.(groupLabel).PSTH.S0,[],1)/sqrt(size(pooled_calcium_traces.(groupLabel).PSTH.S0,1));
    tmpSEM_S1=std(pooled_calcium_traces.(groupLabel).PSTH.S1,[],1)/sqrt(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1));
    shadedErrorBar(params.times,tmpMEAN_S0,tmpSEM_S0,'r')
    shadedErrorBar(params.times,tmpMEAN_S1,tmpSEM_S1,'b')
    xline(1.5,'r--')
    xline(1.5+medianRT_condition.(groupLabel),'b--')
    xlabel('Time [s]')
    ylabel('/DeltaF / F0')
    xlim([xLimits(1),xLimits(2)])
    ylim([-0.1,0.1])
    title([plot_labels{expIdx}, ', ',num2str(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1)),' cells'])
    if expIdx == 1
        legend([h{1} h{2}], 'No go', 'Go')
    end
    
    axPSTH_andDiffright(expIdx)  = subplot(numel(experimental_groups),2,(2*expIdx));
    hold on
    PSTHdiff = pooled_calcium_traces.(groupLabel).PSTH.S1-pooled_calcium_traces.(groupLabel).PSTH.S0;
    tmpMEAN_diff = mean(PSTHdiff,1);
    plot(params.times,tmpMEAN_diff,'k')
    tmpSEM_diff=std(PSTHdiff,[],1)/sqrt(size(PSTHdiff,1));
    shadedErrorBar(params.times,tmpMEAN_diff,tmpSEM_diff,'k')
    xline(1.5,'k--')
    xline(1.5+medianRT_condition.(groupLabel),'r--')
    yline(0,'k--')
    xlabel('Time [s]')
    ylabel('/DeltaF / F0')
    xlim([xLimits(1),xLimits(2)])
    ylim([-0.1,0.1])
    title(['S_1-S_0 ',num2str(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1)),' cells'])
    
    
    figure(figPSTH)
    subplot(3,2,expIdx)
    hold on
    tmpMEAN_S0 = mean(pooled_calcium_traces.(groupLabel).PSTH.S0,1);
    tmpMEAN_S1 = mean(pooled_calcium_traces.(groupLabel).PSTH.S1,1);
    h{1}=plot(params.times,tmpMEAN_S0,'r');
    h{2}=plot(params.times,tmpMEAN_S1,'b');
    tmpSEM_S0=std(pooled_calcium_traces.(groupLabel).PSTH.S0,[],1)/sqrt(size(pooled_calcium_traces.(groupLabel).PSTH.S0,1));
    tmpSEM_S1=std(pooled_calcium_traces.(groupLabel).PSTH.S1,[],1)/sqrt(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1));
    shadedErrorBar(params.times,tmpMEAN_S0,tmpSEM_S0,'r')
    shadedErrorBar(params.times,tmpMEAN_S1,tmpSEM_S1,'b')
    xline(1.5,'k--')
    xline(1.5+medianRT_condition.(groupLabel),'r--')
    xlabel('Time [s]')
    ylabel('/DeltaF / F0')
    xlim([xLimits(1),xLimits(2)])
    title([plot_labels{expIdx}, ', ',num2str(size(pooled_calcium_traces.(groupLabel).PSTH.S1,1)),' cells'])
    if expIdx == 1
        legend([h{1} h{2}], 'No go', 'Go')
    end
    
    figure(figCascadePSTHdiff)
    subplot(3,2,expIdx)
    hold on
    pltY = pooled_calcium_traces.(groupLabel).PSTH.S1-pooled_calcium_traces.(groupLabel).PSTH.S0;
    imagesc(params.times,1:size(pltY,1),pltY,[-0.3,0.3])
    xline(TW_start,'k--','linewidth',2)
    xline(TW_end,'r--','linewidth',2)
    c=colorbar();
    %caxis([0,maxInfoCascade])
    ylabel(c,'Go - no-go activity','FontSize',8,'Rotation',270);
    ylim([1,size(pltY,1)])
    xlim([xLimits(1),xLimits(2)])
    xlabel('Time from tone onset [s]')
    ylabel('Neurons')
    title([groupLabel])

end
figure(figPSTH)
sgtitle(['Mean \DeltaF/F0 traces at fixed stimulus, all cells'])
linkaxes(axPSTH_andDiffleft, 'xy')
linkaxes(axPSTH_andDiffright, 'xy')

figure(figCascadePSTHdiff)
sgtitle(['Difference in \DeltaF/F0 traces at fixed stimulus (Go - no-go), all cells'])
%% Plot stimulus and choice information time profiles (across sessions)
medianRT = median(pooledRTs,'omitnan');
xLimits = [1.3,3]; %s
yLimits = [-0.01, 0.06];
yLimits_fixedLick = [-0.01, 0.02];
tMin = floor(params.tFrames*xLimits(1)/params.trial_duration); % convert to frames
tMax = floor(params.tFrames*xLimits(2)/params.trial_duration); % convert to frames

% Find maximum vals
maxInfo = 0;
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    medianRT_condition.(groupLabel) = median(pooledRTs_condition.(groupLabel),'omitnan');
    %medianRT_condition.(groupLabel) = median(pooledRTs,'omitnan');
%     maxInfo = max([maxInfo, max(mean(i_sr_session.(groupLabel)(:,tMin:tMax,1),1))]);
%     maxInfo = max([maxInfo, max(mean(i_rc_session.(groupLabel)(:,tMin:tMax,1),1))]);
%     maxInfo = max([maxInfo, max(mean(i_sr_fixedLick_session.(groupLabel)(:,tMin:tMax,1),1))]);
end
maxInfo = 0.2;

figure()
% Initialize an array to store axes handles
axPSTH_andDiffleft  = gobjects(1, numel(experimental_groups));
axPSTH_andDiffright = gobjects(1, numel(experimental_groups));
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    
    axPSTH_andDiffleft(expIdx) = subplot(numel(experimental_groups),2,(expIdx*2)-1);
    hold on
    tmpMEAN = mean(i_sr_session.(groupLabel)(:,:,1),1);
    tmpShMEAN = mean(mean(i_sr_session.(groupLabel)(:,:,2:end),3),'all');
    plot(params.times,tmpMEAN-tmpShMEAN)
    tmpSEM=std(i_sr_session.(groupLabel)(:,:,1),[],1)/sqrt(size(i_sr_session.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpShMEAN,tmpSEM)
    %plot(params.times,mean(squeeze(mean(i_sr_session.(groupLabel)(:,:,2:end),1)),2),'k--')
    yline(0,'k--')
    h1=xline(1.5,'r--');
    h2=xline(1.5+medianRT_condition.(groupLabel),'b--');
    xlim([xLimits(1),xLimits(2)])
    if expIdx == 1
        legend([h1 h2],'Stimulus onset', 'Median RT')
    end
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1),yLimits(2)])
    title([plot_labels{expIdx}, ' I(S;R) - ',num2str(size(i_sr_session.(groupLabel),1)),' sessions; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
    
    axPSTH_andDiffright(expIdx) = subplot(numel(experimental_groups),2,(expIdx*2));
    hold on
    tmpMEAN = mean(i_rc_session.(groupLabel)(:,:,1),1);
    tmpShMEAN = mean(mean(i_rc_session.(groupLabel)(:,:,2:end),3),'all');
    plot(params.times,tmpMEAN-tmpShMEAN)
    tmpSEM=std(i_rc_session.(groupLabel)(:,:,1),[],1)/sqrt(size(i_rc_session.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpShMEAN,tmpSEM)
    %plot(params.times,mean(squeeze(mean(i_rc_session.(groupLabel)(:,:,2:end),1)),2),'k--')
    yline(0,'k--')
    xline(1.5,'r--')
    xline(1.5+medianRT_condition.(groupLabel),'b--')
    xlim([xLimits(1),xLimits(2)])
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits(1),yLimits(2)])
    title([plot_labels{expIdx}, ' I(R;C) - ',num2str(size(i_rc_session.(groupLabel),1)),' sessions; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])
    
   
end
sgtitle(['I(S;R), I(R;C) over time per experimental condition'])
linkaxes(axPSTH_andDiffleft, 'xy')
linkaxes(axPSTH_andDiffright, 'xy')

% fixed licking stim. info
figure()
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end

    subplot(numel(experimental_groups),1,(expIdx))
    hold on
    tmpMEAN = mean(i_sr_fixedLick_session.(groupLabel)(:,:,1),1);
    tmpShMEAN = mean(mean(i_sr_fixedLick_session.(groupLabel)(:,:,2:end),3),'all');
    plot(params.times,tmpMEAN-tmpShMEAN)
    tmpSEM=std(i_sr_fixedLick_session.(groupLabel)(:,:,1),[],1)/sqrt(size(i_sr_fixedLick_session.(groupLabel),1));
    shadedErrorBar(params.times,tmpMEAN-tmpShMEAN,tmpSEM)
    yline(0,'k--')
    %plot(params.times,mean(squeeze(mean(i_sr_fixedLick_session.(groupLabel)(:,:,2:end),1)),2),'k--')
    xline(1.5,'r--')
    xline(1.5+medianRT_condition.(groupLabel),'b--')
    xlim([xLimits(1),xLimits(2)])
    xlabel('Time [s]')
    ylabel('[bits]')
    ylim([yLimits_fixedLick(1),yLimits_fixedLick(2)])
    title([plot_labels{expIdx}, ' I(S;R) fixed Lick - ',num2str(size(i_sr_fixedLick_session.(groupLabel),1)),' sessions; avg BP = ',num2str(mean(BP_condition.(groupLabel)),2)])

end
sgtitle(['I(S;R) fixed licking per experimental condition'])

%% Test significance in a specific time window
TW_start = 1.5; %s
TW_end = TW_start + medianRT; %s
%TW.end = ceil(params.tFrames*TW.end/params.trial_duration); % convert to frames
params.nullPerctile = 50;
yLimits = [-0.01,0.04];

figure()
posIdx = 1;
maxY = 0.025;
xShift = 0.3;
groups_plot_labels = {'Pre-eW', 'eW', 'eWTrim', 'eW + fan ipsi','eWTrim + fan ipsi', 'eWTrim + mmz'};

% pvals of pairs comparisons
p_vals.isr = nan(numel(experimental_groups),numel(experimental_groups));
p_vals.irc = nan(numel(experimental_groups),numel(experimental_groups));
p_vals.isrFixed = nan(numel(experimental_groups),numel(experimental_groups));

for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    
    TW.end = TW_start + medianRT_condition.(groupLabel); %s
    
    TW.start = ceil(params.tFrames*TW_start/params.trial_duration); % convert to frames
    TW.end = ceil(params.tFrames*TW.end/params.trial_duration); % convert to frames

    % Stimulus information
    subplot(3,1,1)
    hold on
    if plot_sess
        measure1_isr{expIdx} = mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,1),2);
        %measure2 = prctile(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),params.nullPrctile,3);
        measure2_isr{expIdx} = mean(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),3);
        boxplot([measure1_isr{expIdx}-measure2_isr{expIdx}], 'positions', [posIdx], 'colors','b');
    else
        measure1_isr{expIdx} = mean(pooled_i_sr.(groupLabel)(:,TW.start:TW.end,1),2);
        %measure2 = prctile(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),params.nullPrctile,3);
        measure2_isr{expIdx} = mean(mean(pooled_i_sr.(groupLabel)(:,TW.start:TW.end,2:end),2),3);
        h1=bar(posIdx,mean(measure1_isr{expIdx}-measure2_isr{expIdx}),'FaceColor','b');
        errorbar(posIdx,mean(measure1_isr{expIdx}-measure2_isr{expIdx}),std(measure1_isr{expIdx})/sqrt(size(measure1_isr{expIdx},1)),'k');
    end
    
    tmpmaxY = max([mean(measure1_isr{expIdx}-measure2_isr{expIdx})]);
    maxY = max([maxY,tmpmaxY]);
    p = signrank(measure1_isr{expIdx}-measure2_isr{expIdx});
    %[~,p] = ttest(measure1_isr{expIdx}-measure2_isr{expIdx});
    ylim([yLimits(1),yLimits(2)])
    yline(0,'k--')
    xlim([0,posIdx+.5])
    %pvalues_plot(p,posIdx+.5,(5/4)*tmpmaxY,tmpmaxY/5,tmpmaxY/5,14,0.5,'k',0)
    text(posIdx-xShift,(5/4)*maxY,num2str(p,2))
    %set(gca, 'XTick', [1 2], 'XTickLabel', {'fwd','fbk'}, 'fontsize', 12)
    set(gca, 'XTick',[1:1:posIdx+0.5], 'XTickLabel', groups_plot_labels(1:expIdx),'FontSize',11)
    title(['Stimulus Info'], 'FontSize', 12)
    
%     if expIdx == 1
%         %legend([h1,h2],'Measured information','Mean null hypothesis','Autoupdate','off')
%         legend([h1], {'Measured Information'},'Autoupdate','off')
%     end
    
    % Choice information
    subplot(3,1,2)
    hold on
    if plot_sess
        measure1_irc{expIdx} = mean(i_rc_session.(groupLabel)(:,TW.start:TW.end,1),2);
        %measure2 = prctile(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),params.nullPrctile,3);
        measure2_irc{expIdx} = mean(mean(i_rc_session.(groupLabel)(:,TW.start:TW.end,2:end),2),3);
        boxplot([measure1_irc{expIdx}-measure2_irc{expIdx}]', 'positions', [posIdx], 'colors','b')
    else
        measure1_irc{expIdx} = mean(pooled_i_rc.(groupLabel)(:,TW.start:TW.end,1),2);
        %measure2 = prctile(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),params.nullPrctile,3);
        measure2_irc{expIdx} = mean(mean(pooled_i_rc.(groupLabel)(:,TW.start:TW.end,2:end),2),3);
        bar(posIdx,mean(measure1_irc{expIdx}-measure2_irc{expIdx}),'FaceColor','b');
        errorbar(posIdx,mean(measure1_irc{expIdx}-measure2_irc{expIdx}),std(measure1_isr{expIdx})/sqrt(size(measure1_irc{expIdx},1)),'k');
    
    end
        
    tmpmaxY = max(mean(measure1_irc{expIdx}-measure2_irc{expIdx}));
    maxY = max([maxY,tmpmaxY]);
    p = signrank(measure1_irc{expIdx}-measure2_irc{expIdx});
    %[~,p] = ttest(measure1_irc{expIdx}-measure2_irc{expIdx});
    ylim([yLimits(1),yLimits(2)])
    yline(0,'k--')
    xlim([0,posIdx+.5])
    %pvalues_plot(p,posIdx+.5,(5/4)*tmpmaxY,tmpmaxY/5,tmpmaxY/5,14,0.5,'k',0)
    text(posIdx-xShift,(5/4)*maxY,num2str(p,2))
    %set(gca, 'XTick', [1 2], 'XTickLabel', {'fwd','fbk'}, 'fontsize', 12)
    set(gca, 'XTick',[1:1:posIdx+0.5], 'XTickLabel', groups_plot_labels(1:expIdx),'FontSize',11)
    title(['Choice Info'], 'FontSize', 12)
    
    % Intersection information
    subplot(3,1,3)
    hold on
    if plot_sess
        measure1_isrFixed{expIdx} = mean(i_sr_fixedLick_session.(groupLabel)(:,TW.start:TW.end,1),2);
        %measure2 = prctile(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),params.nullPrctile,3);
        measure2_isrFixed{expIdx} = mean(mean(i_sr_fixedLick_session.(groupLabel)(:,TW.start:TW.end,2:end),2),3);
        boxplot([measure1_isrFixed{expIdx}-measure2_isrFixed{expIdx}]', 'positions', [posIdx], 'colors','b')
    else
        measure1_isrFixed{expIdx} = mean(pooled_i_sr_fixedLick.(groupLabel)(:,TW.start:TW.end,1),2);
        %measure2 = prctile(mean(i_sr_session.(groupLabel)(:,TW.start:TW.end,2:end),2),params.nullPrctile,3);
        measure2_isrFixed{expIdx} = mean(mean(pooled_i_sr_fixedLick.(groupLabel)(:,TW.start:TW.end,2:end),2),3);
        bar(posIdx,mean(measure1_isrFixed{expIdx}-measure2_isrFixed{expIdx}),'FaceColor','b');
        errorbar(posIdx,mean(measure1_isrFixed{expIdx}-measure2_isrFixed{expIdx}),std(measure1_isr{expIdx})/sqrt(size(measure1_isr{expIdx},1)),'k');
    end
    
    tmpmaxY = max(mean(measure1_isrFixed{expIdx}-measure2_isrFixed{expIdx}));
    maxY = max([maxY,tmpmaxY]);
    p = signrank(measure1_isrFixed{expIdx}-measure2_isrFixed{expIdx});
    %[~,p] = ttest(measure1_isrFixed{expIdx}-measure2_isrFixed{expIdx});
    ylim([yLimits(1),yLimits(2)])
    yline(0,'k--')
    xlim([0,posIdx+.5])
    %pvalues_plot(p,posIdx+.5,(5/4)*tmpmaxY,tmpmaxY/5,tmpmaxY/5,14,0.5,'k',0)
    text(posIdx-xShift,(5/4)*maxY,num2str(p,2))
    %set(gca, 'XTick', [1 2], 'XTickLabel', {'fwd','fbk'}, 'fontsize', 12)
    set(gca, 'XTick',[1:1:posIdx+0.5], 'XTickLabel', groups_plot_labels(1:expIdx),'FontSize',11)
    title(['Fixed-lick stimulus info'], 'FontSize', 12)
    
    posIdx = posIdx + 1;
end
sgtitle('Mean information from stimulus onset to median reaction time')

for expIdx1 = 1:numel(experimental_groups)
    for expIdx2 = 1:numel(experimental_groups)
        if plot_sess
            p_vals.isr(expIdx1,expIdx2) = ranksum(measure1_isr{expIdx1}-measure2_isr{expIdx1},measure1_isr{expIdx2}-measure2_isr{expIdx2});
            p_vals.irc(expIdx1,expIdx2) = ranksum(measure1_irc{expIdx1}-measure2_irc{expIdx1},measure1_irc{expIdx2}-measure2_irc{expIdx2});
            p_vals.isrFixed(expIdx1,expIdx2) = ranksum(measure1_isrFixed{expIdx1}-measure2_isrFixed{expIdx1},measure1_isrFixed{expIdx2}-measure2_isrFixed{expIdx2});
        else
            [~,p_vals.isr(expIdx1,expIdx2)] = ttest2(measure1_isr{expIdx1}-measure2_isr{expIdx1},measure1_isr{expIdx2}-measure2_isr{expIdx2});
            [~,p_vals.irc(expIdx1,expIdx2)] = ttest2(measure1_irc{expIdx1}-measure2_irc{expIdx1},measure1_irc{expIdx2}-measure2_irc{expIdx2});
            [~,p_vals.isrFixed(expIdx1,expIdx2)] = ttest2(measure1_isrFixed{expIdx1}-measure2_isrFixed{expIdx1},measure1_isrFixed{expIdx2}-measure2_isrFixed{expIdx2});
        end
    end
end

%%
xShift = 0.3;

figure()
subplot(1,3,1)
imagesc(zeros(size(p_vals.isr)))
for expIdx1 = 1:numel(experimental_groups)
    for expIdx2 = 1:numel(experimental_groups)
        text(expIdx1-xShift,expIdx2,num2str(p_vals.isr(expIdx1,expIdx2),1),'color','k','FontSize',6)
    end
end

cmap = jet(256);
% Make lowest one black
cmap(129,:) = 1;

colormap(cmap);
xline([1.5,2.5,3.5,4.5,5.5])
yline([1.5,2.5,3.5,4.5,5.5])
set(gca, 'XTick',1:numel(experimental_groups), 'XTickLabel', groups_plot_labels,'FontSize',12)
set(gca, 'YTick',1:numel(experimental_groups), 'YTickLabel', groups_plot_labels,'FontSize',12)
title('I(S;R)','FontSize',16)

subplot(1,3,2)
imagesc(zeros(size(p_vals.isr)))
for expIdx1 = 1:numel(experimental_groups)
    for expIdx2 = 1:numel(experimental_groups)
        text(expIdx1-xShift,expIdx2,num2str(p_vals.irc(expIdx1,expIdx2),1),'color','k','FontSize',6)
    end
end

colormap(cmap);
xline([1.5,2.5,3.5,4.5,5.5])
yline([1.5,2.5,3.5,4.5,5.5])
set(gca, 'XTick',1:numel(experimental_groups), 'XTickLabel', groups_plot_labels,'FontSize',12)
set(gca, 'YTick',1:numel(experimental_groups), 'YTickLabel', groups_plot_labels,'FontSize',12)
title('I(R;C)','FontSize',16)

subplot(1,3,3)
imagesc(zeros(size(p_vals.isr)))
for expIdx1 = 1:numel(experimental_groups)
    for expIdx2 = 1:numel(experimental_groups)
        text(expIdx1-xShift,expIdx2,num2str(p_vals.isrFixed(expIdx1,expIdx2),1),'color','k','FontSize',6)
    end
end

colormap(cmap);
xline([1.5,2.5,3.5,4.5,5.5])
yline([1.5,2.5,3.5,4.5,5.5])
set(gca, 'XTick',1:numel(experimental_groups), 'XTickLabel', groups_plot_labels,'FontSize',12)
set(gca, 'YTick',1:numel(experimental_groups), 'YTickLabel', groups_plot_labels,'FontSize',12)
title('Fixed licking I(S;R)','FontSize',16)

sgtitle('Comparisons between experimental condition pairs, across cells')

%% Top neurons information vs activity
%expCondition = 'expertWithWhiskers';
K = 10; % number of top neurons
xLimits = [1,3.5]; %s
TW_start = 1.5;
maxY = 0.7;
h={};
figure()
for expIdx = 1:numel(experimental_groups)
%for expIdx = 2
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
    
    TW_end = TW_start + medianRT_condition.(groupLabel);
    timeInterval = [TW_start:TW_start + medianRT_condition.(groupLabel)]; % from 1.5 to RT
    TW.start = ceil(params.tFrames*TW_start/params.trial_duration); % convert to frames
    TW.end = ceil(params.tFrames*TW_end/params.trial_duration); % convert to frames

    % Pick neurons carrying top stimulus information in the selected time window
    [val,idx_max]=maxk(mean(pooled_i_sr.(groupLabel)(:,TW.start:TW.end,1),2),K);

    subplot(6,2,2*(expIdx-1)+1)
    %subplot(2,1,1)
    meanInfo = mean(pooled_i_sr.(groupLabel)(idx_max,:,1));
    semInfo = std(pooled_i_sr.(groupLabel)(idx_max,:,1),[],1)/sqrt(K);
    plot(mean(pooled_i_sr.(groupLabel)(idx_max,:,1)),'k')
    shadedErrorBar(params.times,meanInfo,semInfo,'k')
    xlim([xLimits(1),xLimits(2)])
    xline(TW_start,'k--')
    xline(TW_end,'r--')
    ylim([0,maxY])
    xlabel('Time [s]')
    title([groupLabel, ' stimulus information'])
    %title(['stimulus information'])
    ylabel('[bits]')
    
    subplot(6,2,2*(expIdx-1)+2)
    %subplot(2,1,2)
    hold on
    meanS0 = mean(pooled_calcium_traces.(groupLabel).PSTH.S0(idx_max,:),1);
    semS0 = std(pooled_calcium_traces.(groupLabel).PSTH.S0(idx_max,:),[],1)/sqrt(K);
    h{1}=plot(params.times,meanS0,'r');
    shadedErrorBar(params.times,meanS0,semS0,'r')
    meanS1 = mean(pooled_calcium_traces.(groupLabel).PSTH.S1(idx_max,:),1);
    semS1 = std(pooled_calcium_traces.(groupLabel).PSTH.S1(idx_max,:),[],1)/sqrt(K);
    h{2}=plot(params.times,meanS1,'b');
    shadedErrorBar(params.times,meanS1,semS1,'b')
    xlim([xLimits(1),xLimits(2)])
    xline(TW_start,'k--')
    xline(TW_end,'r--')
    xlabel('Time [s]')
    %ylim([0,maxY])
    title([groupLabel, ' \DeltaF/F'])
    %title(['fixed stimulus \DeltaF/F'])
    if expIdx == 2
        legend([h{1},h{2}],'No-go','Go')
    end
    ylabel('/DeltaF/F')
end
sgtitle(['Stimulus info and \DeltaF/F at fixed stimulus, top ',num2str(K),' informative neurons'])
%sgtitle(['Expert, top ',num2str(K),' informative neurons'])

%% Pick neurons carrying significant info in the window up to RT
% Cascade plot for those neurons
TW_start = 1.5; %s
xLimits = [1.3,3.5]; %s
sigThresh = 0.05;

figInfoSig = figure();
figPSTHSig = figure();
figCascadeInfo = figure();
figCascadePSTHdiff = figure();

maxInfo = 0.2;
maxInfoCascade = 0.4;
for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    medianRT_condition.(groupLabel) = prctile(pooledRTs_condition.(groupLabel),50);
    
    TW_end = TW_start + medianRT_condition.(groupLabel); %s
    
    TW.start = ceil(params.tFrames*TW_start/params.trial_duration); % convert to frames
    TW.end = ceil(params.tFrames*TW_end/params.trial_duration); % convert to frames

    pvals_isr.(groupLabel) = mean(mean(pooled_i_sr.(groupLabel)(:,TW.start:TW.end,1),2) > squeeze(mean(pooled_i_sr.(groupLabel)(:,TW.start:TW.end,2:end),2)),2);
    sigNeurons.(groupLabel) = (pvals_isr.(groupLabel)>=(1-sigThresh));
    sigRatio.(groupLabel) = sum(sigNeurons.(groupLabel))/numel(sigNeurons.(groupLabel));
    
    figure(figInfoSig)
    subplot(3,2,expIdx)
    meanInfo = mean(pooled_i_sr.(groupLabel)(sigNeurons.(groupLabel),:,1));
    semInfo = std(pooled_i_sr.(groupLabel)(sigNeurons.(groupLabel),:,1),[],1)/sqrt(sum(sigNeurons.(groupLabel)));
    plot(params.times,meanInfo)
    shadedErrorBar(params.times,meanInfo,semInfo)
    ylabel('[bits]')
    xline(TW_start,'k--')
    xline(TW_end,'r--')
    ylim([0,maxInfo])
    xlim([xLimits(1),xLimits(2)])
    title([groupLabel,' ',num2str(sum(sigNeurons.(groupLabel))),'/',num2str(numel(sigNeurons.(groupLabel))),'=',num2str(sigRatio.(groupLabel),2)])
    
    figure(figPSTHSig)
    clear h
    subplot(3,2,expIdx)
    hold on
    meanS0 = mean(pooled_calcium_traces.(groupLabel).PSTH.S0(sigNeurons.(groupLabel),:),1);
    semS0 = std(pooled_calcium_traces.(groupLabel).PSTH.S0(sigNeurons.(groupLabel),:,1),[],1)/sqrt(sum(sigNeurons.(groupLabel)));
    h(1)=plot(params.times,meanS0,'r');
    shadedErrorBar(params.times,meanS0,semS0,'r')
    
    meanS1 = mean(pooled_calcium_traces.(groupLabel).PSTH.S1(sigNeurons.(groupLabel),:),1);
    semS1 = std(pooled_calcium_traces.(groupLabel).PSTH.S1(sigNeurons.(groupLabel),:,1),[],1)/sqrt(sum(sigNeurons.(groupLabel)));
    h(2)=plot(params.times,meanS1,'b');
    shadedErrorBar(params.times,meanS1,semS1,'b')
    
    xline(TW_start,'k--')
    xline(TW_end,'r--')
    xlim([xLimits(1),xLimits(2)])
    title([groupLabel,' ',num2str(sum(sigNeurons.(groupLabel))),'/',num2str(numel(sigNeurons.(groupLabel))),'=',num2str(sigRatio.(groupLabel),2)])
    if expIdx == 1
        legend([h(1),h(2)],'No-go','Go')
    end
    figure(figCascadeInfo)
    subplot(3,2,expIdx)
    hold on
    pltY = pooled_i_sr.(groupLabel)(sigNeurons.(groupLabel),:,1);
    %[vals,maxIdx.neurons.stim]=max(pltY,[],2); % ordering based on timing
    [vals,maxIdx.neurons.stim]=max(pltY,[],2); % ordering based on timing
    [~,sorted_idxs.neurons.stim] = sort(maxIdx.neurons.stim,'ascend');
    pltY = pltY(sorted_idxs.neurons.stim,:);
    imagesc(params.times,1:size(sorted_idxs.neurons.stim,1),pltY)
    xline(TW_start,'k--','linewidth',2)
    xline(TW_end,'r--','linewidth',2)
    colorbar()
    caxis([0,maxInfoCascade])
    xlim([xLimits(1),xLimits(2)])
    ylim([1,size(pltY,1)])
    xlabel('Time from tone onset [s]')
    ylabel('Neurons')
    title([groupLabel,' ',num2str(sum(sigNeurons.(groupLabel))),'/',num2str(numel(sigNeurons.(groupLabel))),'=',num2str(sigRatio.(groupLabel),2)])

    figure(figCascadePSTHdiff)
    subplot(3,2,expIdx)
    hold on
    pltY = pooled_calcium_traces.(groupLabel).PSTH.S1(sigNeurons.(groupLabel),:)-pooled_calcium_traces.(groupLabel).PSTH.S0(sigNeurons.(groupLabel),:);
    pltY = pltY(sorted_idxs.neurons.stim,:);
    imagesc(params.times,1:size(sorted_idxs.neurons.stim,1),pltY,[-0.3,0.3])
    xline(TW_start,'k--','linewidth',2)
    xline(TW_end,'r--','linewidth',2)
    c=colorbar();
    %caxis([0,maxInfoCascade])
    ylabel(c,'Go - no-go activity','FontSize',8,'Rotation',270);
    ylim([1,size(pltY,1)])
    xlim([xLimits(1),xLimits(2)])
    xlabel('Time from tone onset [s]')
    ylabel('Neurons')
    title([groupLabel,' ',num2str(sum(sigNeurons.(groupLabel))),'/',num2str(numel(sigNeurons.(groupLabel))),'=',num2str(sigRatio.(groupLabel),2)])

end

figure(figInfoSig)
sgtitle(['Mean stimulus information for sig neurons'])

figure(figPSTHSig)
sgtitle(['Mean \DeltaF/F traces at fixed stimulus, stim. informative neurons'])

figure(figCascadeInfo)
sgtitle(['Mean stimulus information for sig neurons'])

figure(figCascadePSTHdiff)
sgtitle(['Difference \DeltaF/F traces at fixed stimulus, stim. informative neurons'])



clear pooled_i_sr_corr pooled_i_sr_err

pooled_i_sr_corr = [];
pooled_i_sr_err = [];

RT_prctiles = [5, 10, 50];
pooledRTs = [];
experimental_groups = {'pre','expertWithWhiskers',{'fan','expertWithWhiskersfan'},'trim','trimfan','trimmmz'}; % Experimental conditions that we want to pool and plot
plot_labels = {'Pre-eW', 'eW', 'eWTrim', 'eW + fan ipsi','eWTrim + fan ipsi', 'eWTrim + mmz'};

for expIdx = 1:numel(experimental_groups)
    groupLabel = experimental_groups{expIdx};
    if iscell(groupLabel)
        groupLabel = groupLabel{1};
    end
    pooled_i_sr_corr.(groupLabel)  = [];
    pooled_i_sr_err.(groupLabel)   = [];
    i_sr_corr_session.(groupLabel) = [];
    i_sr_err_session.(groupLabel)  = [];
    
    BP_condition.(groupLabel)         = [];
    BP_condition_go.(groupLabel)      = [];
    BP_condition_noGo.(groupLabel)    = [];
    nLicksStim_condition.(groupLabel) = [];
    nLicksPost_condition.(groupLabel) = [];
    meanStimErr.(groupLabel)          = [];
    meanStimCorr.(groupLabel)         = [];
    meanChoice.(groupLabel)           = [];
    meanStim.(groupLabel)             = [];
    stim_per_trial.(groupLabel)       = [];
    
    pooledRTs_condition.(groupLabel) = [];
    nSess.(groupLabel)=0;
    RT_prctiles_session.(groupLabel) = [];
end

% pool information results within condition (pool neurons)
subjects = fieldnames(sessInfo);
for subj = 1:numel(subjects)
    subjLab = subjects{subj};
    sessions_subj =  fieldnames(sessInfo.(subjLab));
    for sess = 1:numel(sessions_subj)
        sessLab = sessions_subj{sess};
        if isfield(sessInfo.(subjLab).(sessLab),'condition')
            
            expCondition = sessInfo.(subjLab).(sessLab).condition;
            if sum(strcmp([experimental_groups{:}],expCondition)) > 0
                if strcmp(expCondition,'expertWithWhiskersfan')
                    expCondition = 'fan';
                end
                nSess.(expCondition) = nSess.(expCondition)+1;
                if params.remBaselineTrials
                    BP_condition.(expCondition) = [BP_condition.(expCondition), sessInfo.(subjLab).(sessLab).performanceNoBaseline];
                    BP_condition_go.(expCondition) = [BP_condition_go.(expCondition), sessInfo.(subjLab).(sessLab).performanceNoBaselineGo];
                    BP_condition_noGo.(expCondition) = [BP_condition_noGo.(expCondition), sessInfo.(subjLab).(sessLab).performanceNoBaselineNoGo];
                    nLicksStim_condition.(expCondition) = [nLicksStim_condition.(expCondition), sessInfo.(subjLab).(sessLab).nLicksStim'];
                    nLicksPost_condition.(expCondition) = [nLicksPost_condition.(expCondition), sessInfo.(subjLab).(sessLab).nLicksPost'];
                    meanStimErr.(expCondition) = [meanStimErr.(expCondition), mean(sessInfo.(subjLab).(sessLab).noBaselineStim_err)];
                    meanStimCorr.(expCondition) = [meanStimCorr.(expCondition), mean(sessInfo.(subjLab).(sessLab).noBaselineStim_corr)];
                    meanChoice.(expCondition) = [meanChoice.(expCondition), sessInfo.(subjLab).(sessLab).meanC];
                    meanStim.(expCondition) = [meanStim.(expCondition), sessInfo.(subjLab).(sessLab).meanS];
                    stim_per_trial.(expCondition) = [stim_per_trial.(expCondition), sessInfo.(subjLab).(sessLab).S'];
                else
                    BP_condition.(expCondition) = [BP_condition.(expCondition), sessInfo.(subjLab).(sessLab).performance];
                end

                pooledRTs = [pooledRTs, sessInfo.(subjLab).(sessLab).RTs'];
                pooledRTs_condition.(expCondition) = [pooledRTs_condition.(expCondition), sessInfo.(subjLab).(sessLab).RTs'];
                
                for prcIdx = 1:numel(RT_prctiles)
                    RT_prctiles_session.(expCondition)(nSess.(expCondition),prcIdx) = prctile(sessInfo.(subjLab).(sessLab).RTs', RT_prctiles(prcIdx));
                end
            end
        end
    end
end



%% Plot
% BP comparison on go and no-go trials
figure('Position',[15,237,1263,363])
for expIdx = 1:numel(experimental_groups)
    expCondition = experimental_groups{expIdx};
    if iscell(expCondition)
        expCondition = expCondition{1};
    end
    subplot(1,numel(experimental_groups),expIdx)
    plot([BP_condition_go.(expCondition); BP_condition_noGo.(expCondition)],'o-')
    p = signrank(BP_condition_go.(expCondition),BP_condition_noGo.(expCondition));
    title(['BP ', expCondition,'; pval=',num2str(p,2)])
    ylabel('Behavioral perf.')
    set(gca, 'XTick',[1 2], 'XTickLabel', {'go','no go'})
    xlim([0.5,2.5])
end

% Mean choice per condition
figure()
clear p
for expIdx = 1:numel(experimental_groups)
    expCondition = experimental_groups{expIdx};
    if iscell(expCondition)
        expCondition = expCondition{1};
    end
    hold on
    plot(expIdx,meanChoice.(expCondition),'o')
    plot(expIdx+.1,mean(meanChoice.(expCondition)),'o','MarkerSize',8,'MarkerFaceColor','k')
    p(expIdx) = signrank(meanChoice.(expCondition),0.5*ones(1,numel(meanChoice.(expCondition))));
    yline(0.5,'--')
    text(expIdx-0.1, 0.85, num2str(p(expIdx),2))
    ylabel('Mean choice')
    xlim([0.5,numel(experimental_groups)+.5])
end
set(gca, 'XTick',[1:numel(experimental_groups)], 'XTickLabel', plot_labels)
title(['Mean choice per condition (lick = 1; no-lick = 0)'],'FontSize',14)

% Number of hits and misses per condition
figure('Position',[15,237,1263,363])
for expIdx = 1:numel(experimental_groups)
    expCondition = experimental_groups{expIdx};
    if iscell(expCondition)
        expCondition = expCondition{1};
    end
    number_go_err = floor((1-BP_condition_go.(expCondition))*100);
    number_noGo_err = floor((1-BP_condition_noGo.(expCondition))*100);
    number_err = number_go_err + number_noGo_err;
    subplot(1,numel(experimental_groups),expIdx)
    hold on
    bar(number_err,'r')
    bar(number_go_err,'b')
    if expIdx == 1
        legend('No-go errors','Go errors')
    end
    xlabel('Session')
    ylabel('total error trials')
    title(plot_labels{expIdx},'FontSize',14)
end
sgtitle('Number of error trials per stimulus type in each session','FontSize',14)

%% N licks distributions

xLims = [0, 18];
edges = linspace(xLims(1),xLims(2),15);

% Stimulus window
figure()
for expIdx = 1:numel(experimental_groups)
    expCondition = experimental_groups{expIdx};
    if iscell(expCondition)
        expCondition = expCondition{1};
    end
    subplot(2,3,expIdx)
    hold on
    histogram(nLicksStim_condition.(expCondition)(stim_per_trial.(expCondition)==0 & ~isnan(nLicksStim_condition.(expCondition))),edges,'normalization','probability')
    histogram(nLicksStim_condition.(expCondition)(stim_per_trial.(expCondition)==1 & ~isnan(nLicksStim_condition.(expCondition))),edges,'normalization','probability')
    [~,p] = ttest2(nLicksStim_condition.(expCondition)(stim_per_trial.(expCondition)==0 & ~isnan(nLicksStim_condition.(expCondition))), nLicksStim_condition.(expCondition)(stim_per_trial.(expCondition)==1 & ~isnan(nLicksStim_condition.(expCondition))));
    if expIdx == 1
        legend('No-go','Go')
    end
    title([plot_labels{expIdx},', p = ', num2str(p)])
    xlabel('# licks')
    ylabel('Prob.')
    xlim([xLims(1),xLims(2)])
end
sgtitle('Number of licks distributions for the go and no-go stimuli, stimulus window')

% Post-stimulus window
figure()
for expIdx = 1:numel(experimental_groups)
    expCondition = experimental_groups{expIdx};
    if iscell(expCondition)
        expCondition = expCondition{1};
    end
    subplot(2,3,expIdx)
    hold on
    histogram(nLicksPost_condition.(expCondition)(stim_per_trial.(expCondition)==0 & ~isnan(nLicksPost_condition.(expCondition))),edges,'normalization','probability')
    histogram(nLicksPost_condition.(expCondition)(stim_per_trial.(expCondition)==1 & ~isnan(nLicksPost_condition.(expCondition))),edges,'normalization','probability')
    [~,p] = ttest2(nLicksPost_condition.(expCondition)(stim_per_trial.(expCondition)==0 & ~isnan(nLicksPost_condition.(expCondition))), nLicksPost_condition.(expCondition)(stim_per_trial.(expCondition)==1 & ~isnan(nLicksPost_condition.(expCondition))));
    if expIdx == 1
        legend('No-go','Go')
    end
    title([plot_labels{expIdx},', p = ', num2str(p)])
    xlabel('# licks')
    ylabel('Prob.')
    xlim([xLims(1),xLims(2)])
end
sgtitle('Number of licks distributions for the go and no-go stimuli, post stimulus')

%% N licks distributions at fixed choice (choice = 1 / licking)

% Assumptions:
% - choice_per_trial.(expCondition) is a binary vector (1 = lick, 0 = no lick)
%   aligned trial-by-trial with stim_per_trial and nLicks* arrays.

xLims  = [0, 18];
edges  = linspace(xLims(1), xLims(2), 15);

% ---------- Stimulus window ----------
figure()
for expIdx = 1:numel(experimental_groups)
    expCondition = experimental_groups{expIdx};
    if iscell(expCondition); expCondition = expCondition{1}; end
    
    % Masks
    lick_trials = choice_per_trial.(expCondition) == 1;
    valid       = ~isnan(nLicksStim_condition.(expCondition));
    stim0       = stim_per_trial.(expCondition) == 0;
    stim1       = stim_per_trial.(expCondition) == 1;

    % Select trials: fixed choice (lick) AND valid lick counts
    ix0 = stim0 & lick_trials & valid;
    ix1 = stim1 & lick_trials & valid;

    % Data
    x0 = nLicksStim_condition.(expCondition)(ix0);
    x1 = nLicksStim_condition.(expCondition)(ix1);

    subplot(2,3,expIdx); hold on
    histogram(x0, edges, 'normalization', 'probability')
    histogram(x1, edges, 'normalization', 'probability')
    [~, p] = ttest2(x0, x1);

    if expIdx == 1
        legend('No-go | choice=lick', 'Go | choice=lick', 'Location', 'best')
    end
    title([plot_labels{expIdx}, ', p = ', num2str(p)])
    xlabel('# licks'); ylabel('Prob.')
    xlim(xLims)
end
sgtitle('Number of licks distributions (stimulus window) at fixed choice = lick')

% ---------- Post-stimulus window ----------
figure()
for expIdx = 1:numel(experimental_groups)
    expCondition = experimental_groups{expIdx};
    if iscell(expCondition); expCondition = expCondition{1}; end
    
    % Masks
    lick_trials = choice_per_trial.(expCondition) == 1;
    valid       = ~isnan(nLicksPost_condition.(expCondition));
    stim0       = stim_per_trial.(expCondition) == 0;
    stim1       = stim_per_trial.(expCondition) == 1;

    % Select trials: fixed choice (lick) AND valid lick counts
    ix0 = stim0 & lick_trials & valid;
    ix1 = stim1 & lick_trials & valid;

    % Data
    x0 = nLicksPost_condition.(expCondition)(ix0);
    x1 = nLicksPost_condition.(expCondition)(ix1);

    subplot(2,3,expIdx); hold on
    histogram(x0, edges, 'normalization', 'probability')
    histogram(x1, edges, 'normalization', 'probability')
    [~, p] = ttest2(x0, x1);

    if expIdx == 1
        legend('No-go | choice=lick', 'Go | choice=lick', 'Location', 'best')
    end
    title([plot_labels{expIdx}, ', p = ', num2str(p)])
    xlabel('# licks'); ylabel('Prob.')
    xlim(xLims)
end
sgtitle('Number of licks distributions (post-stimulus) at fixed choice = lick')


%% Plot RT distributions
xLims = [0 1.7];
edges = linspace(xLims(1),xLims(2),15);

figure()
for expIdx = 1:numel(experimental_groups)
    expCondition = experimental_groups{expIdx};
    if iscell(expCondition)
        expCondition = expCondition{1};
    end
    subplot(2,3,expIdx)
    hold on
    histogram(pooledRTs_condition.(expCondition)(~isnan(pooledRTs_condition.(expCondition))),edges,'normalization','probability')
    xline(mean(RT_prctiles_session.(expCondition)(:,3)), 'k--','linewidth',2);
    xline(mean(RT_prctiles_session.(expCondition)(:,2)), 'b--','linewidth',2);
    xline(mean(RT_prctiles_session.(expCondition)(:,1)), 'r--','linewidth',2);
    title([plot_labels{expIdx}])
    xlabel('RT [s]')
    ylabel('Prob.')
    xlim([xLims(1), xLims(2)])
    set(gca, 'XTick',[0:0.2:1.6])
end
sgtitle('Reaction times distributions per experimental condition')


figure()
clear p
for expIdx = 1:numel(experimental_groups)
    expCondition = experimental_groups{expIdx};
    if iscell(expCondition)
        expCondition = expCondition{1};
    end
    hold on
    if expIdx == 1
        scatter(0,1,'ro')
        scatter(0,1,'bo')
        scatter(0,1,'ko')
        legend({'5th','10th','median'},'Autoupdate','off')
    end
    scatter(expIdx-0.1,RT_prctiles_session.(expCondition)(:,1),'ro');
    scatter(expIdx,RT_prctiles_session.(expCondition)(:,2),'bo');
    scatter(expIdx+0.1,RT_prctiles_session.(expCondition)(:,3),'ko');
    ylabel('RT [s]')
    xlim([0.5,numel(experimental_groups)+.5])
end
set(gca, 'XTick',[1:numel(experimental_groups)], 'XTickLabel', plot_labels)
title(['Reaction times percentiles per session'],'FontSize',14)

